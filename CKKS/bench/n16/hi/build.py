"""Build both N16 variants from a clean copy of CKKS/src."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import log2, prod
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "src"
Q, P, T = [list(map(int, line.split(","))) for line in
           (HERE / "moduli.txt").read_text().splitlines()]


def blocks(values, size):
    return [prod(values[i:i + size]) for i in range(0, len(values), size)]


def check(count):
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    N, K, gamma, d, G, M = 65536, 6, 6, 4, 16, 1 << 55
    assert (len(Q), len(P), len(T)) == (24, 6, 14)
    assert len(set(Q + P + T)) == 44
    assert all(x % (2 * N) == 1 for x in Q + P + T)
    D = max(blocks(Q, K))
    R = max(blocks(P + Q, gamma))
    prefix = prod(P) * prod(Q[:K])
    assert prod(P) > D
    B = prod(T[:count])
    factor = M if count == 14 else 1
    extra = N * G * M if count == 14 else 1
    # Non-centred CRT sums plus the input component without a key product.
    bound = 2 * (d * N * K * gamma * D * R + gamma * R) * extra
    assert B > bound and B > prefix * N * d and B > prefix * factor
    assert 2 * B > d * N * D * R * extra
    for t in T[:count]:
        assert 0 < t < 2**60
        assert G * (t - 1)**2 < t * 2**64
        assert d * (t - 1)**2 + t - 1 < t * 2**64
    pairs = 0
    for level in range(1, len(Q) + 1):
        for a in blocks(Q[:level], K):
            for b in blocks(P + Q[:level], gamma):
                assert B > a * b * factor and 2 * B > d * N * a * b * extra
                pairs += 1
    assert pairs == 240
    print(f"T{count}   {pairs} pairs   margin {log2(B / bound):.2f} bits", flush=True)


def prepare(src, count):
    shutil.copytree(SOURCE, src)
    for path in [src / "parameters.cpp", *src.glob("bootstrapping/*.cpp")]:
        path.write_bytes(path.read_bytes().replace(b"\r\n", b"\n"))
    for patch in ["common.patch"] + (["expanded.patch"] if count == 14 else []):
        subprocess.run(["patch", "--batch", "--fuzz=0", "-p1"], cwd=src,
                       input=(HERE / patch).read_bytes().replace(b"\r\n", b"\n"), check=True)
    params = src / "parameters.cpp"
    s = params.read_text()
    i = s.index("L = 28;", s.index("case 16:"))
    j = s.index(";", s.index("tVec =", i)) + 1
    fields = [f"L = 24; K = 6; gamma = 6; T = {count};"]
    for name, values in zip("qpt", (Q, P, T[:count])):
        fields.append(name + "Vec = { " + ", ".join(map(str, values)) + " };")
    params.write_text(s[:i] + ("\n" + " " * 24).join(fields) + s[j:])
    # Zero-context patches require the exact measured output.
    for line in (HERE / "measured.sha256").read_text().splitlines():
        variant, digest, name = line.split()
        if variant == str(count) and sha256((src / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"T{count} source mismatch in {name}")


def build(folder, count, driver, jobs, prepare_source=prepare):
    src = folder / "src"
    prepare_source(src, count)
    files = sorted(f for f in src.rglob("*.cpp")
                   if f.name not in {"examples.cpp", "test_scheme.cpp"})
    files.append(HERE / driver)
    flags = ["c++", "-O3", "-std=c++17", "-fopenmp", "-I", src,
             "-I", src / "bootstrapping", "-I", HERE]

    def compile_file(f):
        obj = folder / (f.stem + ".o")
        subprocess.run(flags + ["-c", f, "-o", obj], check=True)
        return obj

    with ThreadPoolExecutor(jobs) as pool:
        objects = list(pool.map(compile_file, files))
    subprocess.run(flags + objects + ["-L/usr/local/lib", "-lntl", "-lgmpxx", "-lgmp",
                                     "-o", folder / "n16"], check=True)
    print(folder / "n16", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", help="fresh directory, omit to check bounds only")
    parser.add_argument("-j", type=int, default=4)
    args = parser.parse_args()
    check(12)
    check(14)
    if args.output:
        out = args.output.resolve()
        if SOURCE.resolve() in out.parents:
            parser.error("Choose a directory outside CKKS/src")
        out.mkdir(parents=True)
        build(out / "ordinary", 12, "direct.cpp", args.j)
        build(out / "expanded", 14, "ext_main.cpp", args.j)

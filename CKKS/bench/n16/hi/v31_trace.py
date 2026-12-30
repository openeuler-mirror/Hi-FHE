"""Relink existing V3 objects for one traced hot call. Do not use for timing."""
import argparse
from collections import Counter
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("build", type=Path, help="existing v3.py output")
parser.add_argument("out", type=Path, help="new directory for diagnostic binary")
parser.add_argument("--report", type=Path, help="symbolize a finished log instead of building")
args = parser.parse_args()
base, out = args.build.resolve(), args.out.resolve()
exe = out / "trace"
if args.report:
    lines = args.report.read_text().splitlines()
    if not any(line.startswith("trace allocations=") for line in lines):
        raise ValueError("missing trace summary")
    groups = Counter()
    sizes = Counter()
    for line in lines:
        if line.startswith("live_array "):
            _, size, *frames = line.split()
            groups[tuple(frames)] += 1
            sizes[tuple(frames)] += int(size)
    for frames, size in sizes.most_common():
        print(f"count={groups[frames]} KiB={size // 1024}", flush=True)
        if frames:
            subprocess.run(["addr2line", "-Cfp", "-e", exe, *frames], check=True)
    raise SystemExit

src = base / "src"
objects = sorted(p for p in base.glob("*.o") if p.name != "v3_main.o")
if not objects or not (base / "v3_main.o").is_file():
    parser.error("expected V3 objects including v3_main.o")
out.mkdir(parents=True)
code = (here / "v3_main.cpp").read_text()
code = code.replace("int main()", "void beginTrace();\nvoid endTrace();\nint main()")
code = code.replace("round <= 4", "round <= 1")
code = code.replace("const long before = rssKiB();", "if (round == 1) beginTrace();\n        const long before = rssKiB();")
code = code.replace("const long after = rssKiB();", "if (round == 1) endTrace();\n        const long after = rssKiB();")
assert "if (round == 1) endTrace();" in code and "round <= 1" in code
driver = out / "trace_main.cpp"
driver.write_text(code)
subprocess.run(["c++", "-std=c++17", "-O3", "-fopenmp", "-g", "-no-pie", "-I", src,
                "-I", src / "bootstrapping", "-I", here, driver, here / "v31_trace.cpp",
                *objects, "-Wl,--wrap=_Znam,--wrap=_ZdaPv,--wrap=_ZdaPvm",
                "-L/usr/local/lib", "-lntl", "-lgmpxx", "-lgmp", "-o", exe], check=True)
print(exe)

"""Build an instrumented T14 baseline or optimized N16 benchmark."""
import argparse
from pathlib import Path
import build


def optimize(src, boot):
    # The measured T14 files are hash-checked before these edits.
    folder = src / "bootstrapping"
    inc = (build.HERE / "expanded.inc").read_text()
    begin = inc.index("    vector<Wide> acc")
    end = inc.index("    vector<Ciphertext> result", begin)
    inc = ("extern bool v2Enabled;\n" + inc[:begin] +
           '    if (v2Enabled) {\n#include "v2_bsgs.inc"\n    } else {\n' +
           inc[begin:end] + "    }\n" + inc[end:])
    (folder / "expanded.inc").write_text(inc)
    # All six weighted sums use a prefix of T and skip the constant term.
    for result, poly, count in [("cu", "divcs.q", "dc"), ("qu", "divqr.q", "Degree(qcopy)"),
                                ("su", "s2", "Degree(scopy)")]:
        first = f"std::vector<Ciphertext> ctxs({count});"
        last = f"{result} = EvalLinearWSumMutable(ctxs, weights);"
        for _ in range(2):
            i = boot.index(first)
            j = boot.index(last, i) + len(last)
            if f"weights[i] = {poly}[i + 1];" not in boot[i:j]:
                raise ValueError("unrecognized PS weights")
            boot = boot[:i] + f"{result} = weightedPS(*this, T, {poly}, {count});" + boot[j:]
    # The recursive input is forwarded unchanged. The two test copies are dead.
    header = folder / "bootstrapping.h"
    old = "InnerEvalChebyshevPS(Ciphertext x,"
    new = "InnerEvalChebyshevPS(const Ciphertext &x,"
    header.write_text(header.read_text().replace(old, new))
    boot = boot.replace(old, new).replace("Ciphertext test1, test2;", "Ciphertext test2;")
    for dead in ["test1 = T[i / 2 - 1];", "test1 = T[i - 1];", "test2 = y;"]:
        boot = boot.replace("                " + dead + "\n", "")
    return boot.replace("Ciphertext Bootstrapper::InnerEvalChebyshevPS(",
                        '#include "v2_ps.inc"\nCiphertext Bootstrapper::InnerEvalChebyshevPS(')


def prepare(src, count, baseline=False):
    build.prepare(src, count)
    driver = (build.HERE / "ext_main.cpp").read_text()
    if not baseline:
        driver = driver.replace("void selectOrdinaryForCheck();", "extern bool v2Enabled;")
        driver = driver.replace("selectOrdinaryForCheck();", "v2Enabled = false;")
        driver = driver.replace("reference_ordinary=", "reference_t14=")
    driver = driver.replace("const auto start =", """struct rusage beforeRun{}, afterRun{};
        getrusage(RUSAGE_SELF, &beforeRun);
        const auto start =""")
    driver = driver.replace("if (round && keys", """getrusage(RUSAGE_SELF, &afterRun);
        cout << "major_faults=" << afterRun.ru_majflt - beforeRun.ru_majflt
             << " peak_kib=" << afterRun.ru_maxrss << endl;
        if (round && keys""")
    (src.parent / "v2_main.cpp").write_text(driver)
    boot = src / "bootstrapping/bootstrapping.cpp"
    s = boot.read_text()
    if not baseline:
        s = optimize(src, s)
    idx = s.index("void Bootstrapper::BootStrapping(")
    head, body = s[:idx], s[idx:]
    for i, anchor in enumerate(["double smaller =", "Ciphertext ctxtEnc = encodingMatrix.",
                                "std::vector<double> coefficients;", "ctxtEncI2 = scheme.MultByi",
                                "cipher = CtSTC;"]):
        body = body.replace(anchor, f"auto t{i} = std::chrono::steady_clock::now();\n    " + anchor, 1)
    body = body.replace("cipher = CtSTC;", """cipher = CtSTC;
    cout << "seconds setup,c2s,evalmod,s2c" """.rstrip() +
        "".join(f' << "," << std::chrono::duration<double>(t{i+1}-t{i}).count()' for i in range(4))
        + " << endl;")
    boot.write_text("#include <chrono>\n" + head + body)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--baseline", action="store_true")
    parser.add_argument("-j", type=int, default=8)
    args = parser.parse_args()
    build.check(14)
    out = args.output.resolve()
    if build.SOURCE.resolve() in out.parents:
        parser.error("Use a fresh directory outside CKKS/src")
    out.mkdir(parents=True)
    build.build(out, 14, out / "v2_main.cpp", args.j,
                lambda src, count: prepare(src, count, args.baseline))

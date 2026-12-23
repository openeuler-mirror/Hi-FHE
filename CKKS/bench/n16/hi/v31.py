"""N16 V3.1: reclaim transient key-switch digits at bootstrap call sites."""
import argparse
from pathlib import Path
import re

import build
import v3


HELPERS = """
namespace {
struct DigitScope {
    Context &ctx;
    unsigned long &released;
    ~DigitScope() {
        released += ctx.polyTPools.size();
        for (auto *digit : ctx.polyTPools) delete[] digit;
        ctx.polyTPools.clear();
    }
};

// Single-thread benchmark. No allocation or key-switch implementation is replaced.
thread_local unsigned long releasedDigits = 0;
template<class Call> decltype(auto) withDigits(Context &ctx, Call call) {
    if (!ctx.polyTPools.empty())
        throw std::logic_error("unexpected pending key-switch digits");
    DigitScope cleanup{ctx, releasedDigits};
    return call();
}
}
"""


def prepare(src, count):
    v3.prepare(src, count)
    folder = src / "bootstrapping"
    cpp = folder / "bootstrapping.cpp"
    text = cpp.read_text()
    header = cpp.with_suffix(".h")
    angles = v3.function(text, "void Bootstrapper::ApplyDoubleAngleIterations(")
    proto = "void ApplyDoubleAngleIterations(Ciphertext &ciphertext, uint32_t numIter);"
    header.write_text(v3.once(header.read_text(), proto, proto + "\n    " +
                              proto.replace("ApplyDouble", "V31ApplyDouble")))
    # Only modify the appended V3 functions. The V2 comparison stays independent.
    split = text.index("Ciphertext Bootstrapper::V3InnerEvalChebyshevPS(")
    body = text[split:] + "\n" + angles + "\n"
    body = body.replace("ApplyDoubleAngleIterations(", "V31ApplyDoubleAngleIterations(")
    pattern = r"scheme\.(?:Square|SquareAndEqual|MultAndEqual|Conjugate)\([^;\n]*\);"
    body, sites = re.subn(pattern, lambda m: "withDigits(context, [&] { return " +
                          m[0] + " });", body)
    if sites != 9:
        raise ValueError(f"unexpected key-switch call count {sites}")
    body = v3.once(body, "auto t0 =", "releasedDigits = 0;\n    auto t0 =")
    body = v3.once(body, "auto t4 = std::chrono::steady_clock::now();",
                   """auto t4 = std::chrono::steady_clock::now();
    cout << "freed_digits=" << releasedDigits << " freed_digit_kib="
         << releasedDigits * context.T * context.N * sizeof(uint64_t) / 1024
         << " pending_digits=" << context.polyTPools.size() << endl;""")
    cpp.write_text(text[:split] + HELPERS + body)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("-j", type=int, default=8)
    args = parser.parse_args()
    build.check(14)
    out = args.output.resolve()
    if build.SOURCE.resolve() in out.parents:
        parser.error("Use a fresh directory outside CKKS/src")
    out.mkdir(parents=True)
    build.build(out, 14, "v3_main.cpp", args.j, prepare)

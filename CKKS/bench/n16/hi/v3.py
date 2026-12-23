"""Generate V3 memory-only variants beside the original V2 methods."""
import argparse
from pathlib import Path
import re

import build
import v2


def once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected one occurrence of {old!r}")
    return text.replace(old, new)


def function(text, signature):
    start = text.index(signature)
    return text[start:text.index("\n}", start) + 2]


def guard_temporaries(body):
    # Result objects escape by value. Guard only independent local owners,
    # following their current pointers through ModDown and ModUp.
    pattern = r"^( +)(?:Ciphertext|auto) (\w+)(?: = [^;\n]+)?;"
    def guard(match):
        indent, name = match.groups()
        if name == "result" or (match[0].lstrip().startswith("auto ") and
                                name not in {"prod", "square", "T2km1"}):
            return match[0]
        return match[0] + f"\n{indent}v3::Owner own_{name}({name});"
    body = re.sub(pattern, guard, body, flags=re.M)
    # Move assignment on a populated destination otherwise loses both buffers.
    return re.sub(r"^( +)([\w]+|T\[i - 1\]) = ((?:scheme|encodingMatrix)\.[^;\n]+);",
                  r"\1v3::take(\2, \3);", body, flags=re.M)


def bootstrap(body):
    body = guard_temporaries(body)
    if "Bootstrapper::V3EvalChebyshevSeriesPS(" in body:
        body = once(body, "x.scale = context.p;", "v3::Owner own_x(x);\n    x.scale = context.p;")
        for name, length in [("T", "k1"), ("T2", "m")]:
            decl = f"std::vector<Ciphertext> {name}({length});"
            body = once(body, decl, decl + f"\n    v3::Powers own_{name}({name});")
    if "Bootstrapper::V3BootStrapping(" in body:
        body = once(body, "cipher = CtSTC;", "v3::take(cipher, std::move(CtSTC));")
        for anchor, dead in [("auto t2 =", ["ct", "conj"]),
                             ("auto t3 =", ["ctxtEnc", "ctxtEncI"]),
                             ("scheme.MulScalaInt(CtSTC, 2);", ["ctxtEnc2", "ctxtEncI2"])]:
            body = once(body, anchor, "".join(f"v3::clear({x});\n    " for x in dead) + anchor)
    return body


def encoding(body):
    # Only the no-remainder T14 path is selected in this experiment.
    body = once(body, "innerT=accumulateT(", "innerT=accumulateV3(")
    body = once(body, "inner=std::move(innerT[i]);", "v3::take(inner, std::move(innerT[i]));")
    body = once(body, "        uint64_t *first = new uint64_t[result.l << logN]();\n", "")
    body = once(body, "        delete[] first;\n", "")
    # Transfer the whole extended (L+K) buffer, not a Ciphertext copy of L limbs.
    i = body.index("                outer = inner;")
    j = body.index("            } else {", i)
    return body[:i] + "                v3::take(outer, std::move(inner));\n" + body[j:]


def variants(folder, stem, cls, methods, transform):
    cpp = folder / (stem + ".cpp")
    header = cpp.with_suffix(".h")
    source, declarations = cpp.read_text(), header.read_text()
    additions = []
    for name, result in methods.items():
        proto = re.search(r"    " + result + " " + name + r"\([^;]+;", declarations)[0]
        declarations = once(declarations, proto, proto + "\n" + proto.replace(name, "V3" + name))
        body = function(source, f"{result} {cls}::{name}(")
        for method in methods:
            body = body.replace(method + "(", "V3" + method + "(")
        if cls == "Bootstrapper":
            body = body.replace("encodingMatrix.Eval", "encodingMatrix.V3Eval")
        additions.append(transform(body))
    header.write_text(declarations)
    cpp.write_text('#include "v3_ownership.h"\n' + source + "\n\n" + "\n\n".join(additions) + "\n")


def prepare(src, count):
    v2.prepare(src, count)
    folder = src / "bootstrapping"
    inc = folder / "expanded.inc"
    text = inc.read_text()
    old = function(text, "vector<Ciphertext> accumulateT(")
    new = once(old, "accumulateT(", "accumulateV3(")
    new = once(new, "vector<Rows> sums(2*b,Rows(blocks,Row(T*N)));",
               "v3::Sums sums(2*b,blocks,T*N);")
    inc.write_text(once(text, old, old + "\n\n" + new))
    variants(folder, "homomorphic_encoding", "EncodingMatrix",
             {"EvalCoeffsToSlots": "Ciphertext", "EvalSlotsToCoeffs": "Ciphertext"}, encoding)
    variants(folder, "bootstrapping", "Bootstrapper",
             {"InnerEvalChebyshevPS": "Ciphertext", "EvalChebyshevSeriesPS": "Ciphertext",
              "BootStrapping": "void"}, bootstrap)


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

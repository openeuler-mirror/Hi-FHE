"""Validate and summarize a pair of instrumented N16 logs."""
import argparse
import math
from pathlib import Path
from statistics import mean, median


def read(path, reference):
    lines = path.read_text().splitlines()
    rounds = [line.split(",")[1:] for line in lines if line.startswith("online,")]
    stages = [list(map(float, line.split(",")[-4:])) for line in lines
              if line.startswith("seconds setup,c2s,evalmod,s2c,")]
    peaks = [int(line.split("=")[1]) for line in lines if line.startswith("child peak KiB=")]
    faults = [int(line.split()[0].split("=")[1]) for line in lines
              if line.startswith("major_faults=")]
    if len(faults) != 5 or any(faults[1:4]):
        raise ValueError(f"{path} missing counters or major faults in hot rounds {faults}")
    matches = [line for line in lines if line.startswith("ciphertext_equal=")]
    if (len(stages) != 5 or len(peaks) != 4 or len(rounds) != 4 or
            matches != [f"ciphertext_equal=1 reference_{reference}={i}" for i in (0, 0, 0, 1)]):
        raise ValueError(f"{path} missing rounds or failed ciphertext comparison")
    if "N=65536 slots=32768 levels=2" not in lines or lines.count("rotation keys=53") != 5:
        raise ValueError(f"{path} unexpected input shape or keys")
    moduli = (Path(__file__).parent / "moduli.txt").read_text().splitlines()
    expected = [" ".join(row.split(", ")) for row in moduli]
    if any(row not in [line.rstrip() for line in lines] for row in expected):
        raise ValueError(f"{path} unexpected moduli")
    for i, (index, seconds, peak, rms, levels) in enumerate(rounds):
        if (int(index) != i or int(levels) != 8 or
                not all(math.isfinite(x) and x >= 0 for x in
                        [float(seconds), float(peak), float(rms), *stages[i]]) or
                sum(stages[i]) > float(seconds) + 1e-5):
            raise ValueError(f"{path} invalid round {i}")
    hot = [float(row[1]) for row in rounds[1:]]
    print(path, "cold", rounds[0][1], "median", median(hot),
          "peak KiB hot/all children", max(peaks[:3]), max(peaks))
    print("max error, RMSE", max(float(r[2]) for r in rounds), max(float(r[3]) for r in rounds))
    return [mean(column) for column in zip(*stages[1:4])] + [mean(hot)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("optimized", type=Path)
    args = parser.parse_args()
    old = read(args.baseline, "ordinary")
    new = read(args.optimized, "t14")
    print("stage,baseline_s,optimized_s,time_saved_pct")
    for name, a, b in zip(["setup", "C2S", "EvalMod", "S2C", "total"], old, new):
        print(f"{name},{a:.6f},{b:.6f},{100 * (1 - b / a):.2f}")

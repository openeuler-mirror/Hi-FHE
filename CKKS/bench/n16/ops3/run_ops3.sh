#!/usr/bin/env bash
set -euo pipefail

# Portable Serial Single-Core N16 20Q Real HMult & HRot1 Comparison Runner (Hi-FHE vs OpenFHE)
# Builds both drivers out-of-tree in a temporary directory (zero changes to CKKS/src)
# and executes them serially on the same core and NUMA policy.
#
# Usage:
#   bash CKKS/bench/n16/ops3/run_ops3.sh [hi|openfhe|all]
#
# Environment overrides:
#   OMP_NUM_THREADS=1         OpenMP thread count (default: 1)
#   OMP_PROC_BIND=true        OpenMP thread affinity (default: true)
#   NUMA_INTERLEAVE=0,1       numactl --interleave nodes (set empty "" to disable)
#   CPU_CORE=16               taskset CPU core (set empty "" to disable)
#   JOBS=8                    Parallel build jobs
#   BUILD_DIR=...             Custom out-of-tree build directory (default: mktemp -d, auto-cleaned)
#   CMAKE_EXTRA_ARGS=...      Extra CMake flags for OpenFHE (e.g. -DOpenFHE_DIR=/path/to/lib/OpenFHE)
#   OUT_DIR=...               Optional directory to save hi_ops3.txt and openfhe_ops3.txt

MODE="${1:-all}"
case "$MODE" in
    hi|openfhe|all) ;;
    *)
        echo "Usage: $0 [hi|openfhe|all]" >&2
        exit 2
        ;;
esac

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HI_DIR="$(cd "$SCRIPT_DIR/../hi" && pwd)"
CPU_CORE="${CPU_CORE-16}"
NUMA_INTERLEAVE="${NUMA_INTERLEAVE-0,1}"
JOBS="${JOBS:-8}"
CMAKE_EXTRA_ARGS="${CMAKE_EXTRA_ARGS:-}"

AUTO_CLEAN_BUILD=0
if [[ -z "${BUILD_DIR:-}" ]]; then
    BUILD_DIR="$(mktemp -d)"
    AUTO_CLEAN_BUILD=1
fi

cleanup() {
    if [[ "$AUTO_CLEAN_BUILD" -eq 1 && -d "$BUILD_DIR" ]]; then
        rm -rf "$BUILD_DIR"
    fi
}
trap cleanup EXIT

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-true}"

RUNNER=()
if [[ -n "$NUMA_INTERLEAVE" ]] && command -v numactl >/dev/null 2>&1; then
    RUNNER+=("numactl" "--interleave=$NUMA_INTERLEAVE")
fi
if [[ -n "$CPU_CORE" ]] && command -v taskset >/dev/null 2>&1; then
    RUNNER+=("taskset" "-c" "$CPU_CORE")
fi

build_hi() {
    local hi_build="$BUILD_DIR/hi"
    mkdir -p "$hi_build"
    python3 -B - "$HI_DIR" "$hi_build" "$SCRIPT_DIR/hi_ops3.cpp" "$JOBS" <<'PY'
import sys
from pathlib import Path
hi_dir = Path(sys.argv[1]).resolve()
hi_build = Path(sys.argv[2]).resolve()
driver = Path(sys.argv[3]).resolve()
jobs = int(sys.argv[4])
sys.path.insert(0, str(hi_dir))
import build
build.check(14)
build.build(hi_build, 14, driver, jobs)
PY
}

build_openfhe() {
    local of_build="$BUILD_DIR/openfhe"
    cmake -S "$SCRIPT_DIR" -B "$of_build" -DCMAKE_BUILD_TYPE=Release ${CMAKE_EXTRA_ARGS}
    cmake --build "$of_build" -j"$JOBS"
}

run_hi() {
    build_hi
    if [[ -n "${OUT_DIR:-}" ]]; then
        mkdir -p "$OUT_DIR"
        "${RUNNER[@]}" "$BUILD_DIR/hi/n16" 2>&1 | tee "$OUT_DIR/hi_ops3.txt"
    else
        "${RUNNER[@]}" "$BUILD_DIR/hi/n16"
    fi
}

run_openfhe() {
    build_openfhe
    if [[ -n "${OUT_DIR:-}" ]]; then
        mkdir -p "$OUT_DIR"
        "${RUNNER[@]}" "$BUILD_DIR/openfhe/openfhe_ops3" 2>&1 | tee "$OUT_DIR/openfhe_ops3.txt"
    else
        "${RUNNER[@]}" "$BUILD_DIR/openfhe/openfhe_ops3"
    fi
}

if [[ "$MODE" == "hi" || "$MODE" == "all" ]]; then
    run_hi
fi
if [[ "$MODE" == "openfhe" || "$MODE" == "all" ]]; then
    run_openfhe
fi

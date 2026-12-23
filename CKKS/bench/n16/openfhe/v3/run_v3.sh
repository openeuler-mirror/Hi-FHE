#!/usr/bin/env bash
set -euo pipefail

# Portable OpenFHE 1.0.4 N16 24Q6P Uninstrumented 1-Cold + 3-Warm Bootstrap Runner
# Reuses ../v2/bench_bootstrap_stages.cpp in an isolated out-of-tree build directory,
# stripping stage_timer/dlfcn hooks and running 1 cold + 3 warm EvalBootstrap rounds.
#
# Usage:
#   bash CKKS/bench/n16/openfhe/v3/run_v3.sh [--build-only]
#
# Environment overrides:
#   OMP_NUM_THREADS=1         OpenMP thread count (default: 1)
#   OMP_PROC_BIND=true        OpenMP thread affinity (default: true)
#   NUMA_INTERLEAVE=0,1       numactl --interleave nodes (set empty "" to disable)
#   CPU_CORE=16               taskset CPU core (set empty "" to disable)
#   JOBS=8                    Parallel build jobs
#   BUILD_DIR=...             Custom build directory (default: mktemp -d, auto-cleaned on exit)
#   CMAKE_EXTRA_ARGS=...      Extra CMake flags (e.g. -DOpenFHE_DIR=/path/to/lib/OpenFHE)
#   LOG_OUT=...               Optional output log file

BUILD_ONLY=0
if [[ $# -eq 1 && "$1" == "--build-only" ]]; then
    BUILD_ONLY=1
elif [[ $# -ne 0 ]]; then
    echo "Usage: $0 [--build-only]" >&2
    exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CPU_CORE="${CPU_CORE-16}"
NUMA_INTERLEAVE="${NUMA_INTERLEAVE-0,1}"
JOBS="${JOBS:-8}"
CMAKE_EXTRA_ARGS="${CMAKE_EXTRA_ARGS:-}"

AUTO_CLEAN_BUILD=0
if [[ -z "${BUILD_DIR:-}" ]]; then
    BUILD_DIR="$(mktemp -d)"
    if [[ "$BUILD_ONLY" -eq 0 ]]; then
        AUTO_CLEAN_BUILD=1
    fi
fi

cleanup() {
    if [[ "$AUTO_CLEAN_BUILD" -eq 1 && -d "$BUILD_DIR" ]]; then
        rm -rf "$BUILD_DIR"
    fi
}
trap cleanup EXIT

python3 -B "$SCRIPT_DIR/prepare_v3.py" "$BUILD_DIR"
cmake -S "$BUILD_DIR" -B "$BUILD_DIR/build" -DCMAKE_BUILD_TYPE=Release ${CMAKE_EXTRA_ARGS}
cmake --build "$BUILD_DIR/build" -j"$JOBS"

BIN="$BUILD_DIR/build/bench_bootstrap_v3"
if [[ "$BUILD_ONLY" -eq 1 ]]; then
    echo "$BIN"
    exit 0
fi

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-true}"

RUNNER=()
if [[ -n "$NUMA_INTERLEAVE" ]] && command -v numactl >/dev/null 2>&1; then
    RUNNER+=("numactl" "--interleave=$NUMA_INTERLEAVE")
fi
if [[ -n "$CPU_CORE" ]] && command -v taskset >/dev/null 2>&1; then
    RUNNER+=("taskset" "-c" "$CPU_CORE")
fi

# Uninstrumented run: no LD_PRELOAD, no CLI args
if [[ -n "${LOG_OUT:-}" ]]; then
    "${RUNNER[@]}" "$BIN" 2>&1 | tee "$LOG_OUT"
else
    "${RUNNER[@]}" "$BIN"
fi

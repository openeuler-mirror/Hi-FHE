#!/usr/bin/env bash
set -euo pipefail

# Portable OpenFHE 1.0.4 V2 Reference Benchmark Runner (No perf dependency, no private paths)
# Builds out-of-tree in a temporary directory and cleans up automatically on exit.
#
# Usage:
#   bash CKKS/bench/n16/openfhe/v2/run_v2.sh [bootstrap|20q|all]
#
# Environment overrides:
#   OMP_NUM_THREADS=1         OpenMP thread count (default: 1)
#   OMP_PROC_BIND=true        OpenMP thread affinity (default: true)
#   NUMA_INTERLEAVE=0,1       numactl --interleave nodes (set empty "" to disable)
#   CPU_CORE=16               taskset CPU core (set empty "" to disable)
#   JOBS=8                    Parallel build jobs
#   BUILD_DIR=...             Custom build directory (default: mktemp -d, auto-cleaned)
#   CMAKE_EXTRA_ARGS=...      Extra CMake flags (e.g. -DOpenFHE_DIR=/path/to/lib/OpenFHE)
#   LOG_OUT=...               Optional output log file

MODE="${1:-all}"
case "$MODE" in
    bootstrap|20q|all) ;;
    *)
        echo "Usage: $0 [bootstrap|20q|all]" >&2
        exit 2
        ;;
esac

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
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

cmake -S "$SCRIPT_DIR" -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release ${CMAKE_EXTRA_ARGS}
cmake --build "$BUILD_DIR" -j"$JOBS"

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-true}"

RUNNER=()
if [[ -n "$NUMA_INTERLEAVE" ]] && command -v numactl >/dev/null 2>&1; then
    RUNNER+=("numactl" "--interleave=$NUMA_INTERLEAVE")
fi
if [[ -n "$CPU_CORE" ]] && command -v taskset >/dev/null 2>&1; then
    RUNNER+=("taskset" "-c" "$CPU_CORE")
fi

run_bootstrap() {
    # LD_PRELOAD applies exclusively to the bootstrap stage-timer binary; no CLI args.
    "${RUNNER[@]}" env LD_PRELOAD="$BUILD_DIR/libstage_timer.so" "$BUILD_DIR/bench_bootstrap_stages"
}

run_20q() {
    "${RUNNER[@]}" "$BUILD_DIR/bench_20q_ops"
}

run_selected() {
    if [[ "$MODE" == "bootstrap" || "$MODE" == "all" ]]; then
        run_bootstrap
    fi
    if [[ "$MODE" == "20q" || "$MODE" == "all" ]]; then
        run_20q
    fi
}

if [[ -n "${LOG_OUT:-}" ]]; then
    run_selected 2>&1 | tee "$LOG_OUT"
else
    run_selected
fi

#!/usr/bin/env bash
set -euo pipefail

# Portable OpenFHE N=65536 (32768 full-slot, 24Q + 6P) CKKS Bootstrapping Benchmark Runner
# Builds in an isolated out-of-tree temporary directory so no binaries pollute the repository.
#
# Environment overrides:
#   CPU_CORE=48            Pin execution to specific logical CPU via taskset (set empty "" to disable)
#   OMP_NUM_THREADS=1      OpenMP thread count (default: 1)
#   RUNS=3                 Number of timed EvalBootstrap runs after 1 warmup run (default: 3)
#   BUILD_DIR=...          Custom build directory (default: temporary mktemp -d, cleaned on exit)
#   CMAKE_EXTRA_ARGS=...   Extra CMake arguments (e.g. -DOpenFHE_DIR=/path/to/lib/OpenFHE)
#   LOG_OUT=...            Optional output log path
#   Q_OUT=...              Optional path to export ordered 24Q+6P moduli list

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CPU_CORE="${CPU_CORE-48}"
RUNS="${RUNS:-3}"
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

CMD=("$BUILD_DIR/bench_openfhe_n16_24q6p" "--runs" "$RUNS")
if [[ -n "${Q_OUT:-}" ]]; then
    CMD+=("--q-out" "$Q_OUT")
fi
if [[ $# -gt 0 ]]; then
    CMD+=("$@")
fi

RUNNER=()
if [[ -n "$CPU_CORE" ]] && command -v taskset >/dev/null 2>&1; then
    RUNNER=("taskset" "-c" "$CPU_CORE")
fi

if [[ -n "${LOG_OUT:-}" ]]; then
    "${RUNNER[@]}" "${CMD[@]}" 2>&1 | tee "$LOG_OUT"
else
    "${RUNNER[@]}" "${CMD[@]}"
fi
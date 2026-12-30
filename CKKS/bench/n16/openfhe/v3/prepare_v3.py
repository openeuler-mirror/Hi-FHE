#!/usr/bin/env python3
"""Generate uninstrumented 1-cold + 3-warm OpenFHE N16 bootstrap benchmark in a build dir.

Reuses CKKS/bench/n16/openfhe/v2/bench_bootstrap_stages.cpp without modifying v2/.
"""
from pathlib import Path
import sys


def replace_once(text: str, old: str, new: str, label: str) -> str:
    count = text.count(old)
    if count != 1:
        raise RuntimeError(f"Expected 1 occurrence for {label}, found {count}")
    return text.replace(old, new, 1)


def main() -> int:
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <build_dir>", file=sys.stderr)
        return 2

    build_dir = Path(sys.argv[1]).resolve()
    v3_dir = Path(__file__).resolve().parent
    v2_dir = v3_dir.parent / "v2"
    v2_src = v2_dir / "bench_bootstrap_stages.cpp"

    if not v2_src.is_file():
        raise FileNotFoundError(f"Missing v2 source: {v2_src}")

    src = v2_src.read_text(encoding="utf-8").replace("\r\n", "\n")

    # 1. Remove dlfcn.h (no LD_PRELOAD stage_timer) and include <algorithm>
    src = replace_once(
        src,
        "#include <dlfcn.h>\n",
        "#include <algorithm>\n",
        "dlfcn include",
    )

    # 2. Generalize /proc/self/status reader to support both VmRSS and VmHWM
    old_status = """static long readVmHWMkB() {
    std::ifstream ifs("/proc/self/status");
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.rfind("VmHWM:", 0) == 0) {
            std::istringstream iss(line.substr(6));
            long v = -1;
            iss >> v;
            return v;
        }
    }
    return -1;
}"""
    new_status = """static long readProcStatuskB(const std::string& field) {
    std::ifstream ifs("/proc/self/status");
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.rfind(field, 0) == 0) {
            std::istringstream iss(line.substr(field.size()));
            long v = -1;
            iss >> v;
            return v;
        }
    }
    return -1;
}

static long readVmHWMkB() {
    return readProcStatuskB("VmHWM:");
}

static long readVmRSSkB() {
    return readProcStatuskB("VmRSS:");
}"""
    src = replace_once(src, old_status, new_status, "status helper")

    # 3. Remove dlsym hooks for stage_timer
    old_dlsym = """    using SetEnFn = void (*)(int);
    using ResetFn = void (*)();
    using PrintFn = void (*)(double);
    auto set_enabled = reinterpret_cast<SetEnFn>(dlsym(RTLD_DEFAULT, "stage_timer_set_enabled"));
    auto reset_timer = reinterpret_cast<ResetFn>(dlsym(RTLD_DEFAULT, "stage_timer_reset"));
    auto print_timer = reinterpret_cast<PrintFn>(dlsym(RTLD_DEFAULT, "stage_timer_print"));
"""
    src = replace_once(src, old_dlsym, "", "stage_timer dlsym hooks")

    # 4. Update INFO banner to reflect uninstrumented build and include VmRSS
    old_info = '              << " | stage_timer=" << (set_enabled ? "active" : "not_loaded")\n'
    new_info = (
        '              << " | instrumentation=none"\n'
        '              << " | VmRSS_before_cold=" << std::fixed << std::setprecision(4)\n'
        '              << (readVmRSSkB() / 1048576.0) << " GiB"\n'
    )
    src = replace_once(src, old_info, new_info, "info banner")

    # 5. Replace 1x warmup + 1x staged run with uninstrumented 1 cold + 3 warm runs
    old_tail_anchor = "    // 1x Warmup (untimed)\n"
    idx = src.find(old_tail_anchor)
    if idx < 0:
        raise RuntimeError("Missing warmup anchor in v2/bench_bootstrap_stages.cpp")

    new_tail = """    // Uninstrumented 1 cold (warmup) + 3 warm (timed) EvalBootstrap runs
    constexpr int numWarmRuns = 3;
    double coldMs = 0.0;
    std::vector<double> warmMs;
    warmMs.reserve(numWarmRuns);

    for (int round = 0; round <= numWarmRuns; ++round) {
        const char* kind = (round == 0) ? "cold" : "warm";
        auto t0 = std::chrono::steady_clock::now();
        auto ctOut = cc->EvalBootstrap(ctIn);
        auto t1 = std::chrono::steady_clock::now();

        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        size_t outQ = ctOut->GetElements()[0].GetNumOfElements();
        size_t outLevel = ctOut->GetLevel();
        size_t outDeg = ctOut->GetNoiseScaleDeg();
        long rssKiB = readVmRSSkB();
        long hwmKiB = readVmHWMkB();

        Plaintext ptOut;
        cc->Decrypt(kp.secretKey, ctOut, &ptOut);
        ptOut->SetLength(numSlots);
        const auto& vals = ptOut->GetCKKSPackedValue();
        double maxErr = 0.0;
        long double sq = 0.0L;
        for (size_t i = 0; i < numSlots; ++i) {
            double e = std::hypot(vals[i].real() - x[i], vals[i].imag());
            if (e > maxErr) maxErr = e;
            sq += static_cast<long double>(e) * e;
        }
        double rmse = std::sqrt(static_cast<double>(sq / static_cast<long double>(numSlots)));

        std::cout << "[ROUND] kind=" << kind
                  << " round=" << round
                  << " time_ms=" << std::fixed << std::setprecision(3) << ms
                  << " time_s=" << std::setprecision(6) << (ms / 1000.0)
                  << " out_Q=" << outQ
                  << " out_level=" << outLevel
                  << " out_deg=" << outDeg
                  << " max_err=" << std::scientific << std::setprecision(6) << maxErr
                  << " rmse=" << rmse
                  << " rss_kib=" << rssKiB
                  << " rss_gib=" << std::fixed << std::setprecision(4) << (rssKiB / 1048576.0)
                  << " hwm_kib=" << hwmKiB
                  << " hwm_gib=" << (hwmKiB / 1048576.0)
                  << std::endl;

        if (round == 0) {
            coldMs = ms;
        } else {
            warmMs.push_back(ms);
        }
    }

    std::vector<double> sortedWarm = warmMs;
    std::sort(sortedWarm.begin(), sortedWarm.end());
    double medianMs = sortedWarm[sortedWarm.size() / 2];
    double meanMs = 0.0;
    for (double v : warmMs) meanMs += v;
    meanMs /= static_cast<double>(warmMs.size());
    long finalRssKiB = readVmRSSkB();
    long finalHwmKiB = readVmHWMkB();

    std::cout << "[SUMMARY] cold_s=" << std::fixed << std::setprecision(6) << (coldMs / 1000.0)
              << " warm_s=" << (warmMs[0] / 1000.0) << "," << (warmMs[1] / 1000.0) << "," << (warmMs[2] / 1000.0)
              << " warm_median_s=" << (medianMs / 1000.0)
              << " warm_mean_s=" << (meanMs / 1000.0)
              << " warm_min_s=" << (sortedWarm.front() / 1000.0)
              << " warm_max_s=" << (sortedWarm.back() / 1000.0)
              << " warm_median_ms=" << std::setprecision(3) << medianMs
              << " warm_mean_ms=" << meanMs
              << " final_rss_kib=" << finalRssKiB
              << " peak_rss_kib=" << finalHwmKiB
              << " peak_rss_gib=" << std::setprecision(4) << (finalHwmKiB / 1048576.0)
              << std::endl;
    return 0;
}
"""
    src = src[:idx] + new_tail

    cmake = """cmake_minimum_required(VERSION 3.16)
project(OpenFHE_N16_24Q6P_V3_Bench CXX)

find_package(OpenFHE REQUIRED)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenFHE_CXX_FLAGS}")

include_directories(${OPENMP_INCLUDES})
include_directories(${OpenFHE_INCLUDE})
include_directories(${OpenFHE_INCLUDE}/third-party/include)
include_directories(${OpenFHE_INCLUDE}/core)
include_directories(${OpenFHE_INCLUDE}/pke)
include_directories(${OpenFHE_INCLUDE}/binfhe)

link_directories(${OpenFHE_LIBDIR})
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenFHE_EXE_LINKER_FLAGS} -Wl,-rpath,${OpenFHE_LIBDIR}")

add_executable(bench_bootstrap_v3 bench_bootstrap_v3.cpp)
target_link_libraries(bench_bootstrap_v3 ${OpenFHE_SHARED_LIBRARIES})
"""

    build_dir.mkdir(parents=True, exist_ok=True)
    (build_dir / "bench_bootstrap_v3.cpp").write_text(src, encoding="utf-8", newline="\n")
    (build_dir / "CMakeLists.txt").write_text(cmake, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

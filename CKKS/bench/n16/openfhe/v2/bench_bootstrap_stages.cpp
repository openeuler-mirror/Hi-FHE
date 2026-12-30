#include "openfhe.h"

#include <dlfcn.h>
#include <omp.h>
#include <chrono>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace lbcrypto;

static long readVmHWMkB() {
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
}

int main() {
    constexpr uint32_t ringDim = 65536;
    constexpr uint32_t numSlots = 32768;
    constexpr uint32_t multDepth = 23;
    constexpr uint32_t firstModSize = 54;
    constexpr uint32_t scaleModSize = 53;
    constexpr uint32_t numLargeDigits = 4;
    constexpr uint32_t inputLevel = 22;  // 24 - 22 = 2 remaining Q limbs

    using SetEnFn = void (*)(int);
    using ResetFn = void (*)();
    using PrintFn = void (*)(double);
    auto set_enabled = reinterpret_cast<SetEnFn>(dlsym(RTLD_DEFAULT, "stage_timer_set_enabled"));
    auto reset_timer = reinterpret_cast<ResetFn>(dlsym(RTLD_DEFAULT, "stage_timer_reset"));
    auto print_timer = reinterpret_cast<PrintFn>(dlsym(RTLD_DEFAULT, "stage_timer_print"));

    CCParams<CryptoContextCKKSRNS> parameters;
    parameters.SetRingDim(ringDim);
    parameters.SetBatchSize(numSlots);
    parameters.SetMultiplicativeDepth(multDepth);
    parameters.SetFirstModSize(firstModSize);
    parameters.SetScalingModSize(scaleModSize);
    parameters.SetScalingTechnique(FIXEDMANUAL);
    parameters.SetSecretKeyDist(SPARSE_TERNARY);
    parameters.SetKeySwitchTechnique(HYBRID);
    parameters.SetNumLargeDigits(numLargeDigits);
    parameters.SetSecurityLevel(HEStd_128_classic);

    auto cc = GenCryptoContext(parameters);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE);
    cc->Enable(FHE);

    cc->EvalBootstrapSetup({3, 3}, {0, 0}, numSlots);
    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);
    cc->EvalBootstrapKeyGen(kp.secretKey, numSlots);

    auto cryptoParams = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    size_t sizeQ = cryptoParams->GetElementParams()->GetParams().size();
    size_t sizeP = cryptoParams->GetParamsP()->GetParams().size();

    std::vector<double> x(numSlots);
    for (size_t i = 0; i < numSlots; ++i) {
        x[i] = static_cast<double>(i % 10) / 10.0;
    }
    auto pt = cc->MakeCKKSPackedPlaintext(x, 1, inputLevel, nullptr, numSlots);
    pt->SetLength(numSlots);
    auto ctIn = cc->Encrypt(kp.publicKey, pt);

    size_t inQ = ctIn->GetElements()[0].GetNumOfElements();
    std::cout << "[INFO] OpenFHE " << GetOPENFHEVersion()
              << " | omp_threads=" << omp_get_max_threads()
              << " | Q/P=" << sizeQ << "Q/" << sizeP << "P"
              << " | in_Q=" << inQ
              << " | stage_timer=" << (set_enabled ? "active" : "not_loaded")
              << " | VmHWM_before_warmup=" << std::fixed << std::setprecision(4)
              << (readVmHWMkB() / 1048576.0) << " GiB" << std::endl;

    if (sizeQ != 24 || sizeP != 6 || inQ != 2) {
        std::cerr << "[ERROR] Parameter mismatch! Expected 24Q6P and in_Q=2.\n";
        return 1;
    }

    // 1x Warmup (untimed)
    if (set_enabled) set_enabled(0);
    auto tW0 = std::chrono::steady_clock::now();
    auto ctOut = cc->EvalBootstrap(ctIn);
    auto tW1 = std::chrono::steady_clock::now();
    std::cout << "[TIME] Warmup: " << std::fixed << std::setprecision(3)
              << std::chrono::duration<double, std::milli>(tW1 - tW0).count() << " ms" << std::endl;

    // 1x Stage-Timed EvalBootstrap Run
    if (reset_timer) reset_timer();
    if (set_enabled) set_enabled(1);
    auto t0 = std::chrono::steady_clock::now();
    ctOut = cc->EvalBootstrap(ctIn);
    auto t1 = std::chrono::steady_clock::now();
    if (set_enabled) set_enabled(0);

    double bootMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "[TIME] Timed EvalBootstrap: " << std::fixed << std::setprecision(3)
              << bootMs << " ms (" << (bootMs / 1000.0) << " s) | out_Q="
              << ctOut->GetElements()[0].GetNumOfElements()
              << " | out_deg=" << ctOut->GetNoiseScaleDeg()
              << " | PeakRSS=" << std::setprecision(4)
              << (readVmHWMkB() / 1048576.0) << " GiB" << std::endl;
    if (print_timer) print_timer(bootMs);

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
    std::cout << "[ACCURACY] MaxErr=" << std::scientific << std::setprecision(6) << maxErr
              << " | RMSE=" << std::sqrt(static_cast<double>(sq / static_cast<long double>(numSlots)))
              << std::endl;
    return 0;
}

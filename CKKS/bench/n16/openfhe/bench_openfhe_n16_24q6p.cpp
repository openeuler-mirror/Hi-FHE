#include "openfhe.h"

#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

using namespace lbcrypto;

struct ProcMemInfo {
    long vmRSS_kB = -1;
    long vmHWM_kB = -1;
};

ProcMemInfo ReadProcMem() {
    ProcMemInfo info;
    std::ifstream ifs("/proc/self/status");
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.rfind("VmRSS:", 0) == 0) {
            std::istringstream iss(line.substr(6));
            iss >> info.vmRSS_kB;
        } else if (line.rfind("VmHWM:", 0) == 0) {
            std::istringstream iss(line.substr(6));
            iss >> info.vmHWM_kB;
        }
    }
    return info;
}

void PrintMem(const std::string& stage) {
    auto m = ReadProcMem();
    std::cout << "[MEM] " << stage
              << " | VmRSS = " << m.vmRSS_kB << " kB (" << std::fixed << std::setprecision(2) << (m.vmRSS_kB / 1048576.0) << " GiB)"
              << " | VmHWM (Peak RSS) = " << m.vmHWM_kB << " kB (" << (m.vmHWM_kB / 1048576.0) << " GiB)"
              << std::endl;
}

int main(int argc, char* argv[]) {
    bool dumpOnly = false;
    uint32_t multDepth = 23;      // Total Q moduli L = multDepth + 1 = 24
    uint32_t numLargeDigits = 4;  // 24 / 4 = 6 special primes P (24Q + 6P)
    bool disableSecCheck = false;
    int timedRuns = 3;
    std::string qDumpPath = "";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--dump-only") {
            dumpOnly = true;
        } else if (arg == "--notset-sec") {
            disableSecCheck = true;
        } else if (arg == "--mult-depth" && i + 1 < argc) {
            multDepth = static_cast<uint32_t>(std::stoul(argv[++i]));
        } else if (arg == "--num-large-digits" && i + 1 < argc) {
            numLargeDigits = static_cast<uint32_t>(std::stoul(argv[++i]));
        } else if (arg == "--runs" && i + 1 < argc) {
            timedRuns = std::stoi(argv[++i]);
        } else if (arg == "--q-out" && i + 1 < argc) {
            qDumpPath = argv[++i];
        }
    }

    if (timedRuns < 1) {
        std::cerr << "ERROR: --runs must be >= 1" << std::endl;
        return 1;
    }

    const uint32_t ringDim = 65536;
    const uint32_t numSlots = 32768;
    const uint32_t firstModSize = 54;
    const uint32_t scalingModSize = 53;
    const std::vector<uint32_t> levelBudget = {3, 3};
    const std::vector<uint32_t> bsgsDim = {0, 0};

    std::cout << "============================================================\n";
    std::cout << "OpenFHE N=65536 (24Q + 6P) CKKS Bootstrapping Benchmark\n";
    std::cout << "OpenFHE Version       : " << GetOPENFHEVersion() << "\n";
    std::cout << "MATHBACKEND           : " << MATHBACKEND << " | NATIVEINT: " << NATIVEINT << "\n";
    std::cout << "omp_get_max_threads() : " << omp_get_max_threads() << "\n";
    std::cout << "RingDimension (N)     : " << ringDim << "\n";
    std::cout << "Slots                 : " << numSlots << " (full packing N/2)\n";
    std::cout << "Target Q Moduli (L)   : " << (multDepth + 1) << " (MultiplicativeDepth=" << multDepth << ")\n";
    std::cout << "FirstModSize          : " << firstModSize << " bits\n";
    std::cout << "ScalingModSize (logp) : " << scalingModSize << " bits\n";
    std::cout << "ScalingTechnique      : FIXEDMANUAL\n";
    std::cout << "SecretKeyDist         : SPARSE_TERNARY (h=64)\n";
    std::cout << "KeySwitchTechnique    : HYBRID (numLargeDigits=" << numLargeDigits << ")\n";
    std::cout << "SecurityLevel         : " << (disableSecCheck ? "HEStd_NotSet (disabled for alignment)" : "HEStd_128_classic") << "\n";
    std::cout << "LevelBudget           : {" << levelBudget[0] << ", " << levelBudget[1] << "}\n";
    std::cout << "BootstrappingDepth    : " << FHECKKSRNS::GetBootstrapDepth(9, levelBudget, SPARSE_TERNARY) << "\n";
    std::cout << "============================================================" << std::endl;

    CCParams<CryptoContextCKKSRNS> parameters;
    parameters.SetRingDim(ringDim);
    parameters.SetBatchSize(numSlots);
    parameters.SetMultiplicativeDepth(multDepth);
    parameters.SetFirstModSize(firstModSize);
    parameters.SetScalingModSize(scalingModSize);
    parameters.SetScalingTechnique(FIXEDMANUAL);
    parameters.SetSecretKeyDist(SPARSE_TERNARY);
    parameters.SetKeySwitchTechnique(HYBRID);
    parameters.SetNumLargeDigits(numLargeDigits);
    parameters.SetSecurityLevel(disableSecCheck ? HEStd_NotSet : HEStd_128_classic);

    auto t0 = std::chrono::steady_clock::now();
    CryptoContext<DCRTPoly> cc = GenCryptoContext(parameters);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE);
    cc->Enable(FHE);
    auto t1 = std::chrono::steady_clock::now();

    std::cout << "[TIME] GenCryptoContext: "
              << std::chrono::duration<double, std::milli>(t1 - t0).count() << " ms\n";
    std::cout << "Actual RingDim: " << cc->GetRingDimension()
              << " | CyclotomicOrder (M): " << cc->GetCyclotomicOrder() << std::endl;
    PrintMem("After GenCryptoContext");

    const auto cryptoParams = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const auto& paramsQ = cryptoParams->GetElementParams()->GetParams();
    const auto& paramsQP = cryptoParams->GetParamsQP()->GetParams();
    const size_t sizeQ = paramsQ.size();
    const size_t sizeQP = paramsQP.size();
    const size_t sizeP = sizeQP - sizeQ;

    double totalLogQ = 0.0;
    double totalLogP = 0.0;
    for (size_t i = 0; i < sizeQ; ++i) {
        totalLogQ += std::log2(paramsQ[i]->GetModulus().ConvertToDouble());
    }
    for (size_t i = sizeQ; i < sizeQP; ++i) {
        totalLogP += std::log2(paramsQP[i]->GetModulus().ConvertToDouble());
    }

    std::cout << "Actual sizeQ (L) = " << sizeQ
              << " (sum log2(q_i) = " << std::fixed << std::setprecision(2) << totalLogQ << " bits)"
              << " | Actual sizeP (K) = " << sizeP
              << " (sum log2(p_k) = " << totalLogP << " bits)"
              << " | sum log2(QP) = " << (totalLogQ + totalLogP) << " bits" << std::endl;

    const size_t expectedQ = multDepth + 1;
    const size_t expectedP = (expectedQ + numLargeDigits - 1) / numLargeDigits;
    if (sizeQ != expectedQ || sizeP != expectedP) {
        std::cerr << "ERROR: Expected " << expectedQ << "Q + " << expectedP
                  << "P, got sizeQ=" << sizeQ << ", sizeP=" << sizeP << std::endl;
        return 5;
    }

    auto dumpModuli = [&](std::ostream& os) {
        os << "# OpenFHE " << GetOPENFHEVersion() << " N=" << cc->GetRingDimension()
           << " CKKS RNS Moduli List (" << sizeQ << "Q + " << sizeP << "P, FIXEDMANUAL, depth=" << multDepth
           << ", firstMod=" << firstModSize << ", scaleMod=" << scalingModSize
           << ", SPARSE_TERNARY h=64, HYBRID numLargeDigits=" << numLargeDigits << ", levelBudget={3,3})\n";
        os << "# Order convention: Q[0] is the base/first modulus (54-bit, lowest tower kept until ModUp);\n";
        os << "# Input with 2 remaining Q moduli keeps Q[0] and Q[1]; Rescale/ModReduce drops from highest index Q[" << (sizeQ - 1) << "] downward.\n";
        os << "# sizeQ = " << sizeQ << ", sizeP = " << sizeP
           << ", log2(Q) = " << std::fixed << std::setprecision(4) << totalLogQ
           << ", log2(P) = " << totalLogP << ", log2(QP) = " << (totalLogQ + totalLogP) << "\n\n";
        os << "[Q_MODULI_ORDER_0_TO_" << (sizeQ - 1) << "]\n";
        for (size_t i = 0; i < sizeQ; ++i) {
            uint64_t val = paramsQ[i]->GetModulus().ConvertToInt<uint64_t>();
            uint64_t root = paramsQ[i]->GetRootOfUnity().ConvertToInt<uint64_t>();
            double bits = std::log2(static_cast<double>(val));
            os << "Q[" << std::setw(2) << i << "] = " << val
               << " (0x" << std::hex << val << std::dec
               << ", " << std::fixed << std::setprecision(4) << bits << " bits"
               << ", root2N=" << root << ")\n";
        }
        os << "\n[P_SPECIAL_MODULI_ORDER_0_TO_" << (sizeP - 1) << "]\n";
        for (size_t i = 0; i < sizeP; ++i) {
            uint64_t val = paramsQP[sizeQ + i]->GetModulus().ConvertToInt<uint64_t>();
            uint64_t root = paramsQP[sizeQ + i]->GetRootOfUnity().ConvertToInt<uint64_t>();
            double bits = std::log2(static_cast<double>(val));
            os << "P[" << std::setw(2) << i << "] = " << val
               << " (0x" << std::hex << val << std::dec
               << ", " << std::fixed << std::setprecision(4) << bits << " bits"
               << ", root2N=" << root << ")\n";
        }
        os << "\n[CPP_QVEC_INITIALIZER]\nqVec = {\n    ";
        for (size_t i = 0; i < sizeQ; ++i) {
            uint64_t val = paramsQ[i]->GetModulus().ConvertToInt<uint64_t>();
            os << val << "ULL" << (i + 1 < sizeQ ? ", " : "");
            if ((i + 1) % 4 == 0 && i + 1 < sizeQ) os << "\n    ";
        }
        os << "\n};\n\n[CPP_PVEC_INITIALIZER]\npVec = {\n    ";
        for (size_t i = 0; i < sizeP; ++i) {
            uint64_t val = paramsQP[sizeQ + i]->GetModulus().ConvertToInt<uint64_t>();
            os << val << "ULL" << (i + 1 < sizeP ? ", " : "");
        }
        os << "\n};\n";
    };

    dumpModuli(std::cout);
    if (!qDumpPath.empty()) {
        std::ofstream qfs(qDumpPath);
        if (!qfs) {
            std::cerr << "ERROR: Failed to open Q output file: " << qDumpPath << std::endl;
            return 2;
        }
        dumpModuli(qfs);
        qfs.close();
        std::cout << "[INFO] Exported full " << sizeQ << "Q + " << sizeP << "P prime list to: " << qDumpPath << std::endl;
    }

    if (dumpOnly) {
        return 0;
    }

    // 1. Offline Bootstrap Setup (excluded from timed EvalBootstrap)
    auto tSetup0 = std::chrono::steady_clock::now();
    cc->EvalBootstrapSetup(levelBudget, bsgsDim, numSlots);
    auto tSetup1 = std::chrono::steady_clock::now();
    std::cout << "[TIME] EvalBootstrapSetup (excluded): "
              << std::chrono::duration<double, std::milli>(tSetup1 - tSetup0).count() << " ms" << std::endl;
    PrintMem("After EvalBootstrapSetup");

    // 2. Offline Key Generation (excluded from timed EvalBootstrap)
    auto tKey0 = std::chrono::steady_clock::now();
    auto keyPair = cc->KeyGen();
    cc->EvalMultKeyGen(keyPair.secretKey);
    cc->EvalBootstrapKeyGen(keyPair.secretKey, numSlots);
    auto tKey1 = std::chrono::steady_clock::now();
    std::cout << "[TIME] KeyGen + EvalMultKeyGen + EvalBootstrapKeyGen (excluded): "
              << std::chrono::duration<double, std::milli>(tKey1 - tKey0).count() << " ms" << std::endl;
    PrintMem("After EvalBootstrapKeyGen");

    // 3. Prepare input vector x[i] = (i % 10) / 10.0, 32768 full slots, remaining Q = 2 (level = sizeQ - 2)
    std::vector<double> x(numSlots);
    for (size_t i = 0; i < numSlots; ++i) {
        x[i] = static_cast<double>(i % 10) / 10.0;
    }

    const uint32_t inputLevel = static_cast<uint32_t>(sizeQ - 2);
    Plaintext ptxt = cc->MakeCKKSPackedPlaintext(x, 1, inputLevel, nullptr, numSlots);
    ptxt->SetLength(numSlots);
    auto ctxtIn = cc->Encrypt(keyPair.publicKey, ptxt);

    const size_t inRemainingQ = ctxtIn->GetElements()[0].GetNumOfElements();
    std::cout << "[INPUT] Ciphertext Level = " << ctxtIn->GetLevel()
              << " | NoiseScaleDeg = " << ctxtIn->GetNoiseScaleDeg()
              << " | ScalingFactor = " << std::scientific << std::setprecision(6) << ctxtIn->GetScalingFactor() << std::fixed
              << " | Remaining Q moduli = " << inRemainingQ << " (";
    for (size_t i = 0; i < inRemainingQ; ++i) {
        std::cout << "Q[" << i << "]=" << ctxtIn->GetElements()[0].GetParams()->GetParams()[i]->GetModulus()
                  << (i + 1 < inRemainingQ ? ", " : "");
    }
    std::cout << ")" << std::endl;

    if (inRemainingQ != 2) {
        std::cerr << "ERROR: Expected 2 remaining Q moduli at input, got " << inRemainingQ << std::endl;
        return 3;
    }

    // 4. Warmup Run (1x, excluded from timed statistics)
    std::cout << "[RUN] Starting Warmup EvalBootstrap..." << std::endl;
    auto tWarm0 = std::chrono::steady_clock::now();
    auto ctxtOut = cc->EvalBootstrap(ctxtIn);
    auto tWarm1 = std::chrono::steady_clock::now();
    double warmupMs = std::chrono::duration<double, std::milli>(tWarm1 - tWarm0).count();
    std::cout << "[TIME] Warmup EvalBootstrap: " << std::fixed << std::setprecision(3) << warmupMs
              << " ms (" << (warmupMs / 1000.0) << " s)" << std::endl;
    PrintMem("After Warmup EvalBootstrap");

    // 5. Timed Runs
    std::vector<double> runMs;
    runMs.reserve(timedRuns);
    for (int r = 0; r < timedRuns; ++r) {
        auto tr0 = std::chrono::steady_clock::now();
        ctxtOut = cc->EvalBootstrap(ctxtIn);
        auto tr1 = std::chrono::steady_clock::now();
        double dt = std::chrono::duration<double, std::milli>(tr1 - tr0).count();
        runMs.push_back(dt);
        std::cout << "[TIME] Timed Run #" << (r + 1) << ": " << std::fixed << std::setprecision(3) << dt
                  << " ms (" << (dt / 1000.0) << " s)" << std::endl;
        PrintMem("After Timed Run #" + std::to_string(r + 1));
    }

    double sumMs = std::accumulate(runMs.begin(), runMs.end(), 0.0);
    double meanMs = sumMs / runMs.size();
    std::vector<double> sortedMs = runMs;
    std::sort(sortedMs.begin(), sortedMs.end());
    double medianMs = sortedMs[sortedMs.size() / 2];
    double minMs = sortedMs.front();
    double maxMs = sortedMs.back();
    double sqDiff = 0.0;
    for (double v : runMs) sqDiff += (v - meanMs) * (v - meanMs);
    double stdMs = std::sqrt(sqDiff / runMs.size());

    // 6. Output Ciphertext Status & Full-Slot Accuracy Evaluation
    const size_t outRemainingQ = ctxtOut->GetElements()[0].GetNumOfElements();
    std::cout << "[OUTPUT] Ciphertext Level = " << ctxtOut->GetLevel()
              << " | NoiseScaleDeg = " << ctxtOut->GetNoiseScaleDeg()
              << " | ScalingFactor = " << std::scientific << std::setprecision(6) << ctxtOut->GetScalingFactor() << std::fixed
              << " | Output Remaining Q moduli = " << outRemainingQ
              << " (Q[0..Q[" << (outRemainingQ - 1) << "]])" << std::endl;

    Plaintext ptxtOut;
    cc->Decrypt(keyPair.secretKey, ctxtOut, &ptxtOut);
    ptxtOut->SetLength(numSlots);
    const std::vector<std::complex<double>> outVals = ptxtOut->GetCKKSPackedValue();

    if (outVals.size() < numSlots) {
        std::cerr << "ERROR: Decrypted slot count " << outVals.size() << " < " << numSlots << std::endl;
        return 4;
    }

    double maxComplexErr = 0.0;
    double maxRealErr = 0.0;
    double maxImagErr = 0.0;
    size_t maxErrIdx = 0;
    long double sumSqComplexErr = 0.0L;
    long double sumSqRealErr = 0.0L;

    for (size_t i = 0; i < numSlots; ++i) {
        if (!std::isfinite(outVals[i].real()) || !std::isfinite(outVals[i].imag())) {
            std::cerr << "ERROR: Non-finite decrypted value at slot " << i << std::endl;
            return 6;
        }
        double refRe = x[i];
        double dRe = outVals[i].real() - refRe;
        double dIm = outVals[i].imag() - 0.0;
        double cErr = std::hypot(dRe, dIm);
        if (cErr > maxComplexErr) {
            maxComplexErr = cErr;
            maxErrIdx = i;
        }
        if (std::abs(dRe) > maxRealErr) maxRealErr = std::abs(dRe);
        if (std::abs(dIm) > maxImagErr) maxImagErr = std::abs(dIm);
        sumSqComplexErr += static_cast<long double>(dRe) * dRe + static_cast<long double>(dIm) * dIm;
        sumSqRealErr += static_cast<long double>(dRe) * dRe;
    }

    double rmseComplex = static_cast<double>(std::sqrt(sumSqComplexErr / static_cast<long double>(numSlots)));
    double rmseReal = static_cast<double>(std::sqrt(sumSqRealErr / static_cast<long double>(numSlots)));
    auto finalMem = ReadProcMem();

    std::cout << "============================================================\n";
    std::cout << "[SUMMARY] OpenFHE " << GetOPENFHEVersion() << " N=" << ringDim
              << " (" << sizeQ << "Q+" << sizeP << "P) Full-Slot (" << numSlots << ") CKKS Bootstrapping\n";
    std::cout << "  Confirmed RNS Config      : " << sizeQ << "Q + " << sizeP
              << "P (numLargeDigits=" << numLargeDigits << ", log2(QP)=" << std::fixed << std::setprecision(2) << (totalLogQ + totalLogP) << ")\n";
    std::cout << "  Input Remaining Q         : " << inRemainingQ << " / " << sizeQ << " (level=" << ctxtIn->GetLevel() << ")\n";
    std::cout << "  Output Remaining Q        : " << outRemainingQ << " / " << sizeQ
              << " (level=" << ctxtOut->GetLevel() << ", NoiseScaleDeg=" << ctxtOut->GetNoiseScaleDeg() << ")\n";
    std::cout << "  Warmup Latency            : " << std::fixed << std::setprecision(3) << warmupMs << " ms (" << (warmupMs / 1000.0) << " s)\n";
    std::cout << "  Timed Runs (" << timedRuns << "x) Mean      : " << meanMs << " ms (" << (meanMs / 1000.0) << " s)\n";
    std::cout << "  Timed Runs Median         : " << medianMs << " ms (" << (medianMs / 1000.0) << " s)\n";
    std::cout << "  Timed Runs Min / Max / SD : " << minMs << " / " << maxMs << " / " << stdMs << " ms\n";
    std::cout << std::scientific << std::setprecision(8);
    std::cout << "  Full-Slot Max Complex Err : " << maxComplexErr << " (at slot " << maxErrIdx
              << ", -log2 = " << std::fixed << std::setprecision(2) << (-std::log2(maxComplexErr)) << " bits)\n";
    std::cout << std::scientific << std::setprecision(8);
    std::cout << "  Full-Slot Max |dRe|/|dIm| : " << maxRealErr << " / " << maxImagErr << "\n";
    std::cout << "  Full-Slot Complex RMSE    : " << rmseComplex
              << " (-log2 = " << std::fixed << std::setprecision(2) << (-std::log2(rmseComplex)) << " bits)\n";
    std::cout << std::scientific << std::setprecision(8);
    std::cout << "  Full-Slot Real-Only RMSE  : " << rmseReal << "\n";
    std::cout << std::fixed << std::setprecision(2);
    std::cout << "  Peak RSS (VmHWM)          : " << finalMem.vmHWM_kB << " kB ("
              << (finalMem.vmHWM_kB / 1024.0) << " MiB / " << (finalMem.vmHWM_kB / 1048576.0) << " GiB)\n";
    std::cout << "  Sample Slots [0..9]       :\n";
    for (size_t i = 0; i < 10; ++i) {
        std::cout << "    slot[" << i << "] ref=" << std::fixed << std::setprecision(6) << x[i]
                  << " | got=(" << std::setprecision(10) << outVals[i].real() << ", " << outVals[i].imag() << ")\n";
    }
    std::cout << "============================================================" << std::endl;

    return 0;
}
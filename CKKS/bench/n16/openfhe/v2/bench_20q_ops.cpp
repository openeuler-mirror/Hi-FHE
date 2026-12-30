#include "openfhe.h"

#include <omp.h>
#include <algorithm>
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

static double medianOf(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    if (n == 0) return 0.0;
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static void computeError(const std::vector<std::complex<double>>& got,
                         const std::vector<double>& ref,
                         double& maxErr,
                         double& rmse) {
    maxErr = 0.0;
    long double sq = 0.0L;
    const size_t n = ref.size();
    for (size_t i = 0; i < n; ++i) {
        double dr = got[i].real() - ref[i];
        double di = got[i].imag();
        double e = std::hypot(dr, di);
        if (e > maxErr) maxErr = e;
        sq += static_cast<long double>(e) * e;
    }
    rmse = std::sqrt(static_cast<double>(sq / static_cast<long double>(n)));
}

int main() {
    constexpr uint32_t ringDim = 65536;
    constexpr uint32_t numSlots = 32768;
    constexpr uint32_t multDepth = 23;
    constexpr uint32_t firstModSize = 54;
    constexpr uint32_t scaleModSize = 53;
    constexpr uint32_t numLargeDigits = 4;
    constexpr uint32_t targetRemQ = 20;
    constexpr uint32_t inputLevel = (multDepth + 1) - targetRemQ;  // 24 - 20 = 4
    constexpr int numRuns = 3;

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

    auto tSetup0 = std::chrono::steady_clock::now();
    auto cc = GenCryptoContext(parameters);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);

    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);
    cc->EvalRotateKeyGen(kp.secretKey, {1});
    auto tSetup1 = std::chrono::steady_clock::now();

    auto cryptoParams = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    size_t sizeQ = cryptoParams->GetElementParams()->GetParams().size();
    size_t sizeP = cryptoParams->GetParamsP()->GetParams().size();

    std::cout << "================ OPENFHE 1.0.4 20Q MICRO-BENCH ================\n";
    std::cout << "OpenFHE Version : " << GetOPENFHEVersion() << "\n";
    std::cout << "OMP max threads : " << omp_get_max_threads() << "\n";
    std::cout << "RingDim / Slots : " << cc->GetRingDimension() << " / " << numSlots << "\n";
    std::cout << "Total Q / P     : " << sizeQ << "Q / " << sizeP << "P\n";
    std::cout << "Setup+KeyGen    : " << std::fixed << std::setprecision(3)
              << std::chrono::duration<double, std::milli>(tSetup1 - tSetup0).count() << " ms\n";

    std::vector<double> x(numSlots);
    std::vector<double> refSq(numSlots);
    std::vector<double> refRot1(numSlots);
    for (size_t i = 0; i < numSlots; ++i) {
        x[i] = static_cast<double>(i % 10) / 10.0;
        refSq[i] = x[i] * x[i];
    }
    for (size_t i = 0; i < numSlots; ++i) {
        refRot1[i] = x[(i + 1) % numSlots];
    }

    auto pt = cc->MakeCKKSPackedPlaintext(x, 1, inputLevel, nullptr, numSlots);
    pt->SetLength(numSlots);
    auto ctIn = cc->Encrypt(kp.publicKey, pt);

    std::cout << "Input ct        : remQ=" << ctIn->GetElements()[0].GetNumOfElements()
              << " level=" << ctIn->GetLevel()
              << " noiseScaleDeg=" << ctIn->GetNoiseScaleDeg()
              << " log2(scale)=" << std::fixed << std::setprecision(4)
              << std::log2(ctIn->GetScalingFactor()) << "\n";

    if (sizeQ != 24 || sizeP != 6 || ctIn->GetElements()[0].GetNumOfElements() != targetRemQ) {
        std::cerr << "[ERROR] Parameter mismatch! Expected 24Q6P and remQ=20.\n";
        return 1;
    }

    // ---------------- Op 1: EvalSquare (incl. relin) + 1x ModReduceInPlace ----------------
    {
        auto ctWarm = cc->EvalSquare(ctIn);
        size_t preRescaleQ = ctWarm->GetElements()[0].GetNumOfElements();
        size_t preRescaleDeg = ctWarm->GetNoiseScaleDeg();
        size_t preRescalePolys = ctWarm->GetElements().size();
        cc->ModReduceInPlace(ctWarm);
        size_t postRescaleQ = ctWarm->GetElements()[0].GetNumOfElements();
        size_t postRescaleDeg = ctWarm->GetNoiseScaleDeg();
        size_t postRescalePolys = ctWarm->GetElements().size();

        std::cout << "\n[Op1: EvalSquare (incl. relin) + ModReduceInPlace]\n";
        std::cout << "  After EvalSquare : remQ=" << preRescaleQ
                  << " polys=" << preRescalePolys << " deg=" << preRescaleDeg << "\n";
        std::cout << "  After Rescale    : remQ=" << postRescaleQ
                  << " polys=" << postRescalePolys << " deg=" << postRescaleDeg
                  << " log2(scale)=" << std::log2(ctWarm->GetScalingFactor()) << "\n";

        std::vector<double> totalMs, sqMs, rsMs;
        Ciphertext<DCRTPoly> ctLast;
        for (int r = 0; r < numRuns; ++r) {
            auto t0 = std::chrono::steady_clock::now();
            auto ctSq = cc->EvalSquare(ctIn);
            auto t1 = std::chrono::steady_clock::now();
            cc->ModReduceInPlace(ctSq);
            auto t2 = std::chrono::steady_clock::now();

            double dSq = std::chrono::duration<double, std::milli>(t1 - t0).count();
            double dRs = std::chrono::duration<double, std::milli>(t2 - t1).count();
            double dTot = std::chrono::duration<double, std::milli>(t2 - t0).count();
            sqMs.push_back(dSq);
            rsMs.push_back(dRs);
            totalMs.push_back(dTot);
            ctLast = ctSq;
            std::cout << "  Run " << (r + 1) << " : total=" << std::fixed << std::setprecision(3)
                      << dTot << " ms (EvalSquare=" << dSq << " ms, Rescale=" << dRs << " ms)\n";
        }
        Plaintext ptOut;
        cc->Decrypt(kp.secretKey, ctLast, &ptOut);
        ptOut->SetLength(numSlots);
        double maxErr = 0.0, rmse = 0.0;
        computeError(ptOut->GetCKKSPackedValue(), refSq, maxErr, rmse);
        std::cout << "  Median Total : " << std::fixed << std::setprecision(3) << medianOf(totalMs)
                  << " ms (EvalSquare med=" << medianOf(sqMs)
                  << " ms, Rescale med=" << medianOf(rsMs) << " ms)\n";
        std::cout << "  Accuracy     : MaxErr=" << std::scientific << std::setprecision(6) << maxErr
                  << " | RMSE=" << rmse << "\n";
    }

    // ---------------- Op 2: EvalRotate(ctIn, 1) (left rotate by 1, regular path) ----------------
    {
        auto ctWarm = cc->EvalRotate(ctIn, 1);
        std::cout << "\n[Op2: EvalRotate(ct, +1) (left rot 1, regular path, pre-gen key)]\n";
        std::cout << "  After EvalRotate : remQ=" << ctWarm->GetElements()[0].GetNumOfElements()
                  << " polys=" << ctWarm->GetElements().size()
                  << " deg=" << ctWarm->GetNoiseScaleDeg()
                  << " log2(scale)=" << std::fixed << std::setprecision(4)
                  << std::log2(ctWarm->GetScalingFactor()) << "\n";

        std::vector<double> rotMs;
        Ciphertext<DCRTPoly> ctLast;
        for (int r = 0; r < numRuns; ++r) {
            auto t0 = std::chrono::steady_clock::now();
            auto ctRot = cc->EvalRotate(ctIn, 1);
            auto t1 = std::chrono::steady_clock::now();
            double dRot = std::chrono::duration<double, std::milli>(t1 - t0).count();
            rotMs.push_back(dRot);
            ctLast = ctRot;
            std::cout << "  Run " << (r + 1) << " : " << std::fixed << std::setprecision(3)
                      << dRot << " ms\n";
        }
        Plaintext ptOut;
        cc->Decrypt(kp.secretKey, ctLast, &ptOut);
        ptOut->SetLength(numSlots);
        double maxErr = 0.0, rmse = 0.0;
        computeError(ptOut->GetCKKSPackedValue(), refRot1, maxErr, rmse);
        std::cout << "  Median Total : " << std::fixed << std::setprecision(3) << medianOf(rotMs) << " ms\n";
        std::cout << "  Accuracy     : MaxErr=" << std::scientific << std::setprecision(6) << maxErr
                  << " | RMSE=" << rmse << "\n";
    }

    std::cout << "\nPeakRSS (VmHWM) : " << std::fixed << std::setprecision(4)
              << (readVmHWMkB() / 1048576.0) << " GiB\n";
    std::cout << "===============================================================" << std::endl;
    return 0;
}

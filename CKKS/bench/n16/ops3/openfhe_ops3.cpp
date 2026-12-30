// N16 20Q Real HMult (two distinct ciphertexts, with & without Rescale) + HRot1 driver for OpenFHE 1.0.4.
// Parameters match CKKS/bench/n16/openfhe/v2/bench_20q_ops.cpp (N=65536, 32768 slots, 24Q6P, FIXEDMANUAL, 54/53, h=64).
// Ops (all at remQ=20, level=4, scale=2^53, 1 warmup + 3 timed runs, median reported, excluding encrypt/decrypt):
//   1. HMult (two distinct ciphertexts ct1, ct2, incl. relinearization) WITHOUT Rescale (20Q -> 20Q)
//   2. HMult (two distinct ciphertexts ct1, ct2, incl. relinearization) WITH 1x Rescale (20Q -> 19Q)
//   3. Regular EvalRotate(ct1, +1) with pre-generated rotation key (20Q -> 20Q)
#include "openfhe.h"

#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace lbcrypto;

static long readStatusKiB(const std::string& prefix) {
    std::ifstream ifs("/proc/self/status");
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.rfind(prefix, 0) == 0) {
            std::istringstream iss(line.substr(prefix.size()));
            long v = -1;
            iss >> v;
            return v;
        }
    }
    return -1;
}

static double nowMs() {
    return std::chrono::duration<double, std::milli>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
}

static double medianOf(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    if (n == 0) return 0.0;
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

struct ErrStats {
    long double max_c;
    long double rms_c;
    long double max_r;
    long double rms_r;
};

static ErrStats computeError(const std::vector<std::complex<double>>& got,
                             const std::vector<long double>& ref) {
    long double mx_c = 0.0L, ss_c = 0.0L, mx_r = 0.0L, ss_r = 0.0L;
    const size_t n = ref.size();
    for (size_t i = 0; i < n; ++i) {
        long double dr = static_cast<long double>(got[i].real()) - ref[i];
        long double di = static_cast<long double>(got[i].imag());
        long double er = fabsl(dr);
        long double ec = hypotl(dr, di);
        if (er > mx_r) mx_r = er;
        if (ec > mx_c) mx_c = ec;
        ss_r += dr * dr;
        ss_c += dr * dr + di * di;
    }
    return ErrStats{mx_c, sqrtl(ss_c / (long double)n), mx_r, sqrtl(ss_r / (long double)n)};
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

    double tSetup0 = nowMs();
    auto cc = GenCryptoContext(parameters);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);

    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);
    cc->EvalRotateKeyGen(kp.secretKey, {1});
    double tSetup1 = nowMs();

    auto cryptoParams = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const auto& qParams = cryptoParams->GetElementParams()->GetParams();
    const auto& pParams = cryptoParams->GetParamsP()->GetParams();
    size_t sizeQ = qParams.size();
    size_t sizeP = pParams.size();

    std::printf("# openfhe_version=%s omp_threads=%d ringDim=%u slots=%u sizeQ=%zu sizeP=%zu setup_keygen_ms=%.3f\n",
                GetOPENFHEVersion().c_str(), omp_get_max_threads(), cc->GetRingDimension(),
                numSlots, sizeQ, sizeP, tSetup1 - tSetup0);
    std::printf("# moduli_q");
    for (const auto& q : qParams) std::printf(" %llu", (unsigned long long)q->GetModulus().ConvertToInt());
    std::printf("\n# moduli_p");
    for (const auto& p : pParams) std::printf(" %llu", (unsigned long long)p->GetModulus().ConvertToInt());
    std::printf("\n");

    std::vector<double> x1(numSlots), x2(numSlots);
    std::vector<long double> ref_x1(numSlots), ref_x2(numSlots), ref_prod(numSlots), ref_left1(numSlots), ref_right1(numSlots);
    for (size_t i = 0; i < numSlots; ++i) {
        x1[i] = static_cast<double>(i % 10) / 10.0;
        x2[i] = static_cast<double>((i * 7 + 3) % 11) / 10.0 - 0.5;
        ref_x1[i] = static_cast<long double>(x1[i]);
        ref_x2[i] = static_cast<long double>(x2[i]);
        ref_prod[i] = static_cast<long double>(x1[i]) * static_cast<long double>(x2[i]);
    }
    for (size_t i = 0; i < numSlots; ++i) {
        ref_left1[i] = ref_x1[(i + 1) % numSlots];
        ref_right1[i] = ref_x1[(i + numSlots - 1) % numSlots];
    }

    auto pt1 = cc->MakeCKKSPackedPlaintext(x1, 1, inputLevel, nullptr, numSlots);
    auto pt2 = cc->MakeCKKSPackedPlaintext(x2, 1, inputLevel, nullptr, numSlots);
    pt1->SetLength(numSlots);
    pt2->SetLength(numSlots);
    auto ct1 = cc->Encrypt(kp.publicKey, pt1);
    auto ct2 = cc->Encrypt(kp.publicKey, pt2);

    size_t ct1Q = ct1->GetElements()[0].GetNumOfElements();
    size_t ct2Q = ct2->GetElements()[0].GetNumOfElements();
    std::printf("# ct1 remQ=%zu level=%zu deg=%zu log2_scale=%.4f | ct2 remQ=%zu level=%zu deg=%zu log2_scale=%.4f\n",
                ct1Q, ct1->GetLevel(), ct1->GetNoiseScaleDeg(), std::log2(ct1->GetScalingFactor()),
                ct2Q, ct2->GetLevel(), ct2->GetNoiseScaleDeg(), std::log2(ct2->GetScalingFactor()));

    if (sizeQ != 24 || sizeP != 6 || ct1Q != targetRemQ || ct2Q != targetRemQ) {
        std::fprintf(stderr, "[ERROR] Parameter mismatch! Expected 24Q6P and remQ=20.\n");
        return 1;
    }

    auto decryptAndMeasure = [&](ConstCiphertext<DCRTPoly> ct, const std::vector<long double>& ref) -> ErrStats {
        Plaintext ptOut;
        cc->Decrypt(kp.secretKey, ct, &ptOut);
        ptOut->SetLength(numSlots);
        return computeError(ptOut->GetCKKSPackedValue(), ref);
    };

    {
        auto e1 = decryptAndMeasure(ct1, ref_x1);
        auto e2 = decryptAndMeasure(ct2, ref_x2);
        std::printf("# pre_decrypt ct1 max_c=%.6Le rms_c=%.6Le | ct2 max_c=%.6Le rms_c=%.6Le\n",
                    e1.max_c, e1.rms_c, e2.max_c, e2.rms_c);
    }

    // ---- Op 1: Real HMult (two distinct ciphertexts, incl. relin) WITHOUT Rescale (20Q -> 20Q) ----
    std::vector<double> hm_nors_ms;
    for (int run = -1; run < 3; ++run) {
        double t0 = nowMs();
        auto ctProd = cc->EvalMult(ct1, ct2);
        double t1 = nowMs();

        size_t outQ = ctProd->GetElements()[0].GetNumOfElements();
        size_t outPolys = ctProd->GetElements().size();
        size_t outDeg = ctProd->GetNoiseScaleDeg();
        if (outQ != 20 || outPolys != 2 || outDeg != 2) {
            std::fprintf(stderr, "[ERROR] Unexpected HMult no-rescale output: Q=%zu polys=%zu deg=%zu\n",
                         outQ, outPolys, outDeg);
            return 2;
        }
        auto e = decryptAndMeasure(ctProd, ref_prod);
        std::printf("hmult_no_rescale,run=%d,ms=%.3f,remQ=%zu,polys=%zu,deg=%zu,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t1 - t0, outQ, outPolys, outDeg, std::log2(ctProd->GetScalingFactor()),
                    e.max_c, e.rms_c, e.max_r, e.rms_r,
                    readStatusKiB("VmRSS:"), readStatusKiB("VmHWM:"));
        if (run >= 0) hm_nors_ms.push_back(t1 - t0);
    }
    std::printf("# summary hmult_no_rescale median_ms=%.3f\n", medianOf(hm_nors_ms));

    // ---- Op 2: Real HMult (two distinct ciphertexts, incl. relin) WITH 1x Rescale (20Q -> 19Q) ----
    std::vector<double> hm_tot_ms, hm_core_ms, hm_rs_ms;
    for (int run = -1; run < 3; ++run) {
        double t0 = nowMs();
        auto ctProd = cc->EvalMult(ct1, ct2);
        double t1 = nowMs();
        cc->ModReduceInPlace(ctProd);
        double t2 = nowMs();

        size_t outQ = ctProd->GetElements()[0].GetNumOfElements();
        size_t outPolys = ctProd->GetElements().size();
        size_t outDeg = ctProd->GetNoiseScaleDeg();
        if (outQ != 19 || outPolys != 2 || outDeg != 1) {
            std::fprintf(stderr, "[ERROR] Unexpected HMult+Rescale output: Q=%zu polys=%zu deg=%zu\n",
                         outQ, outPolys, outDeg);
            return 3;
        }
        auto e = decryptAndMeasure(ctProd, ref_prod);
        std::printf("hmult_with_rescale,run=%d,total_ms=%.3f,hmult_ms=%.3f,rescale_ms=%.3f,remQ=%zu,polys=%zu,deg=%zu,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t2 - t0, t1 - t0, t2 - t1, outQ, outPolys, outDeg, std::log2(ctProd->GetScalingFactor()),
                    e.max_c, e.rms_c, e.max_r, e.rms_r,
                    readStatusKiB("VmRSS:"), readStatusKiB("VmHWM:"));
        if (run >= 0) {
            hm_tot_ms.push_back(t2 - t0);
            hm_core_ms.push_back(t1 - t0);
            hm_rs_ms.push_back(t2 - t1);
        }
    }
    std::printf("# summary hmult_with_rescale total_median_ms=%.3f hmult_median_ms=%.3f rescale_median_ms=%.3f\n",
                medianOf(hm_tot_ms), medianOf(hm_core_ms), medianOf(hm_rs_ms));

    // ---- Op 3: Regular EvalRotate(ct1, +1) (pre-generated key, 20Q -> 20Q) ----
    std::vector<double> rot_ms;
    for (int run = -1; run < 3; ++run) {
        double t0 = nowMs();
        auto ctRot = cc->EvalRotate(ct1, 1);
        double t1 = nowMs();

        size_t outQ = ctRot->GetElements()[0].GetNumOfElements();
        size_t outPolys = ctRot->GetElements().size();
        size_t outDeg = ctRot->GetNoiseScaleDeg();
        if (outQ != 20 || outPolys != 2 || outDeg != 1) {
            std::fprintf(stderr, "[ERROR] Unexpected HRot1 output: Q=%zu polys=%zu deg=%zu\n",
                         outQ, outPolys, outDeg);
            return 4;
        }
        auto e = decryptAndMeasure(ctRot, ref_left1);
        auto er = decryptAndMeasure(ctRot, ref_right1);
        std::printf("hrot1,run=%d,ms=%.3f,remQ=%zu,polys=%zu,deg=%zu,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,alt_right_max_r=%.6Lg,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t1 - t0, outQ, outPolys, outDeg, std::log2(ctRot->GetScalingFactor()),
                    e.max_c, e.rms_c, e.max_r, e.rms_r, er.max_r,
                    readStatusKiB("VmRSS:"), readStatusKiB("VmHWM:"));
        if (run >= 0) rot_ms.push_back(t1 - t0);
    }
    std::printf("# summary hrot1 median_ms=%.3f\n", medianOf(rot_ms));

    long hwm = readStatusKiB("VmHWM:");
    std::printf("# final_rss_kib=%ld final_hwm_kib=%ld hwm_gib=%.4f\n",
                readStatusKiB("VmRSS:"), hwm, (double)hwm / 1048576.0);
    return 0;
}

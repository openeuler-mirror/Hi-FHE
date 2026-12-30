// N16 20Q Real HMult (two distinct ciphertexts, with & without Rescale) + HRot1 driver for Hi-FHE.
// Config mirrors CKKS/bench/n16/hi/v2_ops.cpp: Context(16,53,24,6,14,6,128,0,64,3.2).
// Ops (all at remQ=20, scale=2^53, 32768 full slots, 1 warmup + 3 timed runs, median reported):
//   1. HMult (two distinct ciphertexts ct1, ct2, incl. relinearization) WITHOUT Rescale (20Q -> 20Q)
//   2. HMult (two distinct ciphertexts ct1, ct2, incl. relinearization) WITH 1x Rescale (20Q -> 19Q)
//   3. Regular LeftRotate(ct1, 1) with pre-generated rotation key (20Q -> 20Q), plus in-place reference
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "examples.h"

static long status_kib(const char *field) {
    std::ifstream f("/proc/self/status");
    std::string line;
    const size_t n = std::strlen(field);
    while (std::getline(f, line)) {
        if (line.compare(0, n, field) == 0) {
            long v = 0;
            for (size_t i = n; i < line.size(); ++i) {
                if (line[i] >= '0' && line[i] <= '9') v = v * 10 + (line[i] - '0');
                else if (v) break;
            }
            return v;
        }
    }
    return -1;
}

static double now_ms() {
    return std::chrono::duration<double, std::milli>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
}

static double median_of(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

struct ErrStats {
    long double max_complex;
    long double rms_complex;
    long double max_real;
    long double rms_real;
};

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    Context ctx(16, 53, 24, 6, 14, 6, 128, 0, 64, 3.2);
    std::printf("# config N=%ld Nh=%ld logN=%ld logp=%ld L=%ld K=%ld T=%ld gamma=%d dNum=%d blockLen=%ld h=%ld sigma=%.6g\n",
                ctx.N, ctx.Nh, ctx.logN, ctx.logp, ctx.L, ctx.K, ctx.T,
                ctx.gamma, ctx.dNum, ctx.blockLen, ctx.h, ctx.sigma);
    bool ok = (ctx.N == 65536 && ctx.Nh == 32768 && ctx.L == 24 && ctx.K == 6 &&
               ctx.T == 14 && ctx.gamma == 6 && ctx.dNum == 4 && ctx.blockLen == 5 &&
               ctx.logp == 53);
    std::printf("# config_check=%s\n", ok ? "OK" : "MISMATCH");
    if (!ok) return 11;

    std::printf("# moduli_q"); for (uint64_t x : ctx.qVec) std::printf(" %llu", (unsigned long long)x); std::printf("\n");
    std::printf("# moduli_p"); for (uint64_t x : ctx.pVec) std::printf(" %llu", (unsigned long long)x); std::printf("\n");
    std::printf("# moduli_t"); for (uint64_t x : ctx.tVec) std::printf(" %llu", (unsigned long long)x); std::printf("\n");
    std::printf("# rss_init_kib=%ld hwm_init_kib=%ld\n", status_kib("VmRSS:"), status_kib("VmHWM:"));

    double a = now_ms();
    SecretKey key(ctx);
    double t_keygen = now_ms() - a;
    a = now_ms();
    Scheme scheme(key, ctx);  // internally AddEncKey + AddMultKey
    double t_scheme = now_ms() - a;
    std::printf("# secretkey_ms=%.3f scheme_ctor_ms=%.3f rss_kib=%ld hwm_kib=%ld\n",
                t_keygen, t_scheme, status_kib("VmRSS:"), status_kib("VmHWM:"));

    const long slots = ctx.Nh;
    std::vector<std::complex<double>> in1(slots), in2(slots);
    std::vector<long double> exp_x1(slots), exp_x2(slots), exp_prod(slots), exp_left1(slots), exp_right1(slots);
    for (long i = 0; i < slots; ++i) {
        double v1 = static_cast<double>(i % 10) / 10.0;
        double v2 = static_cast<double>((i * 7 + 3) % 11) / 10.0 - 0.5;
        in1[(size_t)i] = std::complex<double>(v1, 0.0);
        in2[(size_t)i] = std::complex<double>(v2, 0.0);
        exp_x1[(size_t)i] = static_cast<long double>(v1);
        exp_x2[(size_t)i] = static_cast<long double>(v2);
        exp_prod[(size_t)i] = static_cast<long double>(v1) * static_cast<long double>(v2);
    }
    for (long i = 0; i < slots; ++i) {
        exp_left1[(size_t)i] = exp_x1[(size_t)((i + 1) % slots)];
        exp_right1[(size_t)i] = exp_x1[(size_t)((i - 1 + slots) % slots)];
    }

    a = now_ms();
    Ciphertext ct1 = scheme.Encrypt(in1.data(), slots, 20);
    Ciphertext ct2 = scheme.Encrypt(in2.data(), slots, 20);
    double t_enc = now_ms() - a;
    std::printf("# ct1_l=%ld ct1_scale=%.17g ct2_l=%ld ct2_scale=%.17g encrypt_both_ms=%.3f rss_kib=%ld hwm_kib=%ld\n",
                ct1.l, ct1.scale, ct2.l, ct2.scale, t_enc, status_kib("VmRSS:"), status_kib("VmHWM:"));
    if (ct1.l != 20 || ct2.l != 20) {
        std::printf("# ERROR source level != 20\n");
        return 12;
    }

    auto measure_err = [&](Ciphertext &ct, const std::vector<long double> &expect) -> ErrStats {
        std::complex<double> *dec = scheme.Decrypt(key, ct);
        long double mx_c = 0.0L, ss_c = 0.0L, mx_r = 0.0L, ss_r = 0.0L;
        for (long i = 0; i < slots; ++i) {
            if (!std::isfinite(dec[i].real()) || !std::isfinite(dec[i].imag())) {
                delete[] dec;
                throw std::runtime_error("nonfinite decrypted slot");
            }
            long double dr = static_cast<long double>(dec[i].real()) - expect[(size_t)i];
            long double di = static_cast<long double>(dec[i].imag());
            long double er = fabsl(dr);
            long double ec = hypotl(dr, di);
            if (er > mx_r) mx_r = er;
            if (ec > mx_c) mx_c = ec;
            ss_r += dr * dr;
            ss_c += dr * dr + di * di;
        }
        delete[] dec;
        return ErrStats{mx_c, sqrtl(ss_c / (long double)slots), mx_r, sqrtl(ss_r / (long double)slots)};
    };

    {
        auto e1 = measure_err(ct1, exp_x1);
        auto e2 = measure_err(ct2, exp_x2);
        std::printf("# pre_decrypt ct1 level=%ld max_c=%.6Le rms_c=%.6Le max_r=%.6Le rms_r=%.6Le\n",
                    ct1.l, e1.max_complex, e1.rms_complex, e1.max_real, e1.rms_real);
        std::printf("# pre_decrypt ct2 level=%ld max_c=%.6Le rms_c=%.6Le max_r=%.6Le rms_r=%.6Le\n",
                    ct2.l, e2.max_complex, e2.rms_complex, e2.max_real, e2.rms_real);
    }

    // Pre-generate left-rotation key for rot=1 BEFORE timing.
    a = now_ms();
    scheme.AddLeftRotKey(key, 1);
    double t_rotkey = now_ms() - a;
    std::printf("# leftrot1_keygen_ms=%.3f rss_kib=%ld hwm_kib=%ld\n",
                t_rotkey, status_kib("VmRSS:"), status_kib("VmHWM:"));

    // ---- Op 1: Real HMult (two distinct ciphertexts, incl. relin) WITHOUT Rescale (20Q -> 20Q) ----
    std::vector<double> hm_nors_ms;
    for (int run = -1; run < 3; ++run) {
        uint64_t *ax = new uint64_t[(size_t)ctx.N * 20]();
        uint64_t *bx = new uint64_t[(size_t)ctx.N * 20]();
        Ciphertext prod(ax, bx, ctx.N, slots, 20, 0);

        double t0 = now_ms();
        scheme.Mult(prod, ct1, ct2);
        double t1 = now_ms();

        if (prod.l != 20) return 13;
        auto e = measure_err(prod, exp_prod);
        std::printf("hmult_no_rescale,run=%d,ms=%.3f,level=%ld,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t1 - t0, prod.l, std::log2(prod.scale),
                    e.max_complex, e.rms_complex, e.max_real, e.rms_real,
                    status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) hm_nors_ms.push_back(t1 - t0);
        delete[] prod.ax;
        delete[] prod.bx;
    }
    std::printf("# summary hmult_no_rescale median_ms=%.3f\n", median_of(hm_nors_ms));

    // ---- Op 2: Real HMult (two distinct ciphertexts, incl. relin) WITH 1x Rescale (20Q -> 19Q) ----
    std::vector<double> hm_tot_ms, hm_core_ms, hm_rs_ms;
    for (int run = -1; run < 3; ++run) {
        uint64_t *ax = new uint64_t[(size_t)ctx.N * 20]();
        uint64_t *bx = new uint64_t[(size_t)ctx.N * 20]();
        Ciphertext prod(ax, bx, ctx.N, slots, 20, 0);

        double t0 = now_ms();
        scheme.Mult(prod, ct1, ct2);
        double t1 = now_ms();
        scheme.ReScaleByAndEqual(prod, 1);
        double t2 = now_ms();

        if (prod.l != 19) return 14;
        auto e = measure_err(prod, exp_prod);
        std::printf("hmult_with_rescale,run=%d,total_ms=%.3f,hmult_ms=%.3f,rescale_ms=%.3f,level=%ld,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t2 - t0, t1 - t0, t2 - t1, prod.l, std::log2(prod.scale),
                    e.max_complex, e.rms_complex, e.max_real, e.rms_real,
                    status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) {
            hm_tot_ms.push_back(t2 - t0);
            hm_core_ms.push_back(t1 - t0);
            hm_rs_ms.push_back(t2 - t1);
        }
        delete[] prod.ax;
        delete[] prod.bx;
    }
    std::printf("# summary hmult_with_rescale total_median_ms=%.3f hmult_median_ms=%.3f rescale_median_ms=%.3f\n",
                median_of(hm_tot_ms), median_of(hm_core_ms), median_of(hm_rs_ms));

    // ---- Op 3: Regular LeftRotate(ct1, 1) (pre-generated key, 20Q -> 20Q) ----
    std::vector<double> rot_ms;
    for (int run = -1; run < 3; ++run) {
        Ciphertext ct = ct1;  // fresh input copy outside timing
        double t0 = now_ms();
        Ciphertext rt = scheme.LeftRotate(ct, 1);
        double t1 = now_ms();

        if (rt.l != 20) return 15;
        auto e = measure_err(rt, exp_left1);
        auto er = measure_err(rt, exp_right1);
        std::printf("hrot1,run=%d,ms=%.3f,level=%ld,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,alt_right_max_r=%.6Lg,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t1 - t0, rt.l, std::log2(rt.scale),
                    e.max_complex, e.rms_complex, e.max_real, e.rms_real, er.max_real,
                    status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) rot_ms.push_back(t1 - t0);
        delete[] ct.ax; delete[] ct.bx;
        delete[] rt.ax; delete[] rt.bx;
    }
    std::printf("# summary hrot1 median_ms=%.3f\n", median_of(rot_ms));

    // ---- Supplementary: LeftRotateAndEqual(ct1, 1) (in-place kernel, excludes return copy) ----
    std::vector<double> rot_in_ms;
    for (int run = -1; run < 3; ++run) {
        Ciphertext ct = ct1;
        double t0 = now_ms();
        scheme.LeftRotateAndEqual(ct, 1);
        double t1 = now_ms();

        if (ct.l != 20) return 16;
        auto e = measure_err(ct, exp_left1);
        std::printf("hrot1_inplace,run=%d,ms=%.3f,level=%ld,log2_scale=%.4f,max_c=%.6Le,rms_c=%.6Le,max_r=%.6Le,rms_r=%.6Le,rss_kib=%ld,hwm_kib=%ld\n",
                    run, t1 - t0, ct.l, std::log2(ct.scale),
                    e.max_complex, e.rms_complex, e.max_real, e.rms_real,
                    status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) rot_in_ms.push_back(t1 - t0);
        delete[] ct.ax; delete[] ct.bx;
    }
    std::printf("# summary hrot1_inplace median_ms=%.3f\n", median_of(rot_in_ms));

    long hwm = status_kib("VmHWM:");
    std::printf("# final_rss_kib=%ld final_hwm_kib=%ld hwm_gib=%.4f\n",
                status_kib("VmRSS:"), hwm, (double)hwm / 1048576.0);
    delete[] ct1.ax; delete[] ct1.bx;
    delete[] ct2.ax; delete[] ct2.bx;
    return 0;
}

// N16 20Q basic-operation acceptance driver.
// Config mirrors CKKS/bench/n16/hi/ext_main.cpp: Context(16,53,24,6,14,6,128,0,64,3.2).
// Ops: encrypt directly to remaining 20Q; square (with relinearization) + one rescale;
//      left rotate by 1 (regular path, rotation key pre-generated before timing).
// Each op: 1 warmup + 3 timed runs (median reported). Report real-part errors over all slots and verify output levels.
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
#include <utility>
#include <vector>
#include "examples.h"

static long status_kib(const char *field) {
    std::ifstream f("/proc/self/status");
    std::string line;
    const size_t n = strlen(field);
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

static double now_sec() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static double median3(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

int main() {
    setvbuf(stdout, nullptr, _IONBF, 0);
    Context ctx(16, 53, 24, 6, 14, 6, 128, 0, 64, 3.2);
    printf("# config N=%ld Nh=%ld logN=%ld logp=%ld L=%ld K=%ld T=%ld gamma=%d dNum=%d blockLen=%ld h=%ld sigma=%.6g\n",
           ctx.N, ctx.Nh, ctx.logN, ctx.logp, ctx.L, ctx.K, ctx.T,
           ctx.gamma, ctx.dNum, ctx.blockLen, ctx.h, ctx.sigma);
    bool ok = (ctx.N == 65536 && ctx.Nh == 32768 && ctx.L == 24 && ctx.K == 6 &&
               ctx.T == 14 && ctx.gamma == 6 && ctx.dNum == 4 && ctx.blockLen == 5 &&
               ctx.logp == 53);
    printf("# config_check=%s\n", ok ? "OK" : "MISMATCH");
    if (!ok) return 11;

    printf("# moduli_q"); for (uint64_t x : ctx.qVec) printf(" %llu", (unsigned long long)x); printf("\n");
    printf("# moduli_p"); for (uint64_t x : ctx.pVec) printf(" %llu", (unsigned long long)x); printf("\n");
    printf("# moduli_t"); for (uint64_t x : ctx.tVec) printf(" %llu", (unsigned long long)x); printf("\n");
    printf("# rss_init_kib=%ld hwm_init_kib=%ld\n", status_kib("VmRSS:"), status_kib("VmHWM:"));

    double a = now_sec();
    SecretKey key(ctx);
    double t_keygen = now_sec() - a;
    a = now_sec();
    Scheme scheme(key, ctx);              // internally AddEncKey + AddMultKey
    double t_scheme = now_sec() - a;
    printf("# secretkey_sec=%.6f scheme_ctor_sec=%.6f rss_kib=%ld hwm_kib=%ld\n",
           t_keygen, t_scheme, status_kib("VmRSS:"), status_kib("VmHWM:"));

    const long slots = ctx.Nh;
    std::vector<std::complex<double>> input(slots);
    for (long i = 0; i < slots; ++i)
        input[i] = std::complex<double>((double)(i % 10) / 10.0, 0.0);

    a = now_sec();
    Ciphertext source = scheme.Encrypt(input.data(), slots, 20);   // directly to remaining 20Q
    double t_enc = now_sec() - a;
    printf("# source_l=%ld source_scale=%.17g encrypt_sec=%.6f rss_kib=%ld hwm_kib=%ld\n",
           source.l, source.scale, t_enc, status_kib("VmRSS:"), status_kib("VmHWM:"));
    if (source.l != 20) { printf("# ERROR source level != 20\n"); return 12; }

    auto measure_one = [&](Ciphertext &ct, const std::vector<long double> &expect) {
        std::complex<double> *dec = scheme.Decrypt(key, ct);
        long double mx = 0.0L, ss = 0.0L;
        for (long i = 0; i < slots; ++i) {
            if (!std::isfinite(dec[i].real()) || !std::isfinite(dec[i].imag()))
                throw std::runtime_error("nonfinite decrypted slot");
            long double v = dec[i].real();
            long double e = fabsl(v - expect[(size_t)i]);
            if (e > mx) mx = e;
            ss += e * e;
        }
        delete[] dec;
        return std::pair<long double, long double>(mx, sqrtl(ss / (long double)slots));
    };
    auto measure_left_right = [&](Ciphertext &ct, const std::vector<long double> &e1,
                                  const std::vector<long double> &e2) {
        std::complex<double> *dec = scheme.Decrypt(key, ct);
        long double mx1 = 0.0L, ss1 = 0.0L, mx2 = 0.0L, ss2 = 0.0L;
        for (long i = 0; i < slots; ++i) {
            if (!std::isfinite(dec[i].real()) || !std::isfinite(dec[i].imag()))
                throw std::runtime_error("nonfinite decrypted slot");
            long double v = dec[i].real();
            long double d1 = fabsl(v - e1[(size_t)i]);
            long double d2 = fabsl(v - e2[(size_t)i]);
            if (d1 > mx1) mx1 = d1;
            ss1 += d1 * d1;
            if (d2 > mx2) mx2 = d2;
            ss2 += d2 * d2;
        }
        delete[] dec;
        long double r1 = sqrtl(ss1 / (long double)slots);
        long double r2 = sqrtl(ss2 / (long double)slots);
        return std::array<long double, 4>{mx1, r1, mx2, r2};
    };

    std::vector<long double> exp_id(slots), exp_sq(slots), exp_left(slots), exp_right(slots);
    for (long i = 0; i < slots; ++i) {
        long double x = (long double)input[i].real();
        exp_id[(size_t)i] = x;
        exp_sq[(size_t)i] = x * x;
        exp_left[(size_t)i] = (long double)input[(size_t)((i + 1) % slots)].real();
        exp_right[(size_t)i] = (long double)input[(size_t)((i - 1 + slots) % slots)].real();
    }
    {
        auto m = measure_one(source, exp_id);
        printf("# pre_decrypt level=%ld scale=%.17g max_err=%.9Lg rms_err=%.9Lg\n",
               source.l, source.scale, m.first, m.second);
    }

    // Pre-generate left-rotation key for rot=1 BEFORE timing.
    a = now_sec();
    scheme.AddLeftRotKey(key, 1);
    double t_rotkey = now_sec() - a;
    printf("# leftrot1_keygen_sec=%.6f rss_kib=%ld hwm_kib=%ld\n",
           t_rotkey, status_kib("VmRSS:"), status_kib("VmHWM:"));

    // ---- square (with relinearization) + one rescale ----
    std::vector<double> sq_tot, sq_sq, sq_rs;
    for (int run = -1; run < 3; ++run) {
        Ciphertext ct = source;                         // fresh copy each run (copy not timed)
        double t0 = now_sec();
        Ciphertext sq = scheme.Square(ct);              // includes relinearization (multKey)
        double t1 = now_sec();
        scheme.ReScaleByAndEqual(sq, 1);                // exactly one rescale
        double t2 = now_sec();
        if (sq.l != 19) return 13;
        auto m = measure_one(sq, exp_sq);
        printf("square,run=%d,total_sec=%.6f,square_sec=%.6f,rescale_sec=%.6f,level=%ld,scale=%.17g,max_err=%.9Lg,rms_err=%.9Lg,rss_kib=%ld,hwm_kib=%ld\n",
               run, t2 - t0, t1 - t0, t2 - t1, sq.l, sq.scale, m.first, m.second,
               status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) { sq_tot.push_back(t2 - t0); sq_sq.push_back(t1 - t0); sq_rs.push_back(t2 - t1); }
        delete[] ct.ax; delete[] ct.bx;
        delete[] sq.ax; delete[] sq.bx;
    }
    printf("# summary square total_median_sec=%.6f square_median_sec=%.6f rescale_median_sec=%.6f\n",
           median3(sq_tot), median3(sq_sq), median3(sq_rs));

    // ---- left rotate by 1, regular path (LeftRotate API; key pre-generated) ----
    std::vector<double> rot_tot;
    for (int run = -1; run < 3; ++run) {
        Ciphertext ct = source;
        double t0 = now_sec();
        Ciphertext rt = scheme.LeftRotate(ct, 1);       // regular path
        double t1 = now_sec();
        if (rt.l != 20) return 13;
        auto m = measure_left_right(rt, exp_left, exp_right);
        printf("leftrot1,run=%d,sec=%.6f,level=%ld,scale=%.17g,max_err=%.9Lg,rms_err=%.9Lg,alt_right_max_err=%.9Lg,alt_right_rms_err=%.9Lg,rss_kib=%ld,hwm_kib=%ld\n",
               run, t1 - t0, rt.l, rt.scale, m[0], m[1], m[2], m[3],
               status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) rot_tot.push_back(t1 - t0);
        delete[] ct.ax; delete[] ct.bx;
        delete[] rt.ax; delete[] rt.bx;
    }
    printf("# summary leftrot1_call total_median_sec=%.6f\n", median3(rot_tot));

    // ---- left rotate by 1, in-place kernel only (excludes the internal input copy) ----
    std::vector<double> rot_in;
    for (int run = -1; run < 3; ++run) {
        Ciphertext ct = source;
        double t0 = now_sec();
        scheme.LeftRotateAndEqual(ct, 1);
        double t1 = now_sec();
        if (ct.l != 20) return 13;
        auto m = measure_left_right(ct, exp_left, exp_right);
        printf("leftrot1_inplace,run=%d,sec=%.6f,level=%ld,scale=%.17g,max_err=%.9Lg,rms_err=%.9Lg,rss_kib=%ld,hwm_kib=%ld\n",
               run, t1 - t0, ct.l, ct.scale, m[0], m[1],
               status_kib("VmRSS:"), status_kib("VmHWM:"));
        if (run >= 0) rot_in.push_back(t1 - t0);
        delete[] ct.ax; delete[] ct.bx;
    }
    printf("# summary leftrot1_inplace total_median_sec=%.6f\n", median3(rot_in));

    long hwm = status_kib("VmHWM:");
    printf("# final_rss_kib=%ld final_hwm_kib=%ld hwm_mib=%.2f mem_limit_3gib=%s\n",
           status_kib("VmRSS:"), hwm, (double)hwm / 1024.0,
           hwm < 0 ? "UNKNOWN" : (hwm <= 3L * 1024L * 1024L) ? "OK" : "EXCEEDED");
    delete[] source.ax; delete[] source.bx;
    return 0;
}

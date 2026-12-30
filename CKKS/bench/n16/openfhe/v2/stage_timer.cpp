#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include <dlfcn.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "openfhe.h"

namespace {

struct Stat {
    long long calls = 0;
    double total_ms = 0.0;
    std::vector<double> each_ms;
};

bool g_enabled = false;
std::map<std::string, Stat> g_stats;

template <typename Fn>
Fn resolveNext(const char* mangledName) {
    void* ptr = dlsym(RTLD_NEXT, mangledName);
    if (!ptr) {
        std::fprintf(stderr, "[stage_timer] FATAL: dlsym(RTLD_NEXT) failed for %s: %s\n",
                     mangledName, dlerror());
        std::abort();
    }
    return reinterpret_cast<Fn>(ptr);
}

struct ScopedTimer {
    const char* name;
    bool active;
    std::chrono::steady_clock::time_point t0;

    explicit ScopedTimer(const char* n) : name(n), active(g_enabled) {
        if (active) {
            t0 = std::chrono::steady_clock::now();
        }
    }

    ~ScopedTimer() {
        if (active) {
            auto t1 = std::chrono::steady_clock::now();
            double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
            auto& s = g_stats[name];
            s.calls++;
            s.total_ms += ms;
            if (s.each_ms.size() < 16) {
                s.each_ms.push_back(ms);
            }
        }
    }
};

}  // namespace

extern "C" void stage_timer_set_enabled(int on) {
    g_enabled = (on != 0);
}

extern "C" void stage_timer_reset() {
    g_stats.clear();
}

extern "C" void stage_timer_print(double total_boot_ms) {
    std::cout << "================ OPENFHE 1.0.4 STAGE TIMING (LD_PRELOAD) ================\n";
    std::cout << std::left << std::setw(32) << "Stage"
              << std::right << std::setw(8) << "Calls"
              << std::setw(14) << "Total(ms)"
              << std::setw(10) << "Pct(%)"
              << "  Each(ms)\n";
    for (const auto& kv : g_stats) {
        double pct = (total_boot_ms > 0.0) ? (100.0 * kv.second.total_ms / total_boot_ms) : 0.0;
        std::cout << std::left << std::setw(32) << kv.first
                  << std::right << std::setw(8) << kv.second.calls
                  << std::fixed << std::setprecision(3) << std::setw(14) << kv.second.total_ms
                  << std::setprecision(2) << std::setw(9) << pct << "%  ";
        for (size_t i = 0; i < kv.second.each_ms.size(); ++i) {
            if (i) std::cout << ", ";
            std::cout << std::setprecision(2) << kv.second.each_ms[i];
        }
        if (kv.second.calls > static_cast<long long>(kv.second.each_ms.size())) {
            std::cout << ", ...";
        }
        std::cout << "\n";
    }
    std::cout << "=========================================================================" << std::endl;
}

namespace lbcrypto {

void FHECKKSRNS::AdjustCiphertext(Ciphertext<DCRTPoly>& ciphertext, double correction) const {
    using Fn = void (*)(const FHECKKSRNS*, Ciphertext<DCRTPoly>&, double);
    static Fn real_fn = resolveNext<Fn>(
        "_ZNK8lbcrypto10FHECKKSRNS16AdjustCiphertextERSt10shared_ptrINS_14CiphertextImplINS_12DCRTPolyImplIN9bigintdyn9mubintvecINS4_5ubintIjEEEEEEEEEd");
    ScopedTimer st("AdjustCiphertext");
    real_fn(this, ciphertext, correction);
}

Ciphertext<DCRTPoly> FHECKKSRNS::EvalCoeffsToSlots(
    const std::vector<std::vector<ConstPlaintext>>& A, ConstCiphertext<DCRTPoly> ctxt) const {
    using Fn = Ciphertext<DCRTPoly> (*)(const FHECKKSRNS*, const std::vector<std::vector<ConstPlaintext>>&, ConstCiphertext<DCRTPoly>);
    static Fn real_fn = resolveNext<Fn>(
        "_ZNK8lbcrypto10FHECKKSRNS17EvalCoeffsToSlotsERKSt6vectorIS1_ISt10shared_ptrINS_13PlaintextImplEESaIS4_EESaIS6_EES2_IKNS_14CiphertextImplINS_12DCRTPolyImplIN9bigintdyn9mubintvecINSD_5ubintIjEEEEEEEEE");
    ScopedTimer st("EvalCoeffsToSlots");
    return real_fn(this, A, ctxt);
}

Ciphertext<DCRTPoly> FHECKKSRNS::EvalSlotsToCoeffs(
    const std::vector<std::vector<ConstPlaintext>>& A, ConstCiphertext<DCRTPoly> ctxt) const {
    using Fn = Ciphertext<DCRTPoly> (*)(const FHECKKSRNS*, const std::vector<std::vector<ConstPlaintext>>&, ConstCiphertext<DCRTPoly>);
    static Fn real_fn = resolveNext<Fn>(
        "_ZNK8lbcrypto10FHECKKSRNS17EvalSlotsToCoeffsERKSt6vectorIS1_ISt10shared_ptrINS_13PlaintextImplEESaIS4_EESaIS6_EES2_IKNS_14CiphertextImplINS_12DCRTPolyImplIN9bigintdyn9mubintvecINSD_5ubintIjEEEEEEEEE");
    ScopedTimer st("EvalSlotsToCoeffs");
    return real_fn(this, A, ctxt);
}

Ciphertext<DCRTPoly> FHECKKSRNS::Conjugate(
    ConstCiphertext<DCRTPoly> ciphertext, const std::map<usint, EvalKey<DCRTPoly>>& evalKeys) const {
    using Fn = Ciphertext<DCRTPoly> (*)(const FHECKKSRNS*, ConstCiphertext<DCRTPoly>, const std::map<usint, EvalKey<DCRTPoly>>&);
    static Fn real_fn = resolveNext<Fn>(
        "_ZNK8lbcrypto10FHECKKSRNS9ConjugateESt10shared_ptrIKNS_14CiphertextImplINS_12DCRTPolyImplIN9bigintdyn9mubintvecINS4_5ubintIjEEEEEEEEERKSt3mapIjS1_INS_11EvalKeyImplIS9_EEESt4lessIjESaISt4pairIKjSG_EEE");
    ScopedTimer st("Conjugate");
    return real_fn(this, ciphertext, evalKeys);
}

void FHECKKSRNS::ApplyDoubleAngleIterations(Ciphertext<DCRTPoly>& ciphertext) const {
    using Fn = void (*)(const FHECKKSRNS*, Ciphertext<DCRTPoly>&);
    static Fn real_fn = resolveNext<Fn>(
        "_ZNK8lbcrypto10FHECKKSRNS26ApplyDoubleAngleIterationsERSt10shared_ptrINS_14CiphertextImplINS_12DCRTPolyImplIN9bigintdyn9mubintvecINS4_5ubintIjEEEEEEEEE");
    ScopedTimer st("ApplyDoubleAngleIterations");
    real_fn(this, ciphertext);
}

Ciphertext<DCRTPoly> FHECKKSRNS::EvalMultExt(
    ConstCiphertext<DCRTPoly> ciphertext, ConstPlaintext plaintext) const {
    using Fn = Ciphertext<DCRTPoly> (*)(const FHECKKSRNS*, ConstCiphertext<DCRTPoly>, ConstPlaintext);
    static Fn real_fn = resolveNext<Fn>(
        "_ZNK8lbcrypto10FHECKKSRNS11EvalMultExtESt10shared_ptrIKNS_14CiphertextImplINS_12DCRTPolyImplIN9bigintdyn9mubintvecINS4_5ubintIjEEEEEEEEES1_INS_13PlaintextImplEE");
    ScopedTimer st("FHE::EvalMultExt");
    return real_fn(this, ciphertext, plaintext);
}

template <>
Ciphertext<DCRTPoly> CryptoContextImpl<DCRTPoly>::EvalChebyshevSeries(
    ConstCiphertext<DCRTPoly> ciphertext, const std::vector<double>& coefficients, double a, double b) const {
    ScopedTimer st("EvalChebyshevSeries");
    CheckCiphertext(ciphertext);
    return GetScheme()->EvalChebyshevSeries(ciphertext, coefficients, a, b);
}

template <>
std::shared_ptr<std::vector<DCRTPoly>> CryptoContextImpl<DCRTPoly>::EvalFastRotationPrecompute(
    ConstCiphertext<DCRTPoly> ciphertext) const {
    ScopedTimer st("CC::EvalFastRotationPrecompute");
    CheckCiphertext(ciphertext);
    return GetScheme()->EvalFastRotationPrecompute(ciphertext);
}

template <>
Ciphertext<DCRTPoly> CryptoContextImpl<DCRTPoly>::EvalFastRotationExt(
    ConstCiphertext<DCRTPoly> ciphertext, const usint index,
    const std::shared_ptr<std::vector<DCRTPoly>> digits, bool addFirst) const {
    ScopedTimer st("CC::EvalFastRotationExt");
    CheckCiphertext(ciphertext);
    const auto evalKeyMap = GetEvalAutomorphismKeyMap(ciphertext->GetKeyTag());
    return GetScheme()->EvalFastRotationExt(ciphertext, index, digits, addFirst, evalKeyMap);
}

template <>
Ciphertext<DCRTPoly> CryptoContextImpl<DCRTPoly>::KeySwitchDown(ConstCiphertext<DCRTPoly> ciphertext) const {
    ScopedTimer st("CC::KeySwitchDown");
    CheckCiphertext(ciphertext);
    return GetScheme()->KeySwitchDown(ciphertext);
}

template <>
DCRTPoly CryptoContextImpl<DCRTPoly>::KeySwitchDownFirstElement(ConstCiphertext<DCRTPoly> ciphertext) const {
    ScopedTimer st("CC::KeySwitchDownFirstElement");
    CheckCiphertext(ciphertext);
    return GetScheme()->KeySwitchDownFirstElement(ciphertext);
}

template <>
Ciphertext<DCRTPoly> CryptoContextImpl<DCRTPoly>::EvalLinearWSumMutable(
    std::vector<Ciphertext<DCRTPoly>>& ciphertextVec, const std::vector<double>& constantVec) const {
    ScopedTimer st("CC::EvalLinearWSumMutable");
    return GetScheme()->EvalLinearWSumMutable(ciphertextVec, constantVec);
}

template <>
void CryptoContextImpl<DCRTPoly>::ModReduceInPlace(Ciphertext<DCRTPoly>& ciphertext) const {
    ScopedTimer st("CC::ModReduceInPlace");
    CheckCiphertext(ciphertext);
    GetScheme()->ModReduceInPlace(ciphertext, BASE_NUM_LEVELS_TO_DROP);
}

}  // namespace lbcrypto

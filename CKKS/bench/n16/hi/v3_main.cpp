#include <chrono>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sys/resource.h>
#include <unistd.h>
#include "examples.h"
#include "v3_ownership.h"

static long rssKiB() {
    std::ifstream stat("/proc/self/statm");
    long pages, resident;
    if (!(stat >> pages >> resident)) throw std::runtime_error("cannot read statm");
    return resident * (sysconf(_SC_PAGESIZE) / 1024);
}

// Decrypt() leaves its intermediate Plaintext without an owning destructor.
static std::unique_ptr<std::complex<double>[]> decode(Scheme &scheme, SecretKey &key,
                                                       Ciphertext &ct) {
    Plaintext pt = scheme.DecryptMsg(key, ct);
    std::unique_ptr<uint64_t[]> owner(pt.mx);
    return std::unique_ptr<std::complex<double>[]>(scheme.Decode(pt, ct.scale));
}

int main() {
    Context ctx(16, 53, 24, 6, 14, 6, 128, 0, 64, 3.2);
    if (ctx.N != 65536 || ctx.Nh != 32768 || ctx.L != 24 || ctx.K != 6 ||
        ctx.T != 14 || ctx.gamma != 6 || ctx.dNum != 4 || ctx.blockLen != 5 ||
        ctx.logp != 53 || ctx.h != 64) return 11;
    cout << setprecision(15) << "pid=" << getpid() << " N=" << ctx.N << " slots=" << ctx.Nh
         << " L=" << ctx.L << " K=" << ctx.K << " T=" << ctx.T << " gamma=" << ctx.gamma
         << " logp=" << ctx.logp << " h=" << ctx.h << " sigma=" << ctx.sigma << endl;
    for (const auto &chain : {ctx.qVec, ctx.pVec, ctx.tVec}) {
        for (auto p : chain) cout << p << ' ';
        cout << endl;
    }

    SecretKey key(ctx);
    Scheme scheme(key, ctx);
    scheme.AddConjKey(key);
    EvalModPoly poly;
    EncodingMatrix matrix(key, scheme);
    Bootstrapper boot(ctx, scheme, key, poly, matrix);
    vector<complex<double>> input(ctx.Nh);
    for (long i = 0; i < ctx.Nh; ++i) input[i] = (i % 10) / 10.0;
    Ciphertext source = scheme.Encrypt(input.data(), ctx.Nh, 2);
    v3::Owner sourceOwner(source);
    if (source.l != 2) return 12;
    auto initial = decode(scheme, key, source);
    long double preMax = 0, preSum = 0;
    for (long i = 0; i < ctx.Nh; ++i) {
        const long double e = abs(initial[i] - input[i]);
        if (!std::isfinite(e)) return 6;
        preMax = max(preMax, e);
        preSum += e * e;
    }
    cout << "pre max=" << preMax << " rms=" << sqrt(preSum / ctx.Nh)
         << " levels=" << source.l << " scale=" << source.scale << endl;
    vector<uint64_t> expectedA, expectedB;
    double expectedScale = 0;
    long warmRSS = 0;
    using Clock = std::chrono::steady_clock;
    // V2 runs last so its unreleased temporaries cannot bias the V3 RSS trace.
    for (int round = 0; round <= 4; ++round) {
        const bool reference = round == 4;
        const long before = rssKiB();
        cout << "starting round=" << round << " reference_v2=" << reference << endl;
        {
            Ciphertext ct(source);
            v3::Owner outputOwner(ct);
            struct rusage startUsage{}, endUsage{};
            getrusage(RUSAGE_SELF, &startUsage);
            const auto start = Clock::now();
            if (reference) boot.BootStrapping(ct);
            else boot.V3BootStrapping(ct);
            const auto elapsed = std::chrono::duration<double>(Clock::now() - start).count();
            getrusage(RUSAGE_SELF, &endUsage);
            cout << "major_faults=" << endUsage.ru_majflt - startUsage.ru_majflt
                 << " rotation_keys=" << scheme.leftRotKeyMap.size() << endl;
            if (scheme.leftRotKeyMap.size() != 53 || ct.l != 8 || ct.N != ctx.N ||
                ct.slots != ctx.Nh || !std::isfinite(ct.scale) || ct.scale <= 0) return 5;
            if (!round) {
                expectedA.assign(ct.ax, ct.ax + ct.N * ct.l);
                expectedB.assign(ct.bx, ct.bx + ct.N * ct.l);
                expectedScale = ct.scale;
            } else {
                const bool same = ct.scale == expectedScale &&
                    std::equal(expectedA.begin(), expectedA.end(), ct.ax) &&
                    std::equal(expectedB.begin(), expectedB.end(), ct.bx);
                cout << "ciphertext_equal=" << same << " reference_v2=" << reference << endl;
                if (!same) return 13;
            }
            auto decoded = decode(scheme, key, ct);
            long double worst = 0, sum = 0, changeMax = 0, changeSum = 0;
            for (long i = 0; i < ctx.Nh; ++i) {
                const long double err = abs(decoded[i] - input[i]);
                const long double change = abs(decoded[i] - initial[i]);
                if (!std::isfinite(err) || !std::isfinite(change)) return 4;
                worst = max(worst, err);
                sum += err * err;
                changeMax = max(changeMax, change);
                changeSum += change * change;
            }
            cout << "post-pre max=" << changeMax << " rms=" << sqrt(changeSum / ctx.Nh)
                 << " output scale=" << ct.scale << endl;
            cout << (reference ? "reference," : "online,") << round << ',' << elapsed
                 << ',' << worst << ',' << sqrt(sum / ctx.Nh) << ',' << ct.l << endl;
        }
        const long after = rssKiB();
        if (!round) warmRSS = after;
        struct rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
        cout << "memory round=" << round << " rss_before_kib=" << before
             << " rss_after_kib=" << after << " delta_from_warm_kib=" << after - warmRSS
             << " process_peak_kib=" << usage.ru_maxrss << endl;
    }
}

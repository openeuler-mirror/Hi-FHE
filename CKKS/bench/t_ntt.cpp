#include "context.h"
#include <iostream>

namespace {
void reference(Context &ctx, vector<uint64_t> &a, int k)
{
    const auto q = ctx.tVec[k];
    for (long m = 1; m < ctx.N; m *= 2) {
        const long stride = ctx.N / (2 * m);
        for (long i = 0; i < m; ++i) {
            const auto w = ctx.tRootPows[k][m + i];
            for (long j = 2 * i * stride; j < (2 * i + 1) * stride; ++j) {
                const auto x = a[j];
                const uint64_t y = static_cast<uint128_t>(a[j + stride]) * w % q;
                a[j] = (x + y) % q;
                a[j + stride] = (x + q - y) % q;
            }
        }
    }
}

void check(Context &ctx)
{
    mt19937_64 rng(881);
    vector<uint64_t> input(ctx.N);
    for (int k = 0; k < ctx.T; ++k) {
        const auto q = ctx.tVec[k];
        for (int test = 0; test < 6; ++test) {
            for (long i = 0; i < ctx.N; ++i) {
                const uint64_t edge[] = {0, 1, q - 1, q / 2};
                input[i] = test < 3 ? edge[test] : test == 3 ? edge[i % 4] : rng() % q;
            }
            auto expected = input;
            reference(ctx, expected, k);
            auto actual = input;
            ctx.TiNTTAndEqual(actual.data(), k);
            if (expected != actual) throw runtime_error("forward NTT mismatch");
            ctx.TiINTTAndEqual(actual.data(), k);
            if (input != actual) throw runtime_error("inverse NTT mismatch");
        }
    }
    cout << "PASS logN=" << ctx.logN << " L=" << ctx.L << " T=" << ctx.T << endl;
}
}

int main(int argc, char **argv)
{
    Context ctx(15, 55, 15, 1, 5, 4);
    if (argc == 1) {
        check(ctx);
        Context small(12, 53, 28, 4, 8, 4);
        check(small);
        Context large(15, 53, 28, 4, 8, 4);
        check(large);
        Context medium(15, 36, 18, 6, 8, 6);
        check(medium);
        return 0;
    }

    mt19937_64 rng(881);
    vector<uint64_t> a(ctx.N * ctx.T);
    for (long i = 0; i < ctx.N * ctx.T; ++i) a[i] = rng() % ctx.tVec[i / ctx.N];
    for (int round = 0; round <= 9; ++round) {
        const auto start = chrono::steady_clock::now();
        for (int i = 0; i < 40; ++i) ctx.TNTTAndEqual(a.data(), ctx.T);
        const auto elapsed = chrono::steady_clock::now() - start;
        uint64_t hash = 0;
        for (auto x : a) hash = hash * 131 + x;
        if (round) cout << round << ',' << chrono::duration<double, micro>(elapsed).count() /
            (40 * ctx.T) << ',' << hash << endl;
    }
}

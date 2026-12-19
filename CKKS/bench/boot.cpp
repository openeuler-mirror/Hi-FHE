#include "examples.h"
#include <fstream>
#include <iomanip>

#ifdef WARM_KEYS
// Benchmark-only GNU ld wrapper. Only calls from other translation units are wrapped.
static int misses = 0;
extern "C" void __real__ZN6Scheme13AddLeftRotKeyER9SecretKeyl(Scheme *, SecretKey &, long);
extern "C" void __wrap__ZN6Scheme13AddLeftRotKeyER9SecretKeyl(Scheme *scheme, SecretKey &key, long rot)
{
    if (!scheme->leftRotKeyMap.count(rot)) {
        ++misses;
        __real__ZN6Scheme13AddLeftRotKeyER9SecretKeyl(scheme, key, rot);
    }
}
#endif

int main(int argc, char **argv)
{
    if (argc < 2) return 1;
    ofstream control;
    ifstream ack;
    if (argc == 4) {
        control.open(argv[2]);
        ack.open(argv[3]);
    }
    auto signalPerf = [&](const char *command) {
        if (argc != 4) return;
        control << command << endl;
        string reply;
        if (!getline(ack, reply) || reply.find("ack") == string::npos) throw runtime_error("perf control failed");
    };
    Context ctx = Context::InitContextBootStrapping(12);
    SecretKey key(ctx);
    Scheme scheme(key, ctx);
    scheme.AddConjKey(key);
    EvalModPoly poly;
    EncodingMatrix matrix(key, scheme);
    Bootstrapper boot(ctx, scheme, key, poly, matrix);
    vector<complex<double>> input(ctx.Nh);
    for (long i = 0; i < ctx.Nh; ++i) input[i] = (i % 10) / 10.0;
    Ciphertext source = scheme.Encrypt(input.data(), ctx.Nh, ctx.L);
    while (source.l > 2) {
        scheme.MultByConstAndEqual(source, 1);
        scheme.ReScaleByAndEqual(source, 1);
    }
    cout << "N=" << ctx.N << " slots=" << ctx.Nh << " levels=" << source.l << endl;
#ifdef WARM_KEYS
    {
        Ciphertext warm(source);
        boot.BootStrapping(warm);
        cout << "warm keys=" << misses << endl;
        misses = 0;
    }
#endif
    for (int round = 0; round < stoi(argv[1]); ++round) {
        Ciphertext ct(source);
        const auto keys = scheme.leftRotKeyMap.size();
        if (round > 0 || argc != 4 || stoi(argv[1]) == 1) signalPerf("enable");
        const auto start = chrono::steady_clock::now();
        boot.BootStrapping(ct);
        const auto elapsed = chrono::steady_clock::now() - start;
        if (round > 0 || argc != 4 || stoi(argv[1]) == 1) signalPerf("disable");
        if (round && keys != scheme.leftRotKeyMap.size()) return 5;
        cout << "rotation keys=" << scheme.leftRotKeyMap.size() << endl;
#ifdef WARM_KEYS
        if (misses) throw runtime_error("unexpected key generation");
#endif
        auto decoded = scheme.Decrypt(key, ct);
        double worst = 0, sum = 0;
        for (long i = 0; i < ctx.Nh; ++i) {
            const double err = abs(decoded[i] - input[i]);
            if (!isfinite(err)) return 4;
            worst = max(worst, err);
            sum += err * err;
        }
        delete[] decoded;
        cout << setprecision(12) << "online," << round << ','
             << chrono::duration<double>(elapsed).count() << ',' << worst << ','
             << sqrt(sum / ctx.Nh) << ',' << ct.l << endl;
    }
}

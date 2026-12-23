#include "examples.h"
#include <thread>

int main()
{
    Context ctx = Context::InitContextBootStrapping(12);
    SecretKey key(ctx), other(ctx);
    Scheme scheme(key, ctx);
    const SwitchKey *keys[4] = {};
    thread workers[4];
    for (int i = 0; i < 4; ++i) {
        workers[i] = thread([&, i] { keys[i] = &scheme.GetOrCreateLeftRotKey(key, 1); });
    }
    for (auto &worker : workers) worker.join();
    for (auto *ptr : keys) if (!ptr || ptr != keys[0]) return 1;
    if (scheme.leftRotKeyMap.size() != 1) return 2;
    try {
        scheme.GetOrCreateLeftRotKey(other, 1);
        return 3;
    } catch (const invalid_argument &) {}
    scheme.GetOrCreateLeftRotKey(key, 2);
    if (&scheme.GetOrCreateLeftRotKey(key, 1) != keys[0]) return 4;
    cout << "PASS concurrent cache lookup, wrong-key rejection and stable reference" << endl;
}

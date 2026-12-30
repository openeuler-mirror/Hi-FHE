// Diagnostic only. Link this object with GNU ld --wrap (see v31_trace.py).
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <execinfo.h>

extern "C" void *__real__Znam(std::size_t);
extern "C" void __real__ZdaPv(void *);
extern "C" void __real__ZdaPvm(void *, std::size_t);

namespace {
constexpr int depth = 12;
struct Entry {
    void *ptr;
    std::size_t bytes;
    int frames;
    void *stack[depth];
};
Entry records[8192];
bool enabled;
std::size_t used, allocated, freed, allocations, releases;

void release(void *p) {
    if (!enabled || !p) return;
    for (std::size_t i = used; i > 0; --i) {
        if (records[i-1].ptr != p) continue;
        freed += records[i-1].bytes;
        ++releases;
        records[i-1] = records[--used];
        break;
    }
}
}

extern "C" void *__wrap__Znam(std::size_t bytes) {
    void *p = __real__Znam(bytes);
    if (enabled && bytes >= 65536) {
        if (used == sizeof(records) / sizeof(Entry)) std::abort();
        auto &r = records[used++];
        r.ptr = p;
        r.bytes = bytes;
        r.frames = backtrace(r.stack, depth);
        allocated += bytes;
        ++allocations;
    }
    return p;
}

extern "C" void __wrap__ZdaPv(void *p) {
    release(p);
    __real__ZdaPv(p);
}

extern "C" void __wrap__ZdaPvm(void *p, std::size_t bytes) {
    release(p);
    __real__ZdaPvm(p, bytes);
}

void beginTrace() {
    void *frames[depth];
    backtrace(frames, depth);
    enabled = true;
}

void endTrace() {
    enabled = false;
    std::printf("trace allocations=%zu releases=%zu live=%zu allocated_kib=%zu freed_kib=%zu live_kib=%zu\n",
                allocations, releases, used, allocated / 1024, freed / 1024, (allocated - freed) / 1024);
    for (std::size_t i = 0; i < used; ++i) {
        auto &r = records[i];
        std::printf("live_array %zu", r.bytes);
        for (int f = 1; f < r.frames; ++f)
            std::printf(" %p", static_cast<char *>(r.stack[f]) - 1);
        std::puts("");
    }
    std::fflush(stdout);
}

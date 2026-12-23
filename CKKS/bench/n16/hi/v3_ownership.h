#pragma once
#include "ciphertext.h"
#include <memory>
#include <utility>
#include <vector>

// Only for uniquely owned local ciphertexts. V2's borrowed bx in
// KeySwitchDownFirst must never be put under this guard.
namespace v3 {
inline void clear(Ciphertext &ct) {
    delete[] ct.ax;
    delete[] ct.bx;
    ct.ax = ct.bx = nullptr;
}

struct Owner {
    Ciphertext &ct;
    explicit Owner(Ciphertext &value) : ct(value) {}
    Owner(const Owner &) = delete;
    ~Owner() { clear(ct); }
};

struct Powers {
    std::vector<Ciphertext> &values;
    explicit Powers(std::vector<Ciphertext> &v) : values(v) {}
    Powers(const Powers &) = delete;
    ~Powers() { for (auto &ct : values) clear(ct); }
};

// Compute the new result before dropping the old buffers. Ciphertext's
// default move is shallow, so explicitly detach the transferred pointers.
inline void take(Ciphertext &dst, Ciphertext &&src) {
    clear(dst);
    dst = std::move(src);
    src.ax = src.bx = nullptr;
}

// The V2 tile kernel overwrites each coefficient before the inverse NTT.
// Give the eight channels disjoint rows without constructing a zero template.
struct RowView {
    uint64_t *ptr;
    uint64_t *data() const { return ptr; }
    uint64_t &operator[](size_t index) { return ptr[index]; }
};

struct Sums {
    std::unique_ptr<uint64_t[]> storage;
    std::vector<RowView> rows;
    size_t stride;
    Sums(size_t channels, size_t blocks, size_t length)
        : storage(new uint64_t[channels * blocks * length]),
          rows(channels * blocks), stride(blocks) {
        for (size_t i = 0; i < rows.size(); ++i)
            rows[i].ptr = storage.get() + i * length;
    }
    RowView *operator[](size_t channel) { return rows.data() + channel * stride; }
};
} // namespace v3

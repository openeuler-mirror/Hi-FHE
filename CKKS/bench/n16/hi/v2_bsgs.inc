// Bit-reversed odd automorphisms map each aligned 2^k interval
// to another aligned interval. Validate this once and keep local indices.
constexpr long tile = 512;
using Pair = array<Limb, 2>;
array<vector<uint16_t>, 16> lanes;
array<Row, 16> starts;
for (int j = 0; j < g; ++j) {
    lanes[j].resize(N);
    for (long n = 0; n < N; n += tile) {
        const Limb start = perm[j][n] & ~Limb(tile - 1);
        starts[j].push_back(start);
        for (long k = 0; k < tile; ++k) {
            const Limb lane = perm[j][n+k] - start;
            if (lane >= tile) throw std::runtime_error("nonlocal NTT permutation");
            lanes[j][n+k] = lane;
        }
    }
}

// Same quotient estimate and two corrections as Barrett128, inlined here
// so independent products and the two channels can be scheduled together.
auto reduce = [](Wide v, Limb q, Limb hi, Limb lo) -> Limb {
    const Limb top = v >> 64, low = v;
    const Limb quotient = (Wide(low) * hi >> 64) + (Wide(top) * lo >> 64) + top * hi;
    Limb rem = low - quotient * q;
    if (rem >= 2*q) rem -= 2*q;
    if (rem >= q) rem -= q;
    return rem;
};

array<Pair, tile> rotated;
array<array<Wide, tile>, 8> partial;
for (int r = 0; r < blocks; ++r) for (int t = 0; t < T; ++t) {
    const long off = t*N;
    const Limb mod = c.tVec[t], hi = c.trVecHigh[t], lo = c.trVecLow[t];
    for (long n = 0; n < N; n += tile) {
        for (auto &row : partial) row.fill(0);
        for (int j = 0; j < g; ++j) {
            const long pos = starts[j][n/tile];
            const auto &key = *keys[j];
            const Limb *a[4], *z[4], *d[4];
            for (size_t h = 0; h < digits.size(); ++h) {
                a[h] = key.rax[h][r].data() + off + pos;
                z[h] = key.rbx[h][r].data() + off + pos;
                d[h] = digits[h] + off + pos;
            }
            auto product = [&](auto depth) {
                for (long k = 0; k < tile; ++k) {
                    Wide x = 0, y = bxT[r][off+pos+k];
                    for (int h = 0; h < depth; ++h) {
                        const Wide digit = d[h][k];
                        x += digit * a[h][k];
                        y += digit * z[h][k];
                    }
                    rotated[k] = {reduce(x, mod, hi, lo), reduce(y, mod, hi, lo)};
                }
            };
            switch (digits.size()) {
                case 2: product(2); break;
                case 3: product(3); break;
                case 4: product(4); break;
                default: throw std::runtime_error("unexpected BSGS digit count");
            }
            const auto *index = lanes[j].data() + n;
            auto multiply = [&](int rows) {
                for (long k = 0; k < tile; ++k) {
                    const auto pair = rotated[index[k]];
                    for (int i = 0; i < rows; ++i) {
                        const Wide m = plain[g*i+j][off+n+k];
                        partial[2*i][k] += m * pair[0];
                        partial[2*i+1][k] += m * pair[1];
                    }
                }
            };
            if (j == 15) multiply(3);
            else multiply(4);
        }
        for (int u = 0; u < 8; ++u) {
            auto *dst = sums[u][r].data() + off + n;
            for (long k = 0; k < tile; ++k)
                dst[k] = reduce(partial[u][k], mod, hi, lo);
        }
    }
    for (int u = 0; u < 8; ++u)
        c.TiINTTAndEqual(sums[u][r].data() + off, t);
}

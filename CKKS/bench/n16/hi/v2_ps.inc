// Single-context driver. The last fork disables both optimizations.
bool v2Enabled = true;

// For a real constant encoded at one slot, FFTSpecialInv is the identity
// and only coefficient 0 is nonzero. Every NTT lane sees its residue.
static Ciphertext weightedPS(Bootstrapper &boot, const vector<Ciphertext> &powers,
                             const vector<double> &polynomial, size_t count) {
    auto &c = boot.context;
    if (!count || count > powers.size() || count >= polynomial.size() || count > 64)
        throw std::runtime_error("invalid PS degree");
    if (!v2Enabled) {
        vector<Ciphertext> copy(powers.begin(), powers.begin() + count);
        vector<double> weights(polynomial.begin() + 1, polynomial.begin() + count + 1);
        return boot.EvalLinearWSumMutable(copy, weights);
    }
    const auto &first = powers.front();
    long levels = first.l;
    double scale = first.scale;
    for (size_t i = 1; i < count; ++i) {
        if (powers[i].l < levels) {
            levels = powers[i].l;
            scale = powers[i].scale;
        }
    }
    // ModDown keeps exactly this prefix. Borrow it without copying the powers.
    Ciphertext out(c.N, first.slots, levels, scale * scale);
    constexpr long tile = 256;
    using Wide = unsigned __int128;
    Wide x[tile], y[tile];
    uint64_t weights[64];
    for (long l = 0; l < levels; ++l) {
        const auto q = c.qVec[l];
        // At most 64 products of two 54-bit residues fit in 114 bits.
        if (q >= (1ULL << 54) || c.N % tile)
            throw std::runtime_error("unexpected PS parameters");
        for (size_t i = 0; i < count; ++i) {
            const double value = polynomial[i + 1] * double(c.p);
            if (!(std::abs(value) < 0x1p64))
                throw std::runtime_error("PS scalar overflow");
            const auto residue = uint64_t(std::abs(value)) % q;
            weights[i] = value < 0 && residue ? q - residue : residue;
        }
        for (long off = l * c.N; off < (l + 1) * c.N; off += tile) {
            std::fill_n(x, tile, Wide(0));
            std::fill_n(y, tile, Wide(0));
            for (size_t i = 0; i < count; ++i) {
                const auto *a = powers[i].ax + off;
                const auto *b = powers[i].bx + off;
                const Wide w = weights[i];
                for (long j = 0; j < tile; ++j) {
                    x[j] += a[j] * w;
                    y[j] += b[j] * w;
                }
            }
            for (long j = 0; j < tile; ++j) {
                ModBarrett(out.ax[off+j], x[j], q, c.qrVecHigh[l], c.qrVecLow[l]);
                ModBarrett(out.bx[off+j], y[j], q, c.qrVecHigh[l], c.qrVecLow[l]);
            }
        }
    }
    boot.scheme.ReScaleByAndEqual(out, 1);
    return out;
}

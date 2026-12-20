// genecert.hpp — Exact zero-false-negative metagenomic/pangenome containment & Tanimoto screening
// over query-weighted OR-folded bit-planes with BitBound and replayable exclusion certificates.
//
// Author: Keven Crick
// Standard: C++20 stdlib only (zero external dependencies; cross-ISA deterministic over Z).
// License: Apache-2.0 (Copyright (c) 2026 Keven Crick).

#ifndef GENECERT_HPP
#define GENECERT_HPP

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace genecert {

// ============================================================================
// Portable exact SHA-256 (FIPS 180-4) for bit-identical cross-ISA digests
// ============================================================================
class Sha256 {
public:
    Sha256() { reset(); }

    void reset() {
        h_ = {
            0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
            0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u,
        };
        total_bits_ = 0;
        buf_len_ = 0;
    }

    void update(const void* data, size_t len) {
        const auto* p = static_cast<const uint8_t*>(data);
        total_bits_ += static_cast<uint64_t>(len) * 8ULL;
        while (len > 0) {
            size_t take = std::min(len, size_t{64} - buf_len_);
            std::memcpy(buf_.data() + buf_len_, p, take);
            buf_len_ += take;
            p += take;
            len -= take;
            if (buf_len_ == 64) {
                compress(buf_.data());
                buf_len_ = 0;
            }
        }
    }

    void update_u32(uint32_t v) {
        uint8_t b[4] = {
            static_cast<uint8_t>(v & 0xffu),
            static_cast<uint8_t>((v >> 8) & 0xffu),
            static_cast<uint8_t>((v >> 16) & 0xffu),
            static_cast<uint8_t>((v >> 24) & 0xffu),
        };
        update(b, 4);
    }

    void update_u64(uint64_t v) {
        uint8_t b[8];
        for (int i = 0; i < 8; ++i) {
            b[i] = static_cast<uint8_t>((v >> (8 * i)) & 0xffu);
        }
        update(b, 8);
    }

    void update_str(const std::string& s) {
        update_u64(static_cast<uint64_t>(s.size()));
        if (!s.empty()) {
            update(s.data(), s.size());
        }
    }

    std::string final_hex() {
        uint8_t pad = 0x80u;
        uint64_t bits_copy = total_bits_;
        update(&pad, 1);
        uint8_t zero = 0;
        while (buf_len_ != 56) {
            update(&zero, 1);
        }
        uint8_t len_be[8];
        for (int i = 0; i < 8; ++i) {
            len_be[i] = static_cast<uint8_t>((bits_copy >> (56 - 8 * i)) & 0xffu);
        }
        update(len_be, 8);
        static constexpr char kHex[] = "0123456789abcdef";
        std::string out(64, '0');
        for (int i = 0; i < 8; ++i) {
            uint32_t w = h_[i];
            for (int j = 0; j < 8; ++j) {
                out[static_cast<size_t>(i * 8 + j)] = kHex[(w >> (28 - 4 * j)) & 0xfu];
            }
        }
        return out;
    }

private:
    static inline uint32_t rotr(uint32_t x, uint32_t n) noexcept {
        return (x >> n) | (x << (32u - n));
    }

    void compress(const uint8_t block[64]) {
        static constexpr uint32_t kK[64] = {
            0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u,
            0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
            0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
            0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
            0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
            0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
            0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
            0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
            0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
            0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
            0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u,
            0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
            0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u,
            0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
            0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
            0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u,
        };
        uint32_t w[64];
        for (int i = 0; i < 16; ++i) {
            w[i] = (static_cast<uint32_t>(block[4 * i]) << 24) |
                   (static_cast<uint32_t>(block[4 * i + 1]) << 16) |
                   (static_cast<uint32_t>(block[4 * i + 2]) << 8) |
                   static_cast<uint32_t>(block[4 * i + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = h_[0], b = h_[1], c = h_[2], d = h_[3];
        uint32_t e = h_[4], f = h_[5], g = h_[6], h = h_[7];
        for (int i = 0; i < 64; ++i) {
            uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t t1 = h + S1 + ch + kK[i] + w[i];
            uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t t2 = S0 + maj;
            h = g;
            g = f;
            f = e;
            e = d + t1;
            d = c;
            c = b;
            b = a;
            a = t1 + t2;
        }
        h_[0] += a;
        h_[1] += b;
        h_[2] += c;
        h_[3] += d;
        h_[4] += e;
        h_[5] += f;
        h_[6] += g;
        h_[7] += h;
    }

    std::array<uint32_t, 8> h_{};
    uint64_t total_bits_ = 0;
    std::array<uint8_t, 64> buf_{};
    size_t buf_len_ = 0;
};

// ============================================================================
// Exact Integer Threshold Arithmetic (Zero Floating-Point Ambiguity)
// ============================================================================
enum class QueryMode : uint8_t {
    JACCARD = 0,         // |Q & B| / (|Q| + |B| - |Q & B|) >= num / den
    CONTAIN_Q_IN_B = 1,  // |Q & B| / |Q| >= num / den
    CONTAIN_B_IN_Q = 2,  // |Q & B| / |B| >= num / den
};

enum class CertTag : uint8_t {
    BITBOUND = 0,
    L0_OR64 = 1,
    L1_OR8 = 2,
    EXACT_REJECT = 3,
    EXACT_HIT = 4,
};

inline bool meets_threshold(QueryMode mode, uint32_t inter, uint32_t q, uint32_t b,
                            uint64_t num, uint64_t den) noexcept {
    if (q == 0 || den == 0 || num == 0) {
        return false;
    }
    const __uint128_t I = inter;
    const __uint128_t Q = q;
    const __uint128_t B = b;
    const __uint128_t N = num;
    const __uint128_t D = den;
    switch (mode) {
        case QueryMode::JACCARD:
            return (D + N) * I >= N * (Q + B);
        case QueryMode::CONTAIN_Q_IN_B:
            return D * I >= N * Q;
        case QueryMode::CONTAIN_B_IN_Q:
            if (b == 0) return false;
            return D * I >= N * B;
    }
    return false;
}

inline uint32_t min_intersection(QueryMode mode, uint32_t q, uint32_t b,
                                 uint64_t num, uint64_t den) noexcept {
    if (q == 0 || den == 0 || num == 0) {
        return std::numeric_limits<uint32_t>::max();
    }
    const __uint128_t Q = q;
    const __uint128_t B = b;
    const __uint128_t N = num;
    const __uint128_t D = den;
    __uint128_t req = 0;
    switch (mode) {
        case QueryMode::JACCARD:
            req = (N * (Q + B) + (D + N) - 1) / (D + N);
            break;
        case QueryMode::CONTAIN_Q_IN_B:
            req = (N * Q + D - 1) / D;
            break;
        case QueryMode::CONTAIN_B_IN_Q:
            if (b == 0) return std::numeric_limits<uint32_t>::max();
            req = (N * B + D - 1) / D;
            break;
    }
    if (req > static_cast<__uint128_t>(std::numeric_limits<uint32_t>::max())) {
        return std::numeric_limits<uint32_t>::max();
    }
    return static_cast<uint32_t>(req);
}

struct BitBoundRange {
    uint32_t b_lo = 1;
    uint32_t b_hi = 0;  // empty iff b_lo > b_hi
};

inline BitBoundRange compute_bitbound(QueryMode mode, uint32_t q, uint32_t M,
                                      uint64_t num, uint64_t den) noexcept {
    if (q == 0 || num == 0 || den == 0 || num > den) {
        return {1, 0};
    }
    const __uint128_t Q = q;
    const __uint128_t N = num;
    const __uint128_t D = den;
    __uint128_t lo = 1;
    __uint128_t hi = M;
    switch (mode) {
        case QueryMode::JACCARD:
            lo = (N * Q + D - 1) / D;
            hi = (D * Q) / N;
            break;
        case QueryMode::CONTAIN_Q_IN_B:
            lo = (N * Q + D - 1) / D;
            hi = M;
            break;
        case QueryMode::CONTAIN_B_IN_Q:
            lo = 1;
            hi = (D * Q) / N;
            break;
    }
    if (lo < 1) lo = 1;
    if (hi > M) hi = M;
    if (lo > hi) return {1, 0};
    return {static_cast<uint32_t>(lo), static_cast<uint32_t>(hi)};
}

// ============================================================================
// Hit Record & Screening Statistics
// ============================================================================
struct Hit {
    uint32_t orig_id = 0;
    uint32_t inter = 0;
    uint32_t pop_b = 0;

    bool operator==(const Hit& o) const noexcept {
        return orig_id == o.orig_id && inter == o.inter && pop_b == o.pop_b;
    }
    bool operator<(const Hit& o) const noexcept {
        return orig_id < o.orig_id;
    }
};

struct ScreenStats {
    uint64_t bytes_touched = 0;
    uint64_t pruned_bitbound = 0;
    uint64_t pruned_l0 = 0;
    uint64_t pruned_l1 = 0;
    uint64_t exact_evals = 0;
    uint64_t exact_hits = 0;
    bool l0_skipped_by_guard = false;
    bool l1_skipped_by_guard = false;
    std::vector<Hit> hits;
    std::vector<uint8_t> tags;  // optional, size N (indexed by sorted row)
};

// ============================================================================
// Indexed Pangenome Color Corpus (Popcount-Sorted Row-Major + Folded Planes)
// ============================================================================
struct Corpus {
    uint32_t N = 0;
    uint32_t M = 0;   // multiple of 4096
    uint32_t W = 0;   // M / 64 (full uint64 words per genome)
    uint32_t W0 = 0;  // W / 64 (Level-0 f=64 OR/XOR words per genome)
    uint32_t W1 = 0;  // W / 8  (Level-1 f=8  OR words per genome)

    std::vector<uint32_t> orig_id;      // [N]
    std::vector<uint32_t> pop;          // [N] sorted ascending
    std::vector<uint32_t> pop_offsets;  // [M + 2]
    std::vector<uint64_t> full_bits;    // [N * W]
    std::vector<uint64_t> f0_or;        // [N * W0]
    std::vector<uint64_t> f1_or;        // [N * W1]
    std::vector<uint64_t> f0_xor;       // [N * W0]

    // Baseline secondary structures (built on same sorted corpus)
    std::vector<uint32_t> inv_offsets;  // [M + 1]
    std::vector<uint32_t> inv_postings; // genome sorted-row indices per unitig
    std::vector<uint32_t> list_offsets; // [N + 1]
    std::vector<uint32_t> list_unitigs; // sorted unitig IDs per genome

    void build_from_raw(uint32_t n, uint32_t m, const std::vector<uint64_t>& raw_bits,
                        bool build_aux_baselines = true) {
        if (m == 0 || (m % 4096u) != 0) {
            throw std::invalid_argument("M must be a positive multiple of 4096");
        }
        N = n;
        M = m;
        W = M / 64u;
        W0 = W / 64u;
        W1 = W / 8u;
        if (raw_bits.size() != static_cast<size_t>(N) * W) {
            throw std::invalid_argument("raw_bits size mismatch");
        }

        // Compute exact popcounts and stable sort by (pop asc, orig_id asc)
        std::vector<std::pair<uint32_t, uint32_t>> order(N);
        for (uint32_t i = 0; i < N; ++i) {
            uint32_t pc = 0;
            const uint64_t* row = raw_bits.data() + static_cast<size_t>(i) * W;
            for (uint32_t w = 0; w < W; ++w) {
                pc += static_cast<uint32_t>(std::popcount(row[w]));
            }
            order[i] = {pc, i};
        }
        std::sort(order.begin(), order.end());

        orig_id.resize(N);
        pop.resize(N);
        full_bits.assign(static_cast<size_t>(N) * W, 0ULL);
        f0_or.assign(static_cast<size_t>(N) * W0, 0ULL);
        f1_or.assign(static_cast<size_t>(N) * W1, 0ULL);
        f0_xor.assign(static_cast<size_t>(N) * W0, 0ULL);

        pop_offsets.assign(static_cast<size_t>(M) + 2u, 0u);
        for (uint32_t r = 0; r < N; ++r) {
            uint32_t pc = order[r].first;
            uint32_t oid = order[r].second;
            pop[r] = pc;
            orig_id[r] = oid;
            pop_offsets[static_cast<size_t>(pc) + 1u]++;

            const uint64_t* src = raw_bits.data() + static_cast<size_t>(oid) * W;
            uint64_t* dst = full_bits.data() + static_cast<size_t>(r) * W;
            std::memcpy(dst, src, static_cast<size_t>(W) * sizeof(uint64_t));

            // Level-0 f=64 OR-fold and XOR-fold
            uint64_t* d0_or = f0_or.data() + static_cast<size_t>(r) * W0;
            uint64_t* d0_xor = f0_xor.data() + static_cast<size_t>(r) * W0;
            for (uint32_t w0 = 0; w0 < W0; ++w0) {
                uint64_t or_word = 0ULL;
                uint64_t xor_word = 0ULL;
                const uint32_t base = w0 * 64u;
                for (uint32_t b = 0; b < 64u; ++b) {
                    uint64_t x = dst[base + b];
                    if (x != 0ULL) {
                        or_word |= (1ULL << b);
                    }
                    if ((std::popcount(x) & 1) != 0) {
                        xor_word |= (1ULL << b);
                    }
                }
                d0_or[w0] = or_word;
                d0_xor[w0] = xor_word;
            }

            // Level-1 f=8 OR-fold (8 bits per source uint64 word -> 8 source words per W1 word)
            uint64_t* d1_or = f1_or.data() + static_cast<size_t>(r) * W1;
            for (uint32_t w1 = 0; w1 < W1; ++w1) {
                uint64_t out_word = 0ULL;
                const uint32_t base = w1 * 8u;
                for (uint32_t k = 0; k < 8u; ++k) {
                    uint64_t x = dst[base + k];
                    uint64_t byte_mask = 0ULL;
                    for (uint32_t byte_i = 0; byte_i < 8u; ++byte_i) {
                        if (((x >> (8u * byte_i)) & 0xffULL) != 0ULL) {
                            byte_mask |= (1ULL << byte_i);
                        }
                    }
                    out_word |= (byte_mask << (8u * k));
                }
                d1_or[w1] = out_word;
            }
        }
        for (uint32_t p = 1; p <= M + 1u; ++p) {
            pop_offsets[p] += pop_offsets[p - 1u];
        }

        if (build_aux_baselines) {
            build_inverted_and_lists();
        } else {
            inv_offsets.clear();
            inv_postings.clear();
            list_offsets.clear();
            list_unitigs.clear();
        }
    }

    std::string digest_sha256() const {
        Sha256 h;
        h.update_u32(N);
        h.update_u32(M);
        h.update(orig_id.data(), orig_id.size() * sizeof(uint32_t));
        h.update(pop.data(), pop.size() * sizeof(uint32_t));
        h.update(full_bits.data(), full_bits.size() * sizeof(uint64_t));
        h.update(f0_or.data(), f0_or.size() * sizeof(uint64_t));
        h.update(f1_or.data(), f1_or.size() * sizeof(uint64_t));
        return h.final_hex();
    }

private:
    void build_inverted_and_lists() {
        inv_offsets.assign(static_cast<size_t>(M) + 1u, 0u);
        list_offsets.assign(static_cast<size_t>(N) + 1u, 0u);
        uint64_t total_ones = 0;
        for (uint32_t r = 0; r < N; ++r) {
            list_offsets[static_cast<size_t>(r) + 1u] = pop[r];
            total_ones += pop[r];
            const uint64_t* row = full_bits.data() + static_cast<size_t>(r) * W;
            for (uint32_t w = 0; w < W; ++w) {
                uint64_t x = row[w];
                const uint32_t base = w * 64u;
                while (x != 0ULL) {
                    uint32_t tz = static_cast<uint32_t>(std::countr_zero(x));
                    inv_offsets[static_cast<size_t>(base + tz) + 1u]++;
                    x &= (x - 1ULL);
                }
            }
        }
        for (uint32_t r = 1; r <= N; ++r) {
            list_offsets[r] += list_offsets[r - 1u];
        }
        for (uint32_t u = 1; u <= M; ++u) {
            inv_offsets[u] += inv_offsets[u - 1u];
        }
        list_unitigs.resize(static_cast<size_t>(total_ones));
        inv_postings.resize(static_cast<size_t>(total_ones));
        std::vector<uint32_t> inv_cursor = inv_offsets;

        for (uint32_t r = 0; r < N; ++r) {
            uint32_t lpos = list_offsets[r];
            const uint64_t* row = full_bits.data() + static_cast<size_t>(r) * W;
            for (uint32_t w = 0; w < W; ++w) {
                uint64_t x = row[w];
                const uint32_t base = w * 64u;
                while (x != 0ULL) {
                    uint32_t tz = static_cast<uint32_t>(std::countr_zero(x));
                    uint32_t u = base + tz;
                    list_unitigs[lpos++] = u;
                    inv_postings[inv_cursor[u]++] = r;
                    x &= (x - 1ULL);
                }
            }
        }
    }
};

// ============================================================================
// Query Precomputation (L1-Resident Bit-Plane Masks M_r(Q) + Dual Masks)
// ============================================================================
struct QueryPrecomp {
    uint32_t M = 0;
    uint32_t W = 0;
    uint32_t W0 = 0;
    uint32_t W1 = 0;
    uint32_t pop_q = 0;

    std::vector<uint64_t> bits;     // [W]
    std::vector<uint32_t> unitigs;  // sorted set bit positions

    // Level-0 f=64 query weight bit-planes (weights in 0..64 -> 7 bit-planes 0..6)
    std::array<std::vector<uint64_t>, 7> f0_masks;
    std::vector<uint32_t> f0_active_bits;
    std::vector<uint64_t> f0_or_q;
    std::vector<uint64_t> f0_not_q;
    std::vector<uint64_t> f0_xor_q;

    // Level-1 f=8 query weight bit-planes (weights in 0..8 -> 4 bit-planes 0..3)
    std::array<std::vector<uint64_t>, 4> f1_masks;
    std::vector<uint32_t> f1_active_bits;
    std::vector<uint64_t> f1_or_q;
    std::vector<uint64_t> f1_not_q;

    void prepare(uint32_t m, const uint64_t* q_bits) {
        M = m;
        W = M / 64u;
        W0 = W / 64u;
        W1 = W / 8u;
        bits.assign(q_bits, q_bits + W);
        unitigs.clear();
        pop_q = 0;

        for (int b = 0; b < 7; ++b) f0_masks[b].assign(W0, 0ULL);
        for (int b = 0; b < 4; ++b) f1_masks[b].assign(W1, 0ULL);
        f0_or_q.assign(W0, 0ULL);
        f0_not_q.assign(W0, 0ULL);
        f0_xor_q.assign(W0, 0ULL);
        f1_or_q.assign(W1, 0ULL);
        f1_not_q.assign(W1, 0ULL);

        for (uint32_t w = 0; w < W; ++w) {
            uint64_t x = bits[w];
            uint32_t pc = static_cast<uint32_t>(std::popcount(x));
            pop_q += pc;

            // Level-0 block j = w
            uint32_t w0 = w >> 6u;
            uint32_t bit0 = w & 63u;
            uint64_t m0 = 1ULL << bit0;
            if (pc != 0u) {
                f0_or_q[w0] |= m0;
                for (uint32_t bp = 0; bp < 7u; ++bp) {
                    if ((pc >> bp) & 1u) {
                        f0_masks[bp][w0] |= m0;
                    }
                }
            }
            if ((pc & 1u) != 0u) {
                f0_xor_q[w0] |= m0;
            }

            // Level-1 blocks (8 bytes inside word w)
            uint32_t w1 = w >> 3u;
            uint32_t sub = (w & 7u) * 8u;
            for (uint32_t bi = 0; bi < 8u; ++bi) {
                uint32_t byte_val = static_cast<uint32_t>((x >> (8u * bi)) & 0xffULL);
                uint32_t bpc = static_cast<uint32_t>(std::popcount(byte_val));
                if (bpc != 0u) {
                    uint64_t m1 = 1ULL << (sub + bi);
                    f1_or_q[w1] |= m1;
                    for (uint32_t bp = 0; bp < 4u; ++bp) {
                        if ((bpc >> bp) & 1u) {
                            f1_masks[bp][w1] |= m1;
                        }
                    }
                }
            }

            // Extract sorted unitig IDs
            uint32_t base = w * 64u;
            while (x != 0ULL) {
                uint32_t tz = static_cast<uint32_t>(std::countr_zero(x));
                unitigs.push_back(base + tz);
                x &= (x - 1ULL);
            }
        }

        f0_active_bits.clear();
        for (uint32_t bp = 0; bp < 7u; ++bp) {
            bool any = false;
            for (uint32_t w0 = 0; w0 < W0; ++w0) {
                if (f0_masks[bp][w0] != 0ULL) {
                    any = true;
                    break;
                }
            }
            if (any) f0_active_bits.push_back(bp);
        }
        for (uint32_t w0 = 0; w0 < W0; ++w0) {
            f0_not_q[w0] = ~f0_or_q[w0];
        }

        f1_active_bits.clear();
        for (uint32_t bp = 0; bp < 4u; ++bp) {
            bool any = false;
            for (uint32_t w1 = 0; w1 < W1; ++w1) {
                if (f1_masks[bp][w1] != 0ULL) {
                    any = true;
                    break;
                }
            }
            if (any) f1_active_bits.push_back(bp);
        }
        for (uint32_t w1 = 0; w1 < W1; ++w1) {
            f1_not_q[w1] = ~f1_or_q[w1];
        }
    }
};

// ============================================================================
// Exact Upper-Bound Evaluators (OR-Folded Query-Weighted + Dual Miss Bound)
// ============================================================================
inline uint32_t eval_f0_upper_bound(const QueryPrecomp& qp, const uint64_t* f0_b,
                                    uint32_t pop_b) noexcept {
    uint32_t u_or = 0u;
    uint32_t miss = 0u;
    const uint32_t W0 = qp.W0;
    const size_t n_act = qp.f0_active_bits.size();
    for (uint32_t w = 0; w < W0; ++w) {
        const uint64_t fb = f0_b[w];
        for (size_t i = 0; i < n_act; ++i) {
            const uint32_t bp = qp.f0_active_bits[i];
            u_or += static_cast<uint32_t>(std::popcount(fb & qp.f0_masks[bp][w])) << bp;
        }
        miss += static_cast<uint32_t>(std::popcount(fb & qp.f0_not_q[w]));
    }
    const uint32_t u_miss = (pop_b > miss) ? (pop_b - miss) : 0u;
    return std::min(u_or, u_miss);
}

inline uint32_t eval_f1_upper_bound(const QueryPrecomp& qp, const uint64_t* f1_b,
                                    uint32_t pop_b) noexcept {
    uint32_t u_or = 0u;
    uint32_t miss = 0u;
    const uint32_t W1 = qp.W1;
    const size_t n_act = qp.f1_active_bits.size();
    for (uint32_t w = 0; w < W1; ++w) {
        const uint64_t fb = f1_b[w];
        for (size_t i = 0; i < n_act; ++i) {
            const uint32_t bp = qp.f1_active_bits[i];
            u_or += static_cast<uint32_t>(std::popcount(fb & qp.f1_masks[bp][w])) << bp;
        }
        miss += static_cast<uint32_t>(std::popcount(fb & qp.f1_not_q[w]));
    }
    const uint32_t u_miss = (pop_b > miss) ? (pop_b - miss) : 0u;
    return std::min(u_or, u_miss);
}

inline uint32_t exact_intersection_words(const uint64_t* a, const uint64_t* b,
                                         uint32_t W) noexcept {
    uint32_t acc = 0u;
    for (uint32_t w = 0; w < W; ++w) {
        acc += static_cast<uint32_t>(std::popcount(a[w] & b[w]));
    }
    return acc;
}

// ============================================================================
// Engine 0: GeneCert (BitBound + Adaptive 32-Genome Pilot + L0/L1 OR-Cascade)
// ============================================================================
inline ScreenStats run_genecert(const Corpus& c, const QueryPrecomp& qp,
                                QueryMode mode, uint64_t num, uint64_t den,
                                bool emit_tags = false,
                                bool mutant_broken_slate_bound = false,
                                bool mutant_drop_boundary = false,
                                bool mutant_tight_bitbound = false) {
    ScreenStats st;
    if (emit_tags) {
        st.tags.assign(c.N, static_cast<uint8_t>(CertTag::BITBOUND));
    }
    if (qp.pop_q == 0u) {
        st.pruned_bitbound = c.N;
        return st;
    }

    BitBoundRange bb = compute_bitbound(mode, qp.pop_q, c.M, num, den);
    if (mutant_tight_bitbound && bb.b_lo <= bb.b_hi) {
        bb.b_lo += 1u;  // Deliberate planted bug: off-by-1 BitBound tightening
    }
    if (bb.b_lo > bb.b_hi) {
        st.pruned_bitbound = c.N;
        return st;
    }

    const uint32_t row_lo = c.pop_offsets[bb.b_lo];
    const uint32_t row_hi = c.pop_offsets[bb.b_hi + 1u];
    const uint32_t range = row_hi - row_lo;
    st.pruned_bitbound = static_cast<uint64_t>(c.N - range);
    if (range == 0u) {
        return st;
    }

    const uint64_t bytes_f0 = static_cast<uint64_t>(c.W0) * 8ULL;
    const uint64_t bytes_f1 = static_cast<uint64_t>(c.W1) * 8ULL;
    const uint64_t bytes_full = static_cast<uint64_t>(c.W) * 8ULL;

    // Deterministic 32-genome stride pilot to skip saturated OR-planes safely
    bool use_l0 = true;
    bool use_l1 = true;
    if (range >= 256u && !mutant_broken_slate_bound) {
        constexpr uint32_t kPilot = 32u;
        uint32_t l0_pruned = 0u;
        uint32_t l0_surv_rows[kPilot];
        uint32_t n_l0_surv = 0u;
        for (uint32_t i = 0; i < kPilot; ++i) {
            uint32_t r = row_lo + static_cast<uint32_t>((static_cast<uint64_t>(i) * range) / kPilot);
            uint32_t imin = min_intersection(mode, qp.pop_q, c.pop[r], num, den);
            const uint64_t* f0_b = c.f0_or.data() + static_cast<size_t>(r) * c.W0;
            uint32_t ub0 = eval_f0_upper_bound(qp, f0_b, c.pop[r]);
            st.bytes_touched += bytes_f0;
            if (ub0 < imin) {
                ++l0_pruned;
            } else {
                l0_surv_rows[n_l0_surv++] = r;
            }
        }
        if (l0_pruned * 4u < kPilot) {  // < 25% pruned at L0 -> skip L0
            use_l0 = false;
            st.l0_skipped_by_guard = true;
            // Pilot L1 directly on the 32 stride rows
            uint32_t l1_pruned = 0u;
            for (uint32_t i = 0; i < kPilot; ++i) {
                uint32_t r = row_lo + static_cast<uint32_t>((static_cast<uint64_t>(i) * range) / kPilot);
                uint32_t imin = min_intersection(mode, qp.pop_q, c.pop[r], num, den);
                const uint64_t* f1_b = c.f1_or.data() + static_cast<size_t>(r) * c.W1;
                uint32_t ub1 = eval_f1_upper_bound(qp, f1_b, c.pop[r]);
                st.bytes_touched += bytes_f1;
                if (ub1 < imin) ++l1_pruned;
            }
            if (l1_pruned * 4u < kPilot) {
                use_l1 = false;
                st.l1_skipped_by_guard = true;
            }
        } else if (n_l0_surv >= 4u) {
            uint32_t l1_pruned = 0u;
            for (uint32_t i = 0; i < n_l0_surv; ++i) {
                uint32_t r = l0_surv_rows[i];
                uint32_t imin = min_intersection(mode, qp.pop_q, c.pop[r], num, den);
                const uint64_t* f1_b = c.f1_or.data() + static_cast<size_t>(r) * c.W1;
                uint32_t ub1 = eval_f1_upper_bound(qp, f1_b, c.pop[r]);
                st.bytes_touched += bytes_f1;
                if (ub1 < imin) ++l1_pruned;
            }
            if (l1_pruned * 4u < n_l0_surv) {
                use_l1 = false;
                st.l1_skipped_by_guard = true;
            }
        }
    }

    // Main certified scan over [row_lo, row_hi)
    for (uint32_t r = row_lo; r < row_hi; ++r) {
        const uint32_t pb = c.pop[r];
        const uint32_t imin = min_intersection(mode, qp.pop_q, pb, num, den);

        if (use_l0) {
            const uint64_t* f0_b = c.f0_or.data() + static_cast<size_t>(r) * c.W0;
            st.bytes_touched += bytes_f0;
            uint32_t ub0 = 0u;
            if (mutant_broken_slate_bound) {
                // Deliberate planted bug (wave-2 slate formula): unweighted popcount(F0(Q) & F0(B))
                for (uint32_t w = 0; w < c.W0; ++w) {
                    ub0 += static_cast<uint32_t>(std::popcount(qp.f0_or_q[w] & f0_b[w]));
                }
            } else {
                ub0 = eval_f0_upper_bound(qp, f0_b, pb);
            }
            if (ub0 < imin) {
                st.pruned_l0++;
                if (emit_tags) st.tags[r] = static_cast<uint8_t>(CertTag::L0_OR64);
                continue;
            }
        }

        if (use_l1) {
            const uint64_t* f1_b = c.f1_or.data() + static_cast<size_t>(r) * c.W1;
            st.bytes_touched += bytes_f1;
            uint32_t ub1 = eval_f1_upper_bound(qp, f1_b, pb);
            if (ub1 < imin) {
                st.pruned_l1++;
                if (emit_tags) st.tags[r] = static_cast<uint8_t>(CertTag::L1_OR8);
                continue;
            }
        }

        const uint64_t* fb = c.full_bits.data() + static_cast<size_t>(r) * c.W;
        st.bytes_touched += bytes_full;
        st.exact_evals++;
        const uint32_t inter = exact_intersection_words(qp.bits.data(), fb, c.W);
        const bool ok = mutant_drop_boundary ? (inter > imin) : (inter >= imin);
        if (ok) {
            st.exact_hits++;
            st.hits.push_back({c.orig_id[r], inter, pb});
            if (emit_tags) st.tags[r] = static_cast<uint8_t>(CertTag::EXACT_HIT);
        } else {
            if (emit_tags) st.tags[r] = static_cast<uint8_t>(CertTag::EXACT_REJECT);
        }
    }
    std::sort(st.hits.begin(), st.hits.end());
    return st;
}

// ============================================================================
// Baseline 1: Clean-Room Scalar Exact Oracle (No Folding, No BitBound)
// ============================================================================
inline ScreenStats run_oracle_scalar(const Corpus& c, const QueryPrecomp& qp,
                                     QueryMode mode, uint64_t num, uint64_t den) {
    ScreenStats st;
    if (qp.pop_q == 0u) return st;
    const uint64_t bytes_full = static_cast<uint64_t>(c.W) * 8ULL;
    for (uint32_t r = 0; r < c.N; ++r) {
        const uint64_t* fb = c.full_bits.data() + static_cast<size_t>(r) * c.W;
        st.bytes_touched += bytes_full;
        st.exact_evals++;
        uint32_t inter = 0u;
        for (uint32_t w = 0; w < c.W; ++w) {
            inter += static_cast<uint32_t>(std::popcount(qp.bits[w] & fb[w]));
        }
        if (meets_threshold(mode, inter, qp.pop_q, c.pop[r], num, den)) {
            st.exact_hits++;
            st.hits.push_back({c.orig_id[r], inter, c.pop[r]});
        }
    }
    std::sort(st.hits.begin(), st.hits.end());
    return st;
}

// ============================================================================
// Baseline 2: chemfp / FPSim2-Style Popcount-Sorted BitBound + Full Scan
// ============================================================================
inline ScreenStats run_bitbound_full(const Corpus& c, const QueryPrecomp& qp,
                                     QueryMode mode, uint64_t num, uint64_t den) {
    ScreenStats st;
    if (qp.pop_q == 0u) {
        st.pruned_bitbound = c.N;
        return st;
    }
    const BitBoundRange bb = compute_bitbound(mode, qp.pop_q, c.M, num, den);
    if (bb.b_lo > bb.b_hi) {
        st.pruned_bitbound = c.N;
        return st;
    }
    const uint32_t row_lo = c.pop_offsets[bb.b_lo];
    const uint32_t row_hi = c.pop_offsets[bb.b_hi + 1u];
    st.pruned_bitbound = static_cast<uint64_t>(c.N - (row_hi - row_lo));
    const uint64_t bytes_full = static_cast<uint64_t>(c.W) * 8ULL;

    for (uint32_t r = row_lo; r < row_hi; ++r) {
        const uint32_t pb = c.pop[r];
        const uint32_t imin = min_intersection(mode, qp.pop_q, pb, num, den);
        const uint64_t* fb = c.full_bits.data() + static_cast<size_t>(r) * c.W;
        st.bytes_touched += bytes_full;
        st.exact_evals++;
        const uint32_t inter = exact_intersection_words(qp.bits.data(), fb, c.W);
        if (inter >= imin) {
            st.exact_hits++;
            st.hits.push_back({c.orig_id[r], inter, pb});
        }
    }
    std::sort(st.hits.begin(), st.hits.end());
    return st;
}

// ============================================================================
// Baseline 3: ExactTanimoto / Baldi-Hirschberg-Nasr Style 128 B XOR-Fold + BitBound
// ============================================================================
inline ScreenStats run_xorfold_bitbound(const Corpus& c, const QueryPrecomp& qp,
                                        QueryMode mode, uint64_t num, uint64_t den) {
    ScreenStats st;
    if (qp.pop_q == 0u) {
        st.pruned_bitbound = c.N;
        return st;
    }
    const BitBoundRange bb = compute_bitbound(mode, qp.pop_q, c.M, num, den);
    if (bb.b_lo > bb.b_hi) {
        st.pruned_bitbound = c.N;
        return st;
    }
    const uint32_t row_lo = c.pop_offsets[bb.b_lo];
    const uint32_t row_hi = c.pop_offsets[bb.b_hi + 1u];
    st.pruned_bitbound = static_cast<uint64_t>(c.N - (row_hi - row_lo));
    const uint64_t bytes_f0 = static_cast<uint64_t>(c.W0) * 8ULL;
    const uint64_t bytes_full = static_cast<uint64_t>(c.W) * 8ULL;
    const uint32_t G0 = c.W0 * 64u;

    for (uint32_t r = row_lo; r < row_hi; ++r) {
        const uint32_t pb = c.pop[r];
        const uint32_t imin = min_intersection(mode, qp.pop_q, pb, num, den);
        const uint64_t sum_qb = static_cast<uint64_t>(qp.pop_q) + static_cast<uint64_t>(pb);
        const uint64_t two_imin = 2ULL * static_cast<uint64_t>(imin);
        // Only read the XOR plane if d_max < G0 (otherwise XOR fold mathematically cannot prune)
        if (sum_qb >= two_imin && (sum_qb - two_imin) < G0) {
            const uint32_t d_max = static_cast<uint32_t>(sum_qb - two_imin);
            const uint64_t* fx = c.f0_xor.data() + static_cast<size_t>(r) * c.W0;
            st.bytes_touched += bytes_f0;
            uint32_t d_lo = 0u;
            for (uint32_t w = 0; w < c.W0; ++w) {
                d_lo += static_cast<uint32_t>(std::popcount(qp.f0_xor_q[w] ^ fx[w]));
            }
            if (d_lo > d_max) {
                st.pruned_l0++;
                continue;
            }
        }
        const uint64_t* fb = c.full_bits.data() + static_cast<size_t>(r) * c.W;
        st.bytes_touched += bytes_full;
        st.exact_evals++;
        const uint32_t inter = exact_intersection_words(qp.bits.data(), fb, c.W);
        if (inter >= imin) {
            st.exact_hits++;
            st.hits.push_back({c.orig_id[r], inter, pb});
        }
    }
    std::sort(st.hits.begin(), st.hits.end());
    return st;
}

// ============================================================================
// Baseline 4: Fulgor / Themisto Style Exact ScanCount Inverted Index (Touched-List)
// ============================================================================
inline ScreenStats run_invlist_exact(const Corpus& c, const QueryPrecomp& qp,
                                     QueryMode mode, uint64_t num, uint64_t den,
                                     std::vector<uint32_t>& counts_buf,
                                     std::vector<uint32_t>& touched_buf) {
    ScreenStats st;
    if (qp.pop_q == 0u) return st;
    if (counts_buf.size() < c.N) counts_buf.assign(c.N, 0u);
    touched_buf.clear();

    const BitBoundRange bb = compute_bitbound(mode, qp.pop_q, c.M, num, den);
    if (bb.b_lo > bb.b_hi) {
        st.pruned_bitbound = c.N;
        return st;
    }

    for (uint32_t u : qp.unitigs) {
        const uint32_t p_lo = c.inv_offsets[u];
        const uint32_t p_hi = c.inv_offsets[u + 1u];
        st.bytes_touched += static_cast<uint64_t>(p_hi - p_lo) * sizeof(uint32_t);
        for (uint32_t idx = p_lo; idx < p_hi; ++idx) {
            const uint32_t r = c.inv_postings[idx];
            if (counts_buf[r] == 0u) {
                touched_buf.push_back(r);
            }
            counts_buf[r]++;
        }
    }
    st.bytes_touched += static_cast<uint64_t>(touched_buf.size()) * sizeof(uint32_t);

    for (uint32_t r : touched_buf) {
        const uint32_t inter = counts_buf[r];
        counts_buf[r] = 0u;
        const uint32_t pb = c.pop[r];
        if (pb < bb.b_lo || pb > bb.b_hi) continue;
        st.exact_evals++;
        const uint32_t imin = min_intersection(mode, qp.pop_q, pb, num, den);
        if (inter >= imin) {
            st.exact_hits++;
            st.hits.push_back({c.orig_id[r], inter, pb});
        }
    }
    std::sort(st.hits.begin(), st.hits.end());
    return st;
}

// ============================================================================
// Baseline 5: sourmash-Style Exact Unsketched Sorted-List Containment + BitBound
// ============================================================================
inline ScreenStats run_sorted_list_contain(const Corpus& c, const QueryPrecomp& qp,
                                           QueryMode mode, uint64_t num, uint64_t den) {
    ScreenStats st;
    if (qp.pop_q == 0u) {
        st.pruned_bitbound = c.N;
        return st;
    }
    const BitBoundRange bb = compute_bitbound(mode, qp.pop_q, c.M, num, den);
    if (bb.b_lo > bb.b_hi) {
        st.pruned_bitbound = c.N;
        return st;
    }
    const uint32_t row_lo = c.pop_offsets[bb.b_lo];
    const uint32_t row_hi = c.pop_offsets[bb.b_hi + 1u];
    st.pruned_bitbound = static_cast<uint64_t>(c.N - (row_hi - row_lo));

    const uint32_t* q_ptr = qp.unitigs.data();
    const uint32_t q_len = static_cast<uint32_t>(qp.unitigs.size());
    st.bytes_touched += static_cast<uint64_t>(q_len) * sizeof(uint32_t);

    for (uint32_t r = row_lo; r < row_hi; ++r) {
        const uint32_t pb = c.pop[r];
        const uint32_t imin = min_intersection(mode, qp.pop_q, pb, num, den);
        const uint32_t b_lo_idx = c.list_offsets[r];
        const uint32_t b_hi_idx = c.list_offsets[r + 1u];
        const uint32_t* b_ptr = c.list_unitigs.data() + b_lo_idx;
        const uint32_t b_len = b_hi_idx - b_lo_idx;
        st.bytes_touched += static_cast<uint64_t>(b_len) * sizeof(uint32_t);
        st.exact_evals++;

        uint32_t i = 0u, j = 0u, inter = 0u;
        while (i < q_len && j < b_len) {
            if (q_ptr[i] == b_ptr[j]) {
                ++inter;
                ++i;
                ++j;
            } else if (q_ptr[i] < b_ptr[j]) {
                ++i;
            } else {
                ++j;
            }
        }
        if (inter >= imin) {
            st.exact_hits++;
            st.hits.push_back({c.orig_id[r], inter, pb});
        }
    }
    std::sort(st.hits.begin(), st.hits.end());
    return st;
}

// ============================================================================
// Binary Certificate Bundle Writer (Verified by Hash-Disjoint genecert_verify)
// ============================================================================
struct CertQueryEntry {
    QueryMode mode = QueryMode::JACCARD;
    uint64_t num = 1;
    uint64_t den = 2;
    std::vector<uint64_t> q_bits;  // [W]
    std::vector<uint8_t> tags;     // [N]
    std::vector<Hit> hits;         // sorted by orig_id
};

inline void write_cert_bundle(const std::string& path, const Corpus& c,
                              const std::vector<CertQueryEntry>& queries,
                              const std::vector<uint64_t>* override_f0 = nullptr) {
    std::ofstream ofs(path, std::ios::binary | std::ios::trunc);
    if (!ofs) {
        throw std::runtime_error("Cannot open certificate bundle for writing: " + path);
    }
    const char magic[8] = {'G', 'C', 'E', 'R', 'T', 'V', '1', '\0'};
    ofs.write(magic, 8);
    auto wr32 = [&](uint32_t v) { ofs.write(reinterpret_cast<const char*>(&v), 4); };
    auto wr64 = [&](uint64_t v) { ofs.write(reinterpret_cast<const char*>(&v), 8); };

    wr32(c.N);
    wr32(c.M);
    wr32(static_cast<uint32_t>(queries.size()));

    ofs.write(reinterpret_cast<const char*>(c.orig_id.data()),
              static_cast<std::streamsize>(c.orig_id.size() * sizeof(uint32_t)));
    ofs.write(reinterpret_cast<const char*>(c.pop.data()),
              static_cast<std::streamsize>(c.pop.size() * sizeof(uint32_t)));
    ofs.write(reinterpret_cast<const char*>(c.full_bits.data()),
              static_cast<std::streamsize>(c.full_bits.size() * sizeof(uint64_t)));
    const auto& f0_ref = override_f0 ? *override_f0 : c.f0_or;
    ofs.write(reinterpret_cast<const char*>(f0_ref.data()),
              static_cast<std::streamsize>(f0_ref.size() * sizeof(uint64_t)));
    ofs.write(reinterpret_cast<const char*>(c.f1_or.data()),
              static_cast<std::streamsize>(c.f1_or.size() * sizeof(uint64_t)));

    for (const auto& q : queries) {
        uint8_t mbyte = static_cast<uint8_t>(q.mode);
        ofs.write(reinterpret_cast<const char*>(&mbyte), 1);
        wr64(q.num);
        wr64(q.den);
        ofs.write(reinterpret_cast<const char*>(q.q_bits.data()),
                  static_cast<std::streamsize>(q.q_bits.size() * sizeof(uint64_t)));
        ofs.write(reinterpret_cast<const char*>(q.tags.data()),
                  static_cast<std::streamsize>(q.tags.size()));
        wr32(static_cast<uint32_t>(q.hits.size()));
        for (const auto& h : q.hits) {
            wr32(h.orig_id);
            wr32(h.inter);
            wr32(h.pop_b);
        }
    }
    ofs.flush();
    if (!ofs) {
        throw std::runtime_error("Write error while sealing certificate bundle: " + path);
    }
}

}  // namespace genecert

#endif  // GENECERT_HPP

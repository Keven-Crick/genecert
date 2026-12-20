// genecert_verify.cpp — Hash-disjoint standalone clean-room certificate verifier for GeneCert.
// Deliberately does NOT include genecert.hpp; independently verifies OR-plane soundness,
// BitBound exclusions, L0/L1 query-weighted OR & dual miss exclusions, exact rejects, and hits.
//
// Author: Keven Crick
// Standard: C++20 stdlib only (zero external dependencies).

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

struct HitRow {
    uint32_t orig_id;
    uint32_t inter;
    uint32_t pop_b;
};

static bool exact_meets(uint8_t mode, uint32_t inter, uint32_t q, uint32_t b,
                        uint64_t num, uint64_t den) noexcept {
    if (q == 0 || num == 0 || den == 0) return false;
    const __uint128_t I = inter;
    const __uint128_t Q = q;
    const __uint128_t B = b;
    const __uint128_t N = num;
    const __uint128_t D = den;
    if (mode == 0) return (D + N) * I >= N * (Q + B);  // JACCARD
    if (mode == 1) return D * I >= N * Q;              // CONTAIN_Q_IN_B
    if (mode == 2) return (b > 0) && (D * I >= N * B); // CONTAIN_B_IN_Q
    return false;
}

static uint32_t exact_imin(uint8_t mode, uint32_t q, uint32_t b,
                           uint64_t num, uint64_t den) noexcept {
    if (q == 0 || num == 0 || den == 0) return std::numeric_limits<uint32_t>::max();
    const __uint128_t Q = q;
    const __uint128_t B = b;
    const __uint128_t N = num;
    const __uint128_t D = den;
    __uint128_t req = 0;
    if (mode == 0) {
        req = (N * (Q + B) + (D + N) - 1) / (D + N);
    } else if (mode == 1) {
        req = (N * Q + D - 1) / D;
    } else if (mode == 2) {
        if (b == 0) return std::numeric_limits<uint32_t>::max();
        req = (N * B + D - 1) / D;
    } else {
        return std::numeric_limits<uint32_t>::max();
    }
    if (req > static_cast<__uint128_t>(std::numeric_limits<uint32_t>::max())) {
        return std::numeric_limits<uint32_t>::max();
    }
    return static_cast<uint32_t>(req);
}

static bool bitbound_valid_exclusion(uint8_t mode, uint32_t q, uint32_t b,
                                     uint64_t num, uint64_t den) noexcept {
    // True iff cardinality (q, b) alone mathematically makes |Q & B| >= I_min impossible
    if (q == 0 || b == 0 || num == 0 || den == 0 || num > den) return true;
    const uint32_t max_possible_inter = std::min(q, b);
    return !exact_meets(mode, max_possible_inter, q, b, num, den);
}

static bool read_exact(std::ifstream& ifs, void* dst, size_t nbytes) {
    if (nbytes == 0) return true;
    ifs.read(static_cast<char*>(dst), static_cast<std::streamsize>(nbytes));
    return static_cast<size_t>(ifs.gcount()) == nbytes;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: genecert_verify <bundle.gcert>\n";
        return 2;
    }
    const std::string path = argv[1];
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) {
        std::cerr << "VERIFY_FAIL: cannot open " << path << "\n";
        return 1;
    }

    char magic[8] = {};
    if (!read_exact(ifs, magic, 8) || std::memcmp(magic, "GCERTV1\0", 8) != 0) {
        std::cerr << "VERIFY_FAIL: bad magic\n";
        return 1;
    }

    uint32_t N = 0, M = 0, n_queries = 0;
    if (!read_exact(ifs, &N, 4) || !read_exact(ifs, &M, 4) || !read_exact(ifs, &n_queries, 4)) {
        std::cerr << "VERIFY_FAIL: truncated header\n";
        return 1;
    }
    if (N == 0 || M == 0 || (M % 4096u) != 0) {
        std::cerr << "VERIFY_FAIL: invalid dimensions N=" << N << " M=" << M << "\n";
        return 1;
    }

    const uint32_t W = M / 64u;
    const uint32_t W0 = W / 64u;
    const uint32_t W1 = W / 8u;

    std::vector<uint32_t> orig_id(N);
    std::vector<uint32_t> pop(N);
    std::vector<uint64_t> full_bits(static_cast<size_t>(N) * W);
    std::vector<uint64_t> f0_or(static_cast<size_t>(N) * W0);
    std::vector<uint64_t> f1_or(static_cast<size_t>(N) * W1);

    if (!read_exact(ifs, orig_id.data(), orig_id.size() * sizeof(uint32_t)) ||
        !read_exact(ifs, pop.data(), pop.size() * sizeof(uint32_t)) ||
        !read_exact(ifs, full_bits.data(), full_bits.size() * sizeof(uint64_t)) ||
        !read_exact(ifs, f0_or.data(), f0_or.size() * sizeof(uint64_t)) ||
        !read_exact(ifs, f1_or.data(), f1_or.size() * sizeof(uint64_t))) {
        std::cerr << "VERIFY_FAIL: truncated corpus payload\n";
        return 1;
    }

    // Step 1: Independently verify popcounts, F0 (f=64) OR-plane, and F1 (f=8) OR-plane soundness
    for (uint32_t r = 0; r < N; ++r) {
        const uint64_t* fb = full_bits.data() + static_cast<size_t>(r) * W;
        const uint64_t* p0 = f0_or.data() + static_cast<size_t>(r) * W0;
        const uint64_t* p1 = f1_or.data() + static_cast<size_t>(r) * W1;

        uint32_t pc = 0u;
        for (uint32_t w = 0; w < W; ++w) {
            const uint64_t x = fb[w];
            pc += static_cast<uint32_t>(std::popcount(x));

            // Check F0 bit for block j = w: MUST be 1 whenever x != 0
            const uint32_t w0 = w >> 6u;
            const uint32_t b0 = w & 63u;
            const bool f0_bit = ((p0[w0] >> b0) & 1ULL) != 0ULL;
            if (x != 0ULL && !f0_bit) {
                std::cerr << "VERIFY_FAIL: F0 plane unsound (false zero) row=" << r
                          << " word=" << w << "\n";
                return 1;
            }
            if (x == 0ULL && f0_bit) {
                std::cerr << "VERIFY_FAIL: F0 plane mismatch (spurious one) row=" << r
                          << " word=" << w << "\n";
                return 1;
            }

            // Check F1 bits for 8 bytes in word w
            const uint32_t w1 = w >> 3u;
            const uint32_t sub = (w & 7u) * 8u;
            for (uint32_t bi = 0; bi < 8u; ++bi) {
                const uint32_t byte_val = static_cast<uint32_t>((x >> (8u * bi)) & 0xffULL);
                const bool f1_bit = ((p1[w1] >> (sub + bi)) & 1ULL) != 0ULL;
                if ((byte_val != 0u) != f1_bit) {
                    std::cerr << "VERIFY_FAIL: F1 plane mismatch row=" << r
                              << " word=" << w << " byte=" << bi << "\n";
                    return 1;
                }
            }
        }
        if (pc != pop[r]) {
            std::cerr << "VERIFY_FAIL: popcount mismatch row=" << r
                      << " stored=" << pop[r] << " true=" << pc << "\n";
            return 1;
        }
    }

    // Step 2: Independently verify every certified query
    uint64_t total_verified_rows = 0;
    uint64_t total_verified_hits = 0;
    std::vector<uint64_t> q_bits(W);
    std::vector<uint8_t> tags(N);
    std::vector<uint32_t> q_w0_pop(W);
    std::vector<uint32_t> q_byte_pop(W * 8u);

    for (uint32_t qi = 0; qi < n_queries; ++qi) {
        uint8_t mode = 0;
        uint64_t num = 0, den = 0;
        if (!read_exact(ifs, &mode, 1) || !read_exact(ifs, &num, 8) || !read_exact(ifs, &den, 8) ||
            !read_exact(ifs, q_bits.data(), q_bits.size() * sizeof(uint64_t)) ||
            !read_exact(ifs, tags.data(), N)) {
            std::cerr << "VERIFY_FAIL: truncated query " << qi << "\n";
            return 1;
        }
        uint32_t hit_count = 0;
        if (!read_exact(ifs, &hit_count, 4)) {
            std::cerr << "VERIFY_FAIL: truncated hit_count on query " << qi << "\n";
            return 1;
        }
        std::vector<HitRow> claimed_hits(hit_count);
        for (uint32_t hi = 0; hi < hit_count; ++hi) {
            if (!read_exact(ifs, &claimed_hits[hi].orig_id, 4) ||
                !read_exact(ifs, &claimed_hits[hi].inter, 4) ||
                !read_exact(ifs, &claimed_hits[hi].pop_b, 4)) {
                std::cerr << "VERIFY_FAIL: truncated hit entry on query " << qi << "\n";
                return 1;
            }
        }

        uint32_t pop_q = 0u;
        for (uint32_t w = 0; w < W; ++w) {
            uint64_t x = q_bits[w];
            uint32_t wpc = static_cast<uint32_t>(std::popcount(x));
            q_w0_pop[w] = wpc;
            pop_q += wpc;
            for (uint32_t bi = 0; bi < 8u; ++bi) {
                uint32_t bv = static_cast<uint32_t>((x >> (8u * bi)) & 0xffULL);
                q_byte_pop[w * 8u + bi] = static_cast<uint32_t>(std::popcount(bv));
            }
        }

        std::vector<HitRow> verified_hits;
        verified_hits.reserve(hit_count);

        for (uint32_t r = 0; r < N; ++r) {
            const uint8_t tag = tags[r];
            const uint32_t pb = pop[r];
            const uint32_t imin = exact_imin(mode, pop_q, pb, num, den);
            total_verified_rows++;

            if (tag == 0) {  // BITBOUND
                if (!bitbound_valid_exclusion(mode, pop_q, pb, num, den)) {
                    std::cerr << "VERIFY_FAIL: invalid BITBOUND exclusion q=" << qi
                              << " row=" << r << " pop_q=" << pop_q << " pop_b=" << pb << "\n";
                    return 1;
                }
            } else if (tag == 1) {  // L0_OR64
                const uint64_t* p0 = f0_or.data() + static_cast<size_t>(r) * W0;
                uint32_t u_or = 0u;
                uint32_t miss = 0u;
                for (uint32_t w = 0; w < W; ++w) {
                    bool fb = ((p0[w >> 6u] >> (w & 63u)) & 1ULL) != 0ULL;
                    if (fb) {
                        if (q_w0_pop[w] > 0u) {
                            u_or += q_w0_pop[w];
                        } else {
                            miss += 1u;
                        }
                    }
                }
                const uint32_t u_miss = (pb > miss) ? (pb - miss) : 0u;
                const uint32_t ub = std::min(u_or, u_miss);
                if (!(ub < imin)) {
                    std::cerr << "VERIFY_FAIL: invalid L0_OR64 exclusion q=" << qi
                              << " row=" << r << " ub=" << ub << " imin=" << imin << "\n";
                    return 1;
                }
            } else if (tag == 2) {  // L1_OR8
                const uint64_t* p1 = f1_or.data() + static_cast<size_t>(r) * W1;
                uint32_t u_or = 0u;
                uint32_t miss = 0u;
                const uint32_t n_bytes = W * 8u;
                for (uint32_t j = 0; j < n_bytes; ++j) {
                    bool fb = ((p1[j >> 6u] >> (j & 63u)) & 1ULL) != 0ULL;
                    if (fb) {
                        if (q_byte_pop[j] > 0u) {
                            u_or += q_byte_pop[j];
                        } else {
                            miss += 1u;
                        }
                    }
                }
                const uint32_t u_miss = (pb > miss) ? (pb - miss) : 0u;
                const uint32_t ub = std::min(u_or, u_miss);
                if (!(ub < imin)) {
                    std::cerr << "VERIFY_FAIL: invalid L1_OR8 exclusion q=" << qi
                              << " row=" << r << " ub=" << ub << " imin=" << imin << "\n";
                    return 1;
                }
            } else if (tag == 3) {  // EXACT_REJECT
                const uint64_t* fb = full_bits.data() + static_cast<size_t>(r) * W;
                uint32_t inter = 0u;
                for (uint32_t w = 0; w < W; ++w) {
                    inter += static_cast<uint32_t>(std::popcount(q_bits[w] & fb[w]));
                }
                if (exact_meets(mode, inter, pop_q, pb, num, den)) {
                    std::cerr << "VERIFY_FAIL: EXACT_REJECT dropped a true hit q=" << qi
                              << " row=" << r << " inter=" << inter << " imin=" << imin << "\n";
                    return 1;
                }
            } else if (tag == 4) {  // EXACT_HIT
                const uint64_t* fb = full_bits.data() + static_cast<size_t>(r) * W;
                uint32_t inter = 0u;
                for (uint32_t w = 0; w < W; ++w) {
                    inter += static_cast<uint32_t>(std::popcount(q_bits[w] & fb[w]));
                }
                if (!exact_meets(mode, inter, pop_q, pb, num, den)) {
                    std::cerr << "VERIFY_FAIL: EXACT_HIT is a false positive q=" << qi
                              << " row=" << r << " inter=" << inter << " imin=" << imin << "\n";
                    return 1;
                }
                verified_hits.push_back({orig_id[r], inter, pb});
                total_verified_hits++;
            } else {
                std::cerr << "VERIFY_FAIL: unknown tag " << static_cast<int>(tag)
                          << " q=" << qi << " row=" << r << "\n";
                return 1;
            }
        }

        std::sort(verified_hits.begin(), verified_hits.end(),
                  [](const HitRow& a, const HitRow& b) { return a.orig_id < b.orig_id; });
        if (verified_hits.size() != claimed_hits.size()) {
            std::cerr << "VERIFY_FAIL: hit count mismatch q=" << qi
                      << " claimed=" << claimed_hits.size()
                      << " verified=" << verified_hits.size() << "\n";
            return 1;
        }
        for (size_t i = 0; i < verified_hits.size(); ++i) {
            if (verified_hits[i].orig_id != claimed_hits[i].orig_id ||
                verified_hits[i].inter != claimed_hits[i].inter ||
                verified_hits[i].pop_b != claimed_hits[i].pop_b) {
                std::cerr << "VERIFY_FAIL: hit table mismatch q=" << qi << " idx=" << i << "\n";
                return 1;
            }
        }
    }

    // Ensure no unexpected trailing bytes
    char extra = 0;
    if (ifs.read(&extra, 1)) {
        std::cerr << "VERIFY_FAIL: trailing bytes after end of certificate bundle\n";
        return 1;
    }

    std::cout << "{\"verifier\":\"genecert_verify\",\"pass\":true,\"queries\":" << n_queries
              << ",\"rows_verified\":" << total_verified_rows
              << ",\"hits_verified\":" << total_verified_hits << "}\n";
    return 0;
}

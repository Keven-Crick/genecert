// genecert_smoke.cpp — Deterministic ISO C++20 falsifier & mutant suite for genecert.
// Author: Keven Crick.
// Standard: C++20 stdlib only (zero external libraries). Cross-ISA deterministic over Z.
// Modes:
//   selftest <verify_bin> <scratch_dir>  : N=2048 x M=16384 exactness + edge cases + 5/5 mutants
//   smoke    <verify_bin> <scratch_dir>  : N=16384 x M=65536 W1/W2/W3/W3b/W4 K1/K2/K3 falsifier

#include "genecert.hpp"

#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using namespace genecert;
using Clock = std::chrono::steady_clock;

inline uint64_t splitmix64(uint64_t& x) noexcept {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

inline void set_bit(uint64_t* bits, uint32_t pos) noexcept {
    bits[pos >> 6u] |= (1ULL << (pos & 63u));
}

inline bool get_bit(const uint64_t* bits, uint32_t pos) noexcept {
    return ((bits[pos >> 6u] >> (pos & 63u)) & 1ULL) != 0ULL;
}

inline double elapsed_ms(Clock::time_point t0, Clock::time_point t1) noexcept {
    return static_cast<double>(
               std::chrono::duration_cast<std::chrono::nanoseconds>(t1 - t0).count()) *
           1e-6;
}

// ============================================================================
// Deterministic Phylogenetic Pangenome Corpus Generator
// ============================================================================
struct PhyloLayout {
    uint32_t M;
    uint32_t W;
    uint32_t core_start;
    uint32_t core_len;
    uint32_t genus_start;
    uint32_t genus_len;    // per genus (16 genera)
    uint32_t clade_start;
    uint32_t clade_len;    // per clade (64 clades)
    uint32_t island_start;
    uint32_t n_islands;    // 64-unitig localized accessory islands
};

static PhyloLayout make_phylo_layout(uint32_t M) {
    PhyloLayout L{};
    L.M = M;
    L.W = M / 64u;
    L.core_start = 0u;
    L.core_len = M / 128u;        // 512 at M=65536, 128 at M=16384
    L.genus_start = L.core_len;
    L.genus_len = M / 256u;       // 256 per genus * 16 = 4096 at M=65536
    L.clade_start = L.genus_start + 16u * L.genus_len;
    L.clade_len = M / 128u;       // 512 per clade * 64 = 32768 at M=65536
    L.island_start = L.clade_start + 64u * L.clade_len;
    L.n_islands = (M - L.island_start) / 64u;  // 440 at M=65536, 110 at M=16384
    return L;
}

static std::vector<uint64_t> generate_phylo_corpus(uint32_t N, uint32_t M, uint64_t seed) {
    const PhyloLayout L = make_phylo_layout(M);
    std::vector<uint64_t> raw(static_cast<size_t>(N) * L.W, 0ULL);
    uint64_t rng = seed;

    const uint32_t scale = M / 16384u;  // 1 for selftest, 4 for main smoke
    const uint32_t min_isl = 6u * scale;
    const uint32_t span_isl = 10u * scale;  // 24..63 islands at M=65536

    for (uint32_t g = 0; g < N; ++g) {
        uint64_t* row = raw.data() + static_cast<size_t>(g) * L.W;
        const uint32_t clade = g & 63u;
        const uint32_t genus = clade >> 2u;
        const uint32_t substrain = (g >> 6u) & 3u;

        // 1. Universal core (~95% presence per genome)
        for (uint32_t i = 0; i < L.core_len; ++i) {
            if ((splitmix64(rng) % 100u) < 95u) {
                set_bit(row, L.core_start + i);
            }
        }
        // 2. Genus-shared block (~85% presence)
        const uint32_t g_base = L.genus_start + genus * L.genus_len;
        for (uint32_t i = 0; i < L.genus_len; ++i) {
            if ((splitmix64(rng) % 100u) < 85u) {
                set_bit(row, g_base + i);
            }
        }
        // 3. Clade core (first half ~85%) + substrain quarter (~90%)
        const uint32_t c_base = L.clade_start + clade * L.clade_len;
        const uint32_t half = L.clade_len / 2u;
        const uint32_t quarter = half / 4u;
        for (uint32_t i = 0; i < half; ++i) {
            if ((splitmix64(rng) % 100u) < 85u) {
                set_bit(row, c_base + i);
            }
        }
        const uint32_t ss_base = c_base + half + substrain * quarter;
        for (uint32_t i = 0; i < quarter; ++i) {
            if ((splitmix64(rng) % 100u) < 90u) {
                set_bit(row, ss_base + i);
            }
        }
        // 4. Localized accessory / HGT operon islands (64-unitig blocks, ~68% bit density inside)
        const uint32_t n_pick = min_isl + static_cast<uint32_t>(splitmix64(rng) % (span_isl + 1u));
        // Clade-biased island base plus random HGT islands
        const uint32_t clade_isl_home = (clade * L.n_islands) / 64u;
        for (uint32_t k = 0; k < n_pick; ++k) {
            uint32_t isl = 0u;
            if (k < n_pick / 2u) {
                isl = (clade_isl_home + static_cast<uint32_t>(splitmix64(rng) % (L.n_islands / 8u + 1u))) % L.n_islands;
            } else {
                isl = static_cast<uint32_t>(splitmix64(rng) % L.n_islands);
            }
            const uint32_t word_idx = (L.island_start / 64u) + isl;
            uint64_t mask = splitmix64(rng) | splitmix64(rng);  // ~75% density in chosen island
            row[word_idx] |= mask;
        }
    }

    // Make genome 0 have an exact popcount divisible by 20 for clean boundary-equality tests
    {
        uint64_t* row0 = raw.data();
        uint32_t pc0 = 0u;
        for (uint32_t w = 0; w < L.W; ++w) pc0 += static_cast<uint32_t>(std::popcount(row0[w]));
        uint32_t rem = pc0 % 20u;
        if (rem != 0u) {
            uint32_t need = 20u - rem;
            for (uint32_t pos = L.island_start; pos < M && need > 0u; ++pos) {
                if (!get_bit(row0, pos)) {
                    set_bit(row0, pos);
                    --need;
                }
            }
        }
    }
    return raw;
}

static std::vector<uint64_t> generate_uniform_corpus(uint32_t N, uint32_t M, uint64_t seed) {
    const uint32_t W = M / 64u;
    std::vector<uint64_t> raw(static_cast<size_t>(N) * W, 0ULL);
    uint64_t rng = seed;
    // Density p = 0.12 -> (p_u16 < 7864 / 65536) via 4-bit / 16-bit draws per bit? Faster:
    // Exact p = 1/8 = 0.125 using AND of 3 independent random uint64 words!
    // Wait: (r1 & r2 & r3) has exact density 1/8 = 0.125 per bit, 100% uniform, ultra fast!
    // 1 - (1 - 0.125)^64 = 99.981% L0 saturation!
    for (size_t i = 0; i < raw.size(); ++i) {
        uint64_t r1 = splitmix64(rng);
        uint64_t r2 = splitmix64(rng);
        uint64_t r3 = splitmix64(rng);
        raw[i] = r1 & r2 & r3;
    }
    return raw;
}

// ============================================================================
// Exact Planted Boundary-Equality Query Constructors
// ============================================================================
static std::vector<uint64_t> build_exact_boundary_query(
    const Corpus& c, uint32_t target_row, QueryMode mode, uint64_t num, uint64_t den) {
    const uint32_t W = c.W;
    const uint32_t M = c.M;
    const uint64_t* b_bits = c.full_bits.data() + static_cast<size_t>(target_row) * W;
    const uint32_t b = c.pop[target_row];
    std::vector<uint64_t> q(W, 0ULL);

    uint32_t want_in = 0u;
    uint32_t want_out = 0u;
    if (mode == QueryMode::CONTAIN_Q_IN_B) {
        // Choose k so want_in = k * num <= b, q = k * den
        uint32_t k = std::max(1u, std::min(b / static_cast<uint32_t>(num), (M - b) / static_cast<uint32_t>(den)));
        if (k > 120u) k = 120u;
        want_in = k * static_cast<uint32_t>(num);
        want_out = k * static_cast<uint32_t>(den - num);
    } else if (mode == QueryMode::CONTAIN_B_IN_Q) {
        // Exact equality when den | (num * b); if not divisible, sets exact I_min boundary
        want_in = min_intersection(QueryMode::CONTAIN_B_IN_Q, M, b, num, den);
        want_out = std::min(M - b, b);
    } else {
        // JACCARD: pick k = ceil(b / den) + 10 so I = k*num <= b and q_out = k*den - b >= 0
        uint32_t k_min = (b + static_cast<uint32_t>(den) - 1u) / static_cast<uint32_t>(den);
        uint32_t k_max = b / static_cast<uint32_t>(num);
        uint32_t k = std::min(k_max, k_min + 10u);
        if (k < k_min) k = k_min;
        want_in = k * static_cast<uint32_t>(num);
        want_out = (k * static_cast<uint32_t>(den) >= b) ? (k * static_cast<uint32_t>(den) - b) : 0u;
        if (want_in > b) want_in = b;
        if (want_out > M - b) want_out = M - b;
    }

    uint32_t got_in = 0u, got_out = 0u;
    for (uint32_t pos = 0; pos < M && (got_in < want_in || got_out < want_out); ++pos) {
        bool in_b = get_bit(b_bits, pos);
        if (in_b && got_in < want_in) {
            set_bit(q.data(), pos);
            ++got_in;
        } else if (!in_b && got_out < want_out) {
            set_bit(q.data(), pos);
            ++got_out;
        }
    }
    return q;
}

static std::vector<uint64_t> build_bitbound_edge_query(
    const Corpus& c, uint32_t target_row, uint64_t num, uint64_t den) {
    // Construct Q such that B* is a subset of Q and |B*| == ceil(num * |Q| / den) == B_lo!
    // For CONTAIN_Q_IN_B (and JACCARD): |Q| = floor(den * b / num), with all b bits of B* set + (|Q|-b) outside.
    // Then b == ceil(num * |Q| / den) whenever num * |Q| == den * b (exact when num | (den * b)).
    const uint32_t W = c.W;
    const uint32_t M = c.M;
    const uint64_t* b_bits = c.full_bits.data() + static_cast<size_t>(target_row) * W;
    const uint32_t b = c.pop[target_row];
    std::vector<uint64_t> q(b_bits, b_bits + W);
    uint32_t target_q = static_cast<uint32_t>((static_cast<uint64_t>(b) * den) / num);
    if (target_q > M) target_q = M;
    uint32_t need_out = (target_q > b) ? (target_q - b) : 0u;
    for (uint32_t pos = 0; pos < M && need_out > 0u; ++pos) {
        if (!get_bit(b_bits, pos)) {
            set_bit(q.data(), pos);
            --need_out;
        }
    }
    return q;
}

static std::vector<uint64_t> make_mutated_genome_query(
    const Corpus& c, uint32_t base_row, uint32_t keep_pct, uint32_t noise_bits, uint64_t& rng) {
    const uint32_t W = c.W;
    const uint32_t M = c.M;
    const uint64_t* src = c.full_bits.data() + static_cast<size_t>(base_row) * W;
    std::vector<uint64_t> q(W, 0ULL);
    for (uint32_t w = 0; w < W; ++w) {
        uint64_t x = src[w];
        uint64_t out = 0ULL;
        while (x != 0ULL) {
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(x));
            if ((splitmix64(rng) % 100u) < keep_pct) {
                out |= (1ULL << tz);
            }
            x &= (x - 1ULL);
        }
        q[w] = out;
    }
    for (uint32_t i = 0; i < noise_bits; ++i) {
        uint32_t pos = static_cast<uint32_t>(splitmix64(rng) % M);
        set_bit(q.data(), pos);
    }
    return q;
}

static std::vector<uint64_t> make_metagenome_query(
    const Corpus& c, uint32_t n_species, uint64_t& rng) {
    std::vector<uint64_t> q(c.W, 0ULL);
    for (uint32_t s = 0; s < n_species; ++s) {
        uint32_t r = static_cast<uint32_t>(splitmix64(rng) % c.N);
        const uint64_t* src = c.full_bits.data() + static_cast<size_t>(r) * c.W;
        for (uint32_t w = 0; w < c.W; ++w) {
            q[w] |= src[w];
        }
    }
    return q;
}

static std::vector<uint64_t> make_rich_contig_query(
    const Corpus& c, uint32_t base_row, uint32_t target_len, uint64_t& rng) {
    const PhyloLayout L = make_phylo_layout(c.M);
    const uint64_t* src = c.full_bits.data() + static_cast<size_t>(base_row) * c.W;
    std::vector<uint64_t> q(c.W, 0ULL);
    uint32_t got = 0u;
    // Start inside clade/island region so query reflects a rich pathogenicity island / draft contig
    const uint32_t start_word = L.clade_start / 64u;
    for (uint32_t step = 0; step < c.W && got < target_len; ++step) {
        uint32_t w = (start_word + step) % c.W;
        uint64_t x = src[w];
        while (x != 0ULL && got < target_len) {
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(x));
            q[w] |= (1ULL << tz);
            ++got;
            x &= (x - 1ULL);
        }
    }
    // Add slight evolutionary divergence (5% flip)
    const uint32_t flip = target_len / 20u;
    for (uint32_t i = 0; i < flip; ++i) {
        uint32_t pos = L.island_start + static_cast<uint32_t>(splitmix64(rng) % (c.M - L.island_start));
        set_bit(q.data(), pos);
    }
    return q;
}

static std::vector<uint64_t> make_sparse_amr_query(
    const Corpus& c, uint32_t base_row, uint32_t target_len, uint64_t& rng) {
    const PhyloLayout L = make_phylo_layout(c.M);
    const uint64_t* src = c.full_bits.data() + static_cast<size_t>(base_row) * c.W;
    std::vector<uint64_t> q(c.W, 0ULL);
    uint32_t got = 0u;
    const uint32_t isl_w0 = L.island_start / 64u;
    const uint32_t isl_nw = c.W - isl_w0;
    const uint32_t offset = static_cast<uint32_t>(splitmix64(rng) % isl_nw);
    for (uint32_t step = 0; step < isl_nw && got < target_len; ++step) {
        uint32_t w = isl_w0 + ((offset + step) % isl_nw);
        uint64_t x = src[w];
        while (x != 0ULL && got < target_len) {
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(x));
            q[w] |= (1ULL << tz);
            ++got;
            x &= (x - 1ULL);
        }
    }
    return q;
}

static int invoke_verifier(const std::string& verify_bin, const std::string& bundle_path) {
    std::string cmd = "\"" + verify_bin + "\" \"" + bundle_path + "\" > /dev/null 2>&1";
    int rc = std::system(cmd.c_str());
    return rc;
}

// ============================================================================
// Mode 1: SELFTEST (N=2048 x M=16384 exactness + edge cases + 5/5 mutants)
// Runs under BOTH -O3 and ASan+UBSan
// ============================================================================
static int run_selftest(const std::string& verify_bin, const std::string& scratch_dir) {
    // 0. SHA-256 self-check against FIPS 180-4 test vector "abc"
    Sha256 h_abc;
    h_abc.update("abc", 3);
    if (h_abc.final_hex() != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad") {
        std::cerr << "SELFTEST_FAIL: SHA-256 test vector mismatch\n";
        return 1;
    }

    const uint32_t N = 2048u;
    const uint32_t M = 16384u;
    std::vector<uint64_t> raw = generate_phylo_corpus(N, M, 0x111200040001ULL);
    // Inject explicit edge-case rows into raw: row 1 = empty, row 2 = all-ones (tests 7th bit-plane q_j=64!)
    const uint32_t W = M / 64u;
    for (uint32_t w = 0; w < W; ++w) {
        raw[static_cast<size_t>(1) * W + w] = 0ULL;
        raw[static_cast<size_t>(2) * W + w] = ~0ULL;
    }
    Corpus c;
    c.build_from_raw(N, M, raw, true);

    std::vector<uint32_t> counts_buf(N, 0u);
    std::vector<uint32_t> touched_buf;
    touched_buf.reserve(N);

    // Find sorted row of orig_id == 0 (exact pop multiple of 20)
    uint32_t row_id0 = 0u;
    for (uint32_t r = 0; r < N; ++r) {
        if (c.orig_id[r] == 0u) {
            row_id0 = r;
            break;
        }
    }

    // Build edge-case + boundary test queries
    struct TestQ {
        QueryMode mode;
        uint64_t num;
        uint64_t den;
        std::vector<uint64_t> bits;
    };
    uint64_t rng = 0x5E1F7E57ULL;
    std::vector<TestQ> tqs;
    // Empty query & all-ones query (exercises q_j = 64 -> bit-plane 6!)
    tqs.push_back({QueryMode::JACCARD, 1, 2, std::vector<uint64_t>(W, 0ULL)});
    tqs.push_back({QueryMode::CONTAIN_Q_IN_B, 7, 10, std::vector<uint64_t>(W, ~0ULL)});
    tqs.push_back({QueryMode::CONTAIN_B_IN_Q, 9, 10, std::vector<uint64_t>(W, ~0ULL)});
    // Exact boundary queries for all 3 modes
    tqs.push_back({QueryMode::JACCARD, 7, 10, build_exact_boundary_query(c, row_id0, QueryMode::JACCARD, 7, 10)});
    tqs.push_back({QueryMode::CONTAIN_Q_IN_B, 4, 5, build_exact_boundary_query(c, row_id0, QueryMode::CONTAIN_Q_IN_B, 4, 5)});
    tqs.push_back({QueryMode::CONTAIN_B_IN_Q, 3, 4, build_exact_boundary_query(c, row_id0, QueryMode::CONTAIN_B_IN_Q, 3, 4)});
    tqs.push_back({QueryMode::CONTAIN_Q_IN_B, 1, 2, build_bitbound_edge_query(c, row_id0, 1, 2)});
    // Realistic queries
    tqs.push_back({QueryMode::JACCARD, 6, 10, make_mutated_genome_query(c, row_id0, 88, 60, rng)});
    tqs.push_back({QueryMode::CONTAIN_B_IN_Q, 8, 10, make_metagenome_query(c, 4, rng)});
    tqs.push_back({QueryMode::CONTAIN_Q_IN_B, 8, 10, make_rich_contig_query(c, row_id0, 500, rng)});

    uint64_t exact_mismatches = 0u;
    std::vector<CertQueryEntry> cert_entries;
    for (const auto& tq : tqs) {
        QueryPrecomp qp;
        qp.prepare(M, tq.bits.data());
        ScreenStats ref = run_oracle_scalar(c, qp, tq.mode, tq.num, tq.den);
        ScreenStats gc = run_genecert(c, qp, tq.mode, tq.num, tq.den, true);
        ScreenStats bb = run_bitbound_full(c, qp, tq.mode, tq.num, tq.den);
        ScreenStats xf = run_xorfold_bitbound(c, qp, tq.mode, tq.num, tq.den);
        ScreenStats iv = run_invlist_exact(c, qp, tq.mode, tq.num, tq.den, counts_buf, touched_buf);
        ScreenStats sl = run_sorted_list_contain(c, qp, tq.mode, tq.num, tq.den);
        if (gc.hits != ref.hits || bb.hits != ref.hits || xf.hits != ref.hits ||
            iv.hits != ref.hits || sl.hits != ref.hits) {
            exact_mismatches++;
        }
        cert_entries.push_back({tq.mode, tq.num, tq.den, tq.bits, gc.tags, gc.hits});
    }

    // Verify clean certificate bundle with hash-disjoint standalone verifier
    const std::string clean_bundle = scratch_dir + "/selftest_clean.gcert";
    write_cert_bundle(clean_bundle, c, cert_entries);
    const bool clean_verify_ok = (invoke_verifier(verify_bin, clean_bundle) == 0);

    // ------------------------------------------------------------------------
    // Five Planted Tamper Mutants (ALL 5 MUST BE CAUGHT!)
    // ------------------------------------------------------------------------
    int mutants_caught = 0;

    // M1: Broken wave-2 slate bound popcount(F0(Q) & F0(B)) drops true multi-hit-block hits
    {
        QueryPrecomp qp;
        qp.prepare(M, tqs[3].bits.data());
        ScreenStats ref = run_oracle_scalar(c, qp, tqs[3].mode, tqs[3].num, tqs[3].den);
        ScreenStats mut = run_genecert(c, qp, tqs[3].mode, tqs[3].num, tqs[3].den, true,
                                       /*mutant_broken_slate_bound=*/true);
        const std::string bpath = scratch_dir + "/mut1.gcert";
        write_cert_bundle(bpath, c, {{tqs[3].mode, tqs[3].num, tqs[3].den, tqs[3].bits, mut.tags, mut.hits}});
        const bool caught = (mut.hits != ref.hits) && (invoke_verifier(verify_bin, bpath) != 0);
        if (caught) mutants_caught++;
    }

    // M2: Dropped boundary equality (> instead of >=) drops exact boundary hit
    {
        QueryPrecomp qp;
        qp.prepare(M, tqs[4].bits.data());
        ScreenStats ref = run_oracle_scalar(c, qp, tqs[4].mode, tqs[4].num, tqs[4].den);
        ScreenStats mut = run_genecert(c, qp, tqs[4].mode, tqs[4].num, tqs[4].den, true,
                                       false, /*mutant_drop_boundary=*/true, false);
        const std::string bpath = scratch_dir + "/mut2.gcert";
        write_cert_bundle(bpath, c, {{tqs[4].mode, tqs[4].num, tqs[4].den, tqs[4].bits, mut.tags, mut.hits}});
        const bool caught = (mut.hits != ref.hits) && (invoke_verifier(verify_bin, bpath) != 0);
        if (caught) mutants_caught++;
    }

    // M3: Corrupted F0 OR-plane (1 true bit cleared) caught by standalone verifier plane soundness check
    {
        std::vector<uint64_t> bad_f0 = c.f0_or;
        size_t base = static_cast<size_t>(row_id0) * c.W0;
        bool cleared = false;
        for (uint32_t w0 = 0; w0 < c.W0 && !cleared; ++w0) {
            if (bad_f0[base + w0] != 0ULL) {
                bad_f0[base + w0] &= (bad_f0[base + w0] - 1ULL);
                cleared = true;
            }
        }
        const std::string bpath = scratch_dir + "/mut3.gcert";
        write_cert_bundle(bpath, c, {cert_entries[3]}, &bad_f0);
        const bool caught = cleared && (invoke_verifier(verify_bin, bpath) != 0);
        if (caught) mutants_caught++;
    }

    // M4: Off-by-1 tightened BitBound drops exact-b_lo hit
    {
        QueryPrecomp qp;
        qp.prepare(M, tqs[6].bits.data());
        ScreenStats ref = run_oracle_scalar(c, qp, tqs[6].mode, tqs[6].num, tqs[6].den);
        ScreenStats mut = run_genecert(c, qp, tqs[6].mode, tqs[6].num, tqs[6].den, true,
                                       false, false, /*mutant_tight_bitbound=*/true);
        const std::string bpath = scratch_dir + "/mut4.gcert";
        write_cert_bundle(bpath, c, {{tqs[6].mode, tqs[6].num, tqs[6].den, tqs[6].bits, mut.tags, mut.hits}});
        const bool caught = (mut.hits != ref.hits) && (invoke_verifier(verify_bin, bpath) != 0);
        if (caught) mutants_caught++;
    }

    // M5: Tampered certificate tag (relabelling a true EXACT_HIT as L0_OR64 excluded)
    {
        CertQueryEntry bad_entry = cert_entries[3];
        bool flipped = false;
        for (uint32_t r = 0; r < c.N; ++r) {
            if (bad_entry.tags[r] == static_cast<uint8_t>(CertTag::EXACT_HIT)) {
                bad_entry.tags[r] = static_cast<uint8_t>(CertTag::L0_OR64);
                // Also remove from claimed hits so only exclusion proof can catch it
                const uint32_t oid = c.orig_id[r];
                bad_entry.hits.erase(
                    std::remove_if(bad_entry.hits.begin(), bad_entry.hits.end(),
                                   [oid](const Hit& h) { return h.orig_id == oid; }),
                    bad_entry.hits.end());
                flipped = true;
                break;
            }
        }
        const std::string bpath = scratch_dir + "/mut5.gcert";
        write_cert_bundle(bpath, c, {bad_entry});
        const bool caught = flipped && (invoke_verifier(verify_bin, bpath) != 0);
        if (caught) mutants_caught++;
    }

    const bool pass = (exact_mismatches == 0u) && clean_verify_ok && (mutants_caught == 5);
    std::cout << "{\"mode\":\"selftest\",\"pass\":" << (pass ? "true" : "false")
              << ",\"N\":" << N << ",\"M\":" << M
              << ",\"queries_checked\":" << tqs.size()
              << ",\"exact_mismatches\":" << exact_mismatches
              << ",\"clean_verify_ok\":" << (clean_verify_ok ? "true" : "false")
              << ",\"tamper_rejected_count\":" << mutants_caught
              << ",\"tamper_total\":5"
              << ",\"corpus_digest_sha256\":\"" << c.digest_sha256() << "\"}\n";
    return pass ? 0 : 1;
}

// ============================================================================
// Mode 2: MAIN SMOKE FALSIFIER (N=16384 x M=65536 across W1, W2, W3, W3b, W4)
// ============================================================================
struct WorkloadAccum {
    std::string name;
    bool is_k2_realistic = false;
    bool is_negctrl = false;
    uint32_t n_queries = 0;
    uint64_t mismatches = 0;
    uint64_t total_hits = 0;
    uint64_t bytes_genecert = 0;
    uint64_t bytes_bitbound = 0;
    uint64_t bytes_xorfold = 0;
    uint64_t bytes_invlist = 0;
    uint64_t bytes_sorted_list = 0;
    uint64_t pruned_bitbound = 0;
    uint64_t pruned_l0 = 0;
    uint64_t pruned_l1 = 0;
    uint64_t exact_evals = 0;
    uint32_t l0_guard_skips = 0;
    uint32_t l1_guard_skips = 0;
    double diag_ms_genecert = 0.0;
    double diag_ms_bitbound = 0.0;
    double diag_ms_xorfold = 0.0;
    double diag_ms_invlist = 0.0;
    double diag_ms_sorted_list = 0.0;

    // Subset for K2 (tau >= 0.6)
    uint32_t k2_queries = 0;
    uint64_t k2_bytes_genecert = 0;
    uint64_t k2_bytes_bitbound = 0;
    uint64_t k2_bytes_xorfold = 0;
    uint64_t k2_bytes_invlist = 0;
    uint64_t k2_bytes_sorted_list = 0;
};

static void run_workload_query(
    const Corpus& c, const std::vector<uint64_t>& q_bits, QueryMode mode,
    uint64_t num, uint64_t den, bool count_in_k2, bool emit_cert,
    WorkloadAccum& acc, Sha256& cross_hash,
    std::vector<uint32_t>& counts_buf, std::vector<uint32_t>& touched_buf,
    std::vector<CertQueryEntry>& cert_out) {
    QueryPrecomp qp;
    qp.prepare(c.M, q_bits.data());

    ScreenStats ref = run_oracle_scalar(c, qp, mode, num, den);

    auto t0 = Clock::now();
    ScreenStats gc = run_genecert(c, qp, mode, num, den, emit_cert);
    auto t1 = Clock::now();
    ScreenStats bb = run_bitbound_full(c, qp, mode, num, den);
    auto t2 = Clock::now();
    ScreenStats xf = run_xorfold_bitbound(c, qp, mode, num, den);
    auto t3 = Clock::now();
    ScreenStats iv = run_invlist_exact(c, qp, mode, num, den, counts_buf, touched_buf);
    auto t4 = Clock::now();
    ScreenStats sl = run_sorted_list_contain(c, qp, mode, num, den);
    auto t5 = Clock::now();

    if (gc.hits != ref.hits || bb.hits != ref.hits || xf.hits != ref.hits ||
        iv.hits != ref.hits || sl.hits != ref.hits) {
        acc.mismatches++;
    }

    acc.n_queries++;
    acc.total_hits += ref.hits.size();
    acc.bytes_genecert += gc.bytes_touched;
    acc.bytes_bitbound += bb.bytes_touched;
    acc.bytes_xorfold += xf.bytes_touched;
    acc.bytes_invlist += iv.bytes_touched;
    acc.bytes_sorted_list += sl.bytes_touched;
    acc.pruned_bitbound += gc.pruned_bitbound;
    acc.pruned_l0 += gc.pruned_l0;
    acc.pruned_l1 += gc.pruned_l1;
    acc.exact_evals += gc.exact_evals;
    if (gc.l0_skipped_by_guard) acc.l0_guard_skips++;
    if (gc.l1_skipped_by_guard) acc.l1_guard_skips++;
    acc.diag_ms_genecert += elapsed_ms(t0, t1);
    acc.diag_ms_bitbound += elapsed_ms(t1, t2);
    acc.diag_ms_xorfold += elapsed_ms(t2, t3);
    acc.diag_ms_invlist += elapsed_ms(t3, t4);
    acc.diag_ms_sorted_list += elapsed_ms(t4, t5);

    if (count_in_k2) {
        acc.k2_queries++;
        acc.k2_bytes_genecert += gc.bytes_touched;
        acc.k2_bytes_bitbound += bb.bytes_touched;
        acc.k2_bytes_xorfold += xf.bytes_touched;
        acc.k2_bytes_invlist += iv.bytes_touched;
        acc.k2_bytes_sorted_list += sl.bytes_touched;
    }

    // Feed strictly deterministic integer results & exact bytes into cross-ISA digest
    cross_hash.update_str(acc.name);
    cross_hash.update_u32(static_cast<uint32_t>(mode));
    cross_hash.update_u64(num);
    cross_hash.update_u64(den);
    cross_hash.update_u32(qp.pop_q);
    cross_hash.update_u64(gc.bytes_touched);
    cross_hash.update_u64(bb.bytes_touched);
    cross_hash.update_u64(xf.bytes_touched);
    cross_hash.update_u64(iv.bytes_touched);
    cross_hash.update_u64(sl.bytes_touched);
    cross_hash.update_u64(gc.pruned_l0);
    cross_hash.update_u64(gc.pruned_l1);
    cross_hash.update_u64(gc.exact_evals);
    cross_hash.update_u32(static_cast<uint32_t>(gc.hits.size()));
    for (const auto& h : gc.hits) {
        cross_hash.update_u32(h.orig_id);
        cross_hash.update_u32(h.inter);
        cross_hash.update_u32(h.pop_b);
    }

    if (emit_cert) {
        cert_out.push_back({mode, num, den, q_bits, gc.tags, gc.hits});
    }
}

static void emit_workload_json(const WorkloadAccum& a, uint32_t N) {
    const uint64_t eval_gc = a.k2_queries ? a.k2_bytes_genecert : a.bytes_genecert;
    const uint64_t eval_bb = a.k2_queries ? a.k2_bytes_bitbound : a.bytes_bitbound;
    const uint64_t eval_xf = a.k2_queries ? a.k2_bytes_xorfold : a.bytes_xorfold;
    const uint64_t eval_iv = a.k2_queries ? a.k2_bytes_invlist : a.bytes_invlist;
    const uint64_t eval_sl = a.k2_queries ? a.k2_bytes_sorted_list : a.bytes_sorted_list;
    const uint64_t strongest = std::min({eval_bb, eval_xf, eval_iv, eval_sl});
    const double ratio_vs_strongest =
        eval_gc ? (static_cast<double>(strongest) / static_cast<double>(eval_gc)) : 0.0;
    const double ratio_vs_bitbound =
        eval_gc ? (static_cast<double>(eval_bb) / static_cast<double>(eval_gc)) : 0.0;
    const double ratio_vs_invlist =
        eval_gc ? (static_cast<double>(eval_iv) / static_cast<double>(eval_gc)) : 0.0;
    const double fallback_overhead_vs_bb =
        eval_bb ? (static_cast<double>(eval_gc) / static_cast<double>(eval_bb)) : 1.0;
    const uint64_t total_rows = static_cast<uint64_t>(a.n_queries) * static_cast<uint64_t>(N);
    const double exact_eval_pct =
        total_rows ? (100.0 * static_cast<double>(a.exact_evals) / static_cast<double>(total_rows)) : 0.0;

    std::cout << std::fixed << std::setprecision(4)
              << "{\"mode\":\"workload\",\"name\":\"" << a.name << "\""
              << ",\"is_k2_realistic\":" << (a.is_k2_realistic ? "true" : "false")
              << ",\"is_negctrl\":" << (a.is_negctrl ? "true" : "false")
              << ",\"n_queries\":" << a.n_queries
              << ",\"k2_queries\":" << a.k2_queries
              << ",\"mismatches\":" << a.mismatches
              << ",\"total_hits\":" << a.total_hits
              << ",\"bytes_genecert\":" << a.bytes_genecert
              << ",\"bytes_bitbound\":" << a.bytes_bitbound
              << ",\"bytes_xorfold\":" << a.bytes_xorfold
              << ",\"bytes_invlist\":" << a.bytes_invlist
              << ",\"bytes_sorted_list\":" << a.bytes_sorted_list
              << ",\"k2_bytes_genecert\":" << eval_gc
              << ",\"k2_bytes_strongest_baseline\":" << strongest
              << ",\"byte_ratio_vs_strongest\":" << ratio_vs_strongest
              << ",\"byte_ratio_vs_bitbound\":" << ratio_vs_bitbound
              << ",\"byte_ratio_vs_invlist\":" << ratio_vs_invlist
              << ",\"fallback_overhead_vs_bb\":" << fallback_overhead_vs_bb
              << ",\"pruned_bitbound\":" << a.pruned_bitbound
              << ",\"pruned_l0\":" << a.pruned_l0
              << ",\"pruned_l1\":" << a.pruned_l1
              << ",\"exact_evals\":" << a.exact_evals
              << ",\"exact_eval_pct\":" << exact_eval_pct
              << ",\"l0_guard_skips\":" << a.l0_guard_skips
              << ",\"l1_guard_skips\":" << a.l1_guard_skips
              << ",\"non_authoritative_diag_ms\":{"
              << "\"genecert\":" << a.diag_ms_genecert
              << ",\"bitbound\":" << a.diag_ms_bitbound
              << ",\"xorfold\":" << a.diag_ms_xorfold
              << ",\"invlist\":" << a.diag_ms_invlist
              << ",\"sorted_list\":" << a.diag_ms_sorted_list
              << "}}\n";
}

static int run_smoke(const std::string& verify_bin, const std::string& scratch_dir) {
    const uint32_t N = 16384u;
    const uint32_t M = 65536u;

    Sha256 corpus_hash;
    Sha256 cross_hash;

    std::vector<uint32_t> counts_buf(N, 0u);
    std::vector<uint32_t> touched_buf;
    touched_buf.reserve(N);

    uint64_t rng = 0x202612200004ULL;
    bool phylo_cert_ok = false;
    bool unif_cert_ok = false;

    WorkloadAccum w1{"W1_phylo_strain_jaccard", true, false};
    WorkloadAccum w2{"W2_metagenome_contain_b_in_q", true, false};
    WorkloadAccum w3{"W3_rich_contig_contain_q_in_b", true, false};
    WorkloadAccum w3b{"W3b_sparse_crossover", false, false};
    WorkloadAccum w4_lowtau{"W4a_phylo_lowtau_fallback", false, true};
    WorkloadAccum w4_unif{"W4b_uniform_dense_negctrl", false, true};

    // Part A: Realistic Phylogenetic Pangenome Corpus (16,384 x 65,536 = 128 MiB full matrix)
    {
        std::vector<uint64_t> raw_phylo = generate_phylo_corpus(N, M, 0x11120004A001ULL);
        Corpus c;
        c.build_from_raw(N, M, raw_phylo, true);
        raw_phylo.clear();
        raw_phylo.shrink_to_fit();
        corpus_hash.update_str(c.digest_sha256());

        uint32_t row_id0 = 0u;
        for (uint32_t r = 0; r < N; ++r) {
            if (c.orig_id[r] == 0u) {
                row_id0 = r;
                break;
            }
        }

        std::vector<CertQueryEntry> phylo_certs;

        // W1: Phylogenetic strain Jaccard J(Q, B) >= tau in {5/10, 7/10, 9/10}
        const std::pair<uint64_t, uint64_t> w1_taus[3] = {{5, 10}, {7, 10}, {9, 10}};
        for (int ti = 0; ti < 3; ++ti) {
            const bool in_k2 = (w1_taus[ti].first * 10 >= w1_taus[ti].second * 6);
            // Query 0: exact planted boundary hit
            auto qb = build_exact_boundary_query(c, row_id0, QueryMode::JACCARD, w1_taus[ti].first, w1_taus[ti].second);
            run_workload_query(c, qb, QueryMode::JACCARD, w1_taus[ti].first, w1_taus[ti].second,
                               in_k2, /*emit_cert=*/(ti == 1), w1, cross_hash, counts_buf, touched_buf, phylo_certs);
            for (int qi = 1; qi < 8; ++qi) {
                uint32_t base = static_cast<uint32_t>(splitmix64(rng) % N);
                uint32_t keep = 80u + static_cast<uint32_t>(splitmix64(rng) % 18u);
                uint32_t noise = 50u + static_cast<uint32_t>(splitmix64(rng) % 250u);
                auto q = make_mutated_genome_query(c, base, keep, noise, rng);
                run_workload_query(c, q, QueryMode::JACCARD, w1_taus[ti].first, w1_taus[ti].second,
                                   in_k2, /*emit_cert=*/(ti == 1 && qi == 1), w1, cross_hash, counts_buf, touched_buf, phylo_certs);
            }
        }

        // W2: Metagenomic genome-in-sample containment C(B, Q) >= tau in {6/10, 8/10, 19/20}
        const std::pair<uint64_t, uint64_t> w2_taus[3] = {{6, 10}, {8, 10}, {19, 20}};
        for (int ti = 0; ti < 3; ++ti) {
            auto qb = build_exact_boundary_query(c, row_id0, QueryMode::CONTAIN_B_IN_Q, w2_taus[ti].first, w2_taus[ti].second);
            run_workload_query(c, qb, QueryMode::CONTAIN_B_IN_Q, w2_taus[ti].first, w2_taus[ti].second,
                               true, /*emit_cert=*/(ti == 1), w2, cross_hash, counts_buf, touched_buf, phylo_certs);
            for (int qi = 1; qi < 8; ++qi) {
                uint32_t n_sp = 3u + static_cast<uint32_t>(splitmix64(rng) % 4u);  // 3..6 species
                auto q = make_metagenome_query(c, n_sp, rng);
                run_workload_query(c, q, QueryMode::CONTAIN_B_IN_Q, w2_taus[ti].first, w2_taus[ti].second,
                                   true, /*emit_cert=*/(ti == 1 && qi == 1), w2, cross_hash, counts_buf, touched_buf, phylo_certs);
            }
        }

        // W3: Rich contig/island query-in-genome containment C(Q, B) >= tau in {6/10, 8/10, 19/20}
        const std::pair<uint64_t, uint64_t> w3_taus[3] = {{6, 10}, {8, 10}, {19, 20}};
        for (int ti = 0; ti < 3; ++ti) {
            auto qb = build_exact_boundary_query(c, row_id0, QueryMode::CONTAIN_Q_IN_B, w3_taus[ti].first, w3_taus[ti].second);
            run_workload_query(c, qb, QueryMode::CONTAIN_Q_IN_B, w3_taus[ti].first, w3_taus[ti].second,
                               true, /*emit_cert=*/(ti == 1), w3, cross_hash, counts_buf, touched_buf, phylo_certs);
            for (int qi = 1; qi < 8; ++qi) {
                uint32_t base = static_cast<uint32_t>(splitmix64(rng) % N);
                uint32_t tlen = 1500u + static_cast<uint32_t>(splitmix64(rng) % 1500u);
                auto q = make_rich_contig_query(c, base, tlen, rng);
                run_workload_query(c, q, QueryMode::CONTAIN_Q_IN_B, w3_taus[ti].first, w3_taus[ti].second,
                                   true, /*emit_cert=*/(ti == 1 && qi == 1), w3, cross_hash, counts_buf, touched_buf, phylo_certs);
            }
        }

        // W3b: Sparse AMR-cassette crossover diagnostic (|Q| in 64..160 unitigs; inverted lists expected to win)
        for (int qi = 0; qi < 16; ++qi) {
            uint32_t base = static_cast<uint32_t>(splitmix64(rng) % N);
            uint32_t tlen = 64u + static_cast<uint32_t>(splitmix64(rng) % 97u);
            auto q = make_sparse_amr_query(c, base, tlen, rng);
            run_workload_query(c, q, QueryMode::CONTAIN_Q_IN_B, 8, 10,
                               false, false, w3b, cross_hash, counts_buf, touched_buf, phylo_certs);
        }

        // W4a: Low-threshold fallback negative control (tau = 1/10 on phylogenetic corpus)
        for (int qi = 0; qi < 8; ++qi) {
            uint32_t base = static_cast<uint32_t>(splitmix64(rng) % N);
            auto q = make_mutated_genome_query(c, base, 90, 100, rng);
            run_workload_query(c, q, QueryMode::JACCARD, 1, 10,
                               false, /*emit_cert=*/(qi == 0), w4_lowtau, cross_hash, counts_buf, touched_buf, phylo_certs);
        }

        const std::string pbundle = scratch_dir + "/smoke_phylo.gcert";
        write_cert_bundle(pbundle, c, phylo_certs);
        phylo_cert_ok = (invoke_verifier(verify_bin, pbundle) == 0);
        std::remove(pbundle.c_str());
    }

    // Part B: Uniform Dense Unclustered Negative Control (p = 0.125, 99.98% L0 saturation!)
    {
        std::vector<uint64_t> raw_unif = generate_uniform_corpus(N, M, 0x11120004B002ULL);
        Corpus cu;
        cu.build_from_raw(N, M, raw_unif, true);
        raw_unif.clear();
        raw_unif.shrink_to_fit();
        corpus_hash.update_str(cu.digest_sha256());

        std::vector<CertQueryEntry> unif_certs;
        const std::pair<uint64_t, uint64_t> u_taus[2] = {{5, 10}, {8, 10}};
        for (int ti = 0; ti < 2; ++ti) {
            auto qb = build_exact_boundary_query(cu, 0u, QueryMode::JACCARD, u_taus[ti].first, u_taus[ti].second);
            run_workload_query(cu, qb, QueryMode::JACCARD, u_taus[ti].first, u_taus[ti].second,
                               false, /*emit_cert=*/(ti == 0), w4_unif, cross_hash, counts_buf, touched_buf, unif_certs);
            for (int qi = 1; qi < 8; ++qi) {
                uint32_t base = static_cast<uint32_t>(splitmix64(rng) % N);
                auto q = make_mutated_genome_query(cu, base, 90, 200, rng);
                run_workload_query(cu, q, QueryMode::JACCARD, u_taus[ti].first, u_taus[ti].second,
                                   false, false, w4_unif, cross_hash, counts_buf, touched_buf, unif_certs);
            }
        }
        const std::string ubundle = scratch_dir + "/smoke_unif.gcert";
        write_cert_bundle(ubundle, cu, unif_certs);
        unif_cert_ok = (invoke_verifier(verify_bin, ubundle) == 0);
        std::remove(ubundle.c_str());
    }

    // Emit per-workload JSON lines
    const std::vector<WorkloadAccum> all = {w1, w2, w3, w3b, w4_lowtau, w4_unif};
    for (const auto& a : all) {
        emit_workload_json(a, N);
    }

    // Evaluate pre-registered K1 / K2 / K3 gates
    uint64_t total_mismatches = 0u;
    for (const auto& a : all) total_mismatches += a.mismatches;
    const bool k1_all_exact = (total_mismatches == 0u) && phylo_cert_ok && unif_cert_ok;

    int k2_wins = 0;
    const WorkloadAccum* realistic[3] = {&w1, &w2, &w3};
    for (int i = 0; i < 3; ++i) {
        const auto& a = *realistic[i];
        const uint64_t strongest = std::min({a.k2_bytes_bitbound, a.k2_bytes_xorfold,
                                             a.k2_bytes_invlist, a.k2_bytes_sorted_list});
        const bool beat_strongest = (a.k2_bytes_genecert > 0u) && (strongest >= 2u * a.k2_bytes_genecert);
        const bool beat_bb = (a.k2_bytes_genecert > 0u) && (a.k2_bytes_bitbound >= 5u * a.k2_bytes_genecert);
        if (beat_strongest && beat_bb) {
            k2_wins++;
        }
    }
    const bool k2_pass = (k2_wins >= 2);

    // K3: fallback safety on both negative controls (<= 1.15x bytes vs BitBound full scan)
    const bool k3_lowtau_ok = (w4_lowtau.bytes_bitbound == 0u) ||
                              (w4_lowtau.bytes_genecert * 100ULL <= w4_lowtau.bytes_bitbound * 115ULL);
    const bool k3_unif_ok = (w4_unif.bytes_bitbound == 0u) ||
                            (w4_unif.bytes_genecert * 100ULL <= w4_unif.bytes_bitbound * 115ULL);
    const bool k3_pass = k3_lowtau_ok && k3_unif_ok;

    const bool pass = k1_all_exact && k2_pass && k3_pass;
    std::cout << "{\"mode\":\"smoke_summary\""
              << ",\"pass\":" << (pass ? "true" : "false")
              << ",\"N\":" << N << ",\"M\":" << M
              << ",\"total_mismatches\":" << total_mismatches
              << ",\"phylo_cert_ok\":" << (phylo_cert_ok ? "true" : "false")
              << ",\"unif_cert_ok\":" << (unif_cert_ok ? "true" : "false")
              << ",\"k1_all_exact\":" << (k1_all_exact ? "true" : "false")
              << ",\"k2_realistic_wins\":" << k2_wins
              << ",\"k2_pass\":" << (k2_pass ? "true" : "false")
              << ",\"k3_lowtau_ok\":" << (k3_lowtau_ok ? "true" : "false")
              << ",\"k3_unif_ok\":" << (k3_unif_ok ? "true" : "false")
              << ",\"k3_pass\":" << (k3_pass ? "true" : "false")
              << ",\"corpus_digest_sha256\":\"" << corpus_hash.final_hex() << "\""
              << ",\"cross_isa_digest\":\"" << cross_hash.final_hex() << "\"}\n";
    return pass ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: genecert_smoke <selftest|smoke> <verify_bin> <scratch_dir>\n";
        return 2;
    }
    const std::string mode = argv[1];
    const std::string verify_bin = argv[2];
    const std::string scratch_dir = argv[3];
    try {
        if (mode == "selftest") {
            return run_selftest(verify_bin, scratch_dir);
        }
        if (mode == "smoke") {
            return run_smoke(verify_bin, scratch_dir);
        }
        std::cerr << "unknown mode: " << mode << "\n";
        return 2;
    } catch (const std::exception& exc) {
        std::cerr << "EXCEPTION: " << exc.what() << "\n";
        return 1;
    }
}

// Topic 27: Feller-Spitzer-Wald Descending Ladder-Epoch Renewal Law (10^6..10^24),
// Multi-Step Valuation Block-Entropy Rate (m=1..5, 25.45M Bulk Steps at 10^16), and
// Exact Zero-Sampling Compressed Reverse-Tree Universality for 3n+1, 5n+1, 5n-1, 7n+1.
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic27_ladder_entropy_revtree_runner.cpp -o /tmp/topic27_runner
// Run:
//   /tmp/topic27_runner data/topic27_ladder_entropy_revtree_raw.csv

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <string>
#include <thread>
#include <vector>

__extension__ using u128 = unsigned __int128;

namespace {

constexpr u128 U128_MAX_VAL = ~static_cast<u128>(0);
constexpr u128 U128_SAFE_3N1 = (U128_MAX_VAL - 1) / 3;

struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    uint64_t next() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    u128 next_u128_mod(u128 mod) {
        u128 hi = static_cast<u128>(next());
        u128 lo = static_cast<u128>(next());
        return ((hi << 64) | lo) % mod;
    }
};

inline int ctz128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

u128 pow10_u128(int exp) {
    u128 r = 1;
    for (int i = 0; i < exp; ++i) r *= 10;
    return r;
}

// ---------- PILLAR 1: Descending Ladder-Epoch (Record-Low) Renewal Law ----------
struct LadderScale {
    int exp10;
    int samples;
    uint64_t overflows;
    double mean_ln_n;
    double mean_K;
    double mean_Nlow, var_Nlow;
    double mean_ratio_Nlow_K;
    double mean_ladder_drop;  // E[ln(n_prev_low / n_new_low)] across all ladder epochs
    uint64_t total_ladders;
};

LadderScale run_ladder_scale(int exp10, int M) {
    const u128 base = pow10_u128(exp10);
    SplitMix64 rng(0x27272727ULL ^ (static_cast<uint64_t>(exp10) * 0x9e3779b97f4a7c15ULL));

    LadderScale res{};
    res.exp10 = exp10;
    res.samples = M;
    double sum_ln = 0.0, sum_K = 0.0, sum_Nl = 0.0, sum_Nl2 = 0.0, sum_rat = 0.0;
    double sum_drop = 0.0;
    uint64_t tot_lad = 0;

    for (int i = 0; i < M; ++i) {
        u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        double ln0 = std::log(static_cast<double>(n0));
        sum_ln += ln0;

        u128 n = n0;
        u128 cur_min = n0;
        double cur_min_ln = ln0;
        int K = 0, n_low = 0;

        while (n != 1) {
            if (n > U128_SAFE_3N1) {
                res.overflows++;
                break;
            }
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
            ++K;
            if (n < cur_min) {
                double new_ln = std::log(static_cast<double>(n));
                sum_drop += (cur_min_ln - new_ln);
                cur_min = n;
                cur_min_ln = new_ln;
                ++n_low;
                ++tot_lad;
            }
        }
        sum_K += K;
        sum_Nl += n_low;
        sum_Nl2 += static_cast<double>(n_low) * n_low;
        sum_rat += (K > 0) ? (static_cast<double>(n_low) / K) : 0.0;
    }
    res.mean_ln_n = sum_ln / M;
    res.mean_K = sum_K / M;
    res.mean_Nlow = sum_Nl / M;
    res.var_Nlow = sum_Nl2 / M - res.mean_Nlow * res.mean_Nlow;
    res.mean_ratio_Nlow_K = sum_rat / M;
    res.mean_ladder_drop = sum_drop / tot_lad;
    res.total_ladders = tot_lad;
    return res;
}

// ---------- PILLAR 2: Multi-Step Valuation Block-Entropy Rate (m=1..5) ----------
struct BlockEntropyOut {
    std::string mode;
    std::array<uint64_t, 5> total_blocks{};  // m=1..5
    std::vector<uint64_t> c1, c2, c3, c4, c5;  // 4, 16, 64, 256, 1024
    BlockEntropyOut(std::string md)
        : mode(std::move(md)), c1(4, 0), c2(16, 0), c3(64, 0), c4(256, 0), c5(1024, 0) {}
};

std::tuple<BlockEntropyOut, BlockEntropyOut, BlockEntropyOut> run_pillar2_entropy() {
    BlockEntropyOut fixed40("FIXED40"), bulk("BULK"), full("FULL");
    const uint64_t M_orbits = 300000;
    const uint64_t N_base = 10000000000000000ULL;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x28282828ULL);

    auto push_sym = [](BlockEntropyOut& out, uint32_t& win, int& len, uint32_t sym) {
        win = ((win << 2) | sym) & 0x3FFU;
        ++len;
        out.c1[win & 0x3U]++; out.total_blocks[0]++;
        if (len >= 2) { out.c2[win & 0xFU]++; out.total_blocks[1]++; }
        if (len >= 3) { out.c3[win & 0x3FU]++; out.total_blocks[2]++; }
        if (len >= 4) { out.c4[win & 0xFFU]++; out.total_blocks[3]++; }
        if (len >= 5) { out.c5[win & 0x3FFU]++; out.total_blocks[4]++; }
    };

    for (uint64_t i = 0; i < M_orbits; ++i) {
        u128 n = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        uint32_t wx = 0, wb = 0, wf = 0;
        int lx = 0, lb = 0, lf = 0;
        int step = 0;
        bool in_bulk = true;
        while (n != 1) {
            if (in_bulk && n < BULK_CUT) in_bulk = false;
            u128 q = 3 * n + 1;
            int v = ctz128(q);
            n = q >> v;
            ++step;
            uint32_t sym = static_cast<uint32_t>(std::min(v, 4) - 1);  // 0, 1, 2, 3
            if (step <= 40) push_sym(fixed40, wx, lx, sym);
            if (in_bulk) push_sym(bulk, wb, lb, sym);
            push_sym(full, wf, lf, sym);
        }
    }
    return {fixed40, bulk, full};
}

// ---------- PILLAR 3: Exact Zero-Sampling Compressed Reverse Trees (3n+1, 5n+1, 5n-1, 7n+1) ----------
struct RevTreeRow {
    std::string name;
    int a;
    int b_sign;  // +1 or -1
    int depth;
    uint64_t count;
    double mean_ln;
    double var_ln;
};

void run_revtree(const std::string& name, int a, int b_sign, const std::vector<uint64_t>& cycle_nodes,
                 int max_depth, std::vector<RevTreeRow>& out_rows) {
    std::set<uint64_t> cyc_set(cycle_nodes.begin(), cycle_nodes.end());
    // Depth 0 = cycle nodes; depth 1 = external preimages of cycle nodes not in cycle
    std::vector<u128> cur, nxt;
    cur.reserve(1 << 20);
    nxt.reserve(1 << 20);
    for (uint64_t c : cycle_nodes) cur.push_back(static_cast<u128>(c));

    auto record_depth = [&](int d, const std::vector<u128>& nodes) {
        double s = 0.0, s2 = 0.0;
        for (u128 x : nodes) {
            double lx = std::log(static_cast<double>(x));
            s += lx;
            s2 += lx * lx;
        }
        double n_d = static_cast<double>(nodes.size());
        double mu = s / n_d;
        double var = s2 / n_d - mu * mu;
        out_rows.push_back({name, a, b_sign, d, static_cast<uint64_t>(nodes.size()), mu, var});
    };

    record_depth(0, cur);
    for (int d = 1; d <= max_depth; ++d) {
        nxt.clear();
        for (u128 m : cur) {
            // Even preimage: 2*m
            u128 ev = m << 1;
            if (d > 1 || ev > 1000 || cyc_set.find(static_cast<uint64_t>(ev)) == cyc_set.end()) {
                nxt.push_back(ev);
            }
            // Odd preimage: (2*m - b_sign) / a, must be positive odd integer
            u128 num = (b_sign == 1) ? ((m << 1) - 1) : ((m << 1) + 1);
            if ((num % static_cast<u128>(a)) == 0) {
                u128 od = num / static_cast<u128>(a);
                if (od > 0 && (od & 1) == 1) {
                    if (d > 1 || od > 1000 || cyc_set.find(static_cast<uint64_t>(od)) == cyc_set.end()) {
                        nxt.push_back(od);
                    }
                }
            }
        }
        cur.swap(nxt);
        record_depth(d, cur);
        if (cur.size() > 8000000ULL) break;  // safety cap (~8M nodes/level)
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic27_ladder_entropy_revtree_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    // Pillar 1: 8 scales in parallel
    const std::vector<int> exps = {6, 8, 10, 12, 15, 18, 21, 24};
    std::vector<LadderScale> p1(exps.size());
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < exps.size(); idx += n_threads) {
                    p1[idx] = run_ladder_scale(exps[idx], 200000);
                }
            });
        }
        for (auto& w : ws) w.join();
    }

    // Pillar 2: Multi-step valuation block entropy
    auto [ent_fixed, ent_bulk, ent_full] = run_pillar2_entropy();

    // Pillar 3: Exact zero-sampling compressed reverse trees
    std::vector<RevTreeRow> rev_rows;
    run_revtree("3n+1", 3, +1, {1, 2}, 48, rev_rows);
    run_revtree("5n+1", 5, +1, {1, 3, 8, 4, 2}, 70, rev_rows);
    run_revtree("5n-1", 5, -1, {1, 2}, 74, rev_rows);
    run_revtree("7n+1", 7, +1, {1, 4, 2}, 96, rev_rows);

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6,v7,v8\n";

    for (const auto& s : p1) {
        out << "LADDER," << s.exp10 << "," << s.samples << ","
            << s.overflows << "," << s.mean_ln_n << ","
            << s.mean_K << "," << s.mean_Nlow << "," << s.var_Nlow << ","
            << s.mean_ratio_Nlow_K << "," << s.mean_ladder_drop << ","
            << s.total_ladders << "\n";
    }

    auto dump_ent = [&](const BlockEntropyOut& e) {
        auto write_vec = [&](int m, const std::vector<uint64_t>& vec) {
            // Compute exact empirical Shannon entropy H_m, Miller-Madow bias, and Pearson chi2 vs i.i.d. (1/2, 1/4, 1/8, 1/8)
            const double p_sym[4] = {0.5, 0.25, 0.125, 0.125};
            const double N = static_cast<double>(e.total_blocks[m - 1]);
            double H = 0.0, chi2 = 0.0;
            int nonzero = 0;
            const size_t K_bins = vec.size();
            for (size_t idx = 0; idx < K_bins; ++idx) {
                double p_th = 1.0;
                size_t tmp = idx;
                for (int j = 0; j < m; ++j) {
                    p_th *= p_sym[tmp & 3U];
                    tmp >>= 2;
                }
                double obs = static_cast<double>(vec[idx]);
                double exp_c = N * p_th;
                chi2 += (obs - exp_c) * (obs - exp_c) / exp_c;
                if (vec[idx] > 0) {
                    ++nonzero;
                    double p_emp = obs / N;
                    H -= p_emp * std::log2(p_emp);
                }
            }
            double H_mm = H + static_cast<double>(nonzero - 1) / (2.0 * N * std::log(2.0));
            out << "BLOCK_ENT," << e.mode << "," << m << ","
                << e.total_blocks[m - 1] << "," << K_bins << ","
                << H << "," << H_mm << "," << (H_mm / m) << ","
                << chi2 << "," << (K_bins - 1) << ",0\n";
        };
        write_vec(1, e.c1);
        write_vec(2, e.c2);
        write_vec(3, e.c3);
        write_vec(4, e.c4);
        write_vec(5, e.c5);
    };
    dump_ent(ent_fixed);
    dump_ent(ent_bulk);
    dump_ent(ent_full);

    for (const auto& r : rev_rows) {
        out << "REVTREE," << r.name << "," << r.depth << ","
            << r.a << "," << r.b_sign << "," << r.count << ","
            << r.mean_ln << "," << r.var_ln << ",0,0,0\n";
    }

    std::cout << "Topic 27 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

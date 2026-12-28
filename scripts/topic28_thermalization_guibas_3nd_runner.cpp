// Topic 28: Binary Hamming-Density Thermalization Asymmetry (64-bit Sparse vs Dense),
// Guibas-Odlyzko Waiting Times & Penney's Non-Transitive Game at 10^24, and
// Exact Zero-Sampling 3n+d Coprime-Cycle Compressed Reverse Trees (d=1,5,7,11,13).
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic28_thermalization_guibas_3nd_runner.cpp -o /tmp/topic28_runner
// Run:
//   /tmp/topic28_runner data/topic28_thermalization_guibas_3nd_raw.csv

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

inline int popcount128(u128 x) {
    return __builtin_popcountll(static_cast<uint64_t>(x)) +
           __builtin_popcountll(static_cast<uint64_t>(x >> 64));
}

inline int bitlen128(u128 x) {
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    if (hi != 0) return 128 - __builtin_clzll(hi);
    uint64_t lo = static_cast<uint64_t>(x);
    return (lo != 0) ? (64 - __builtin_clzll(lo)) : 0;
}

u128 pow10_u128(int exp) {
    u128 r = 1;
    for (int i = 0; i < exp; ++i) r *= 10;
    return r;
}

// ---------- PILLAR 1: Binary Hamming-Density Thermalization (L = 64 bits) ----------
struct ThermRow {
    std::string ens;
    int step;
    uint64_t alive;
    double mean_rho_int;
    double mean_bitlen;
};

std::vector<ThermRow> run_pillar1_thermalization() {
    const int M = 100000;
    const int MAX_J = 45;
    std::vector<ThermRow> rows;

    auto run_ens = [&](const std::string& name, int mode) {
        SplitMix64 rng(0x28010000ULL ^ static_cast<uint64_t>(mode * 10007));
        std::vector<uint64_t> alive(MAX_J + 1, 0);
        std::vector<double> sum_rho(MAX_J + 1, 0.0);
        std::vector<double> sum_bl(MAX_J + 1, 0.0);

        for (int i = 0; i < M; ++i) {
            uint64_t n0 = (1ULL << 63) | 1ULL;
            if (mode == 0) {
                // Sparse: 2 random interior 1-bits -> popcount = 4 (rho_int = 2/62 = 0.03226)
                int b1 = 1 + static_cast<int>(rng.next() % 62);
                int b2 = 1 + static_cast<int>(rng.next() % 62);
                while (b2 == b1) b2 = 1 + static_cast<int>(rng.next() % 62);
                n0 |= (1ULL << b1) | (1ULL << b2);
            } else if (mode == 1) {
                // Uniform 64-bit odd
                n0 = rng.next() | (1ULL << 63) | 1ULL;
            } else {
                // Dense: all 1s except 2 random interior 0-bits -> popcount = 62 (rho_int = 60/62 = 0.96774)
                n0 = ~0ULL;
                int b1 = 1 + static_cast<int>(rng.next() % 62);
                int b2 = 1 + static_cast<int>(rng.next() % 62);
                while (b2 == b1) b2 = 1 + static_cast<int>(rng.next() % 62);
                n0 &= ~(1ULL << b1);
                n0 &= ~(1ULL << b2);
            }

            u128 n = static_cast<u128>(n0);
            for (int j = 0; j <= MAX_J; ++j) {
                int bl = bitlen128(n);
                if (bl <= 4) break;
                int pc = popcount128(n);
                double rho_int = static_cast<double>(pc - 2) / static_cast<double>(bl - 2);
                alive[j]++;
                sum_rho[j] += rho_int;
                sum_bl[j] += bl;
                if (n == 1) break;
                u128 q = 3 * n + 1;
                n = q >> ctz128(q);
            }
        }
        for (int j = 0; j <= MAX_J; ++j) {
            rows.push_back({
                name, j, alive[j],
                (alive[j] > 0) ? (sum_rho[j] / alive[j]) : 0.0,
                (alive[j] > 0) ? (sum_bl[j] / alive[j]) : 0.0
            });
        }
    };

    run_ens("SPARSE", 0);
    run_ens("UNIFORM", 1);
    run_ens("DENSE", 2);
    return rows;
}

// ---------- PILLAR 2: Guibas-Odlyzko Waiting Times & Penney's Game at 10^24 ----------
struct GuibasOut {
    uint64_t orbits = 0;
    uint64_t overflows = 0;
    // 4 patterns: HHHH(15), HTHT(10), HTTH(9), HHHT(14)
    std::array<uint64_t, 4> hit_cnt{};
    std::array<double, 4> sum_wait{};
    std::array<double, 4> sum_wait2{};
    // Penney 4 legs: (THH=3 vs HHT=6), (HHT=6 vs HTT=4), (HTT=4 vs TTH=1), (TTH=1 vs THH=3)
    std::array<uint64_t, 4> penney_decided{};
    std::array<uint64_t, 4> penney_wins{};
};

GuibasOut run_pillar2_guibas() {
    const uint64_t M_tot = 500000;
    const u128 base = pow10_u128(24);
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    std::vector<GuibasOut> partial(n_threads);

    const std::array<uint32_t, 4> pat4 = {0b1111U, 0b1010U, 0b1001U, 0b1110U};
    const std::array<std::pair<uint32_t, uint32_t>, 4> penney = {{
        {0b011U, 0b110U},  // THH vs HHT (3/4)
        {0b110U, 0b100U},  // HHT vs HTT (2/3)
        {0b100U, 0b001U},  // HTT vs TTH (2/3)
        {0b001U, 0b011U}   // TTH vs THH (2/3)
    }};

    std::vector<std::thread> ws;
    for (int tid = 0; tid < n_threads; ++tid) {
        ws.emplace_back([&, tid]() {
            auto& out = partial[tid];
            SplitMix64 rng(0x28020000ULL ^ (static_cast<uint64_t>(tid) * 0x9e3779b97f4a7c15ULL));
            uint64_t count = M_tot / n_threads + (tid < static_cast<int>(M_tot % n_threads) ? 1 : 0);
            for (uint64_t i = 0; i < count; ++i) {
                u128 n = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
                out.orbits++;
                uint32_t win = 0;
                int step = 0;
                std::array<int, 4> first4 = {0, 0, 0, 0};
                std::array<int, 4> p_done = {0, 0, 0, 0};
                int rem_track = 8;

                while (n != 1 && rem_track > 0) {
                    if (n > U128_SAFE_3N1) {
                        out.overflows++;
                        break;
                    }
                    u128 q = 3 * n + 1;
                    int v = ctz128(q);
                    n = q >> v;
                    ++step;
                    uint32_t bit = (v == 1) ? 1U : 0U;  // H = (v==1), T = (v>=2)
                    win = ((win << 1) | bit) & 0xFU;

                    if (step >= 3) {
                        uint32_t w3 = win & 0x7U;
                        for (int p = 0; p < 4; ++p) {
                            if (!p_done[p]) {
                                if (w3 == penney[p].first) {
                                    p_done[p] = 1;
                                    out.penney_decided[p]++;
                                    out.penney_wins[p]++;
                                    --rem_track;
                                } else if (w3 == penney[p].second) {
                                    p_done[p] = 1;
                                    out.penney_decided[p]++;
                                    --rem_track;
                                }
                            }
                        }
                    }
                    if (step >= 4) {
                        for (int k = 0; k < 4; ++k) {
                            if (first4[k] == 0 && win == pat4[k]) {
                                first4[k] = step;
                                out.hit_cnt[k]++;
                                out.sum_wait[k] += step;
                                out.sum_wait2[k] += static_cast<double>(step) * step;
                                --rem_track;
                            }
                        }
                    }
                }
            }
        });
    }
    for (auto& w : ws) w.join();

    GuibasOut tot{};
    for (const auto& p : partial) {
        tot.orbits += p.orbits;
        tot.overflows += p.overflows;
        for (int k = 0; k < 4; ++k) {
            tot.hit_cnt[k] += p.hit_cnt[k];
            tot.sum_wait[k] += p.sum_wait[k];
            tot.sum_wait2[k] += p.sum_wait2[k];
            tot.penney_decided[k] += p.penney_decided[k];
            tot.penney_wins[k] += p.penney_wins[k];
        }
    }
    return tot;
}

// ---------- PILLAR 3: Exact Zero-Sampling 3n+d Coprime-Cycle Compressed Reverse Trees ----------
struct Rev3ndRow {
    int d_shift;
    int cyc_len;
    int depth;
    uint64_t count;
    double mean_ln;
    double var_ln;
};

void run_rev3nd(int d_shift, const std::vector<uint64_t>& cycle_nodes, int max_depth,
                std::vector<Rev3ndRow>& out_rows) {
    std::set<uint64_t> cyc_set(cycle_nodes.begin(), cycle_nodes.end());
    std::vector<u128> cur, nxt;
    cur.reserve(1 << 20);
    nxt.reserve(1 << 20);
    for (uint64_t c : cycle_nodes) cur.push_back(static_cast<u128>(c));

    auto rec = [&](int dep, const std::vector<u128>& nodes) {
        double s = 0.0, s2 = 0.0;
        for (u128 x : nodes) {
            double lx = std::log(static_cast<double>(x));
            s += lx;
            s2 += lx * lx;
        }
        double nd = static_cast<double>(nodes.size());
        double mu = s / nd;
        out_rows.push_back({d_shift, static_cast<int>(cycle_nodes.size()), dep,
                            static_cast<uint64_t>(nodes.size()), mu, s2 / nd - mu * mu});
    };

    rec(0, cur);
    for (int dep = 1; dep <= max_depth; ++dep) {
        nxt.clear();
        for (u128 m : cur) {
            u128 ev = m << 1;
            if (dep > 1 || ev > 1000 || cyc_set.find(static_cast<uint64_t>(ev)) == cyc_set.end()) {
                nxt.push_back(ev);
            }
            if ((m << 1) > static_cast<u128>(d_shift)) {
                u128 num = (m << 1) - static_cast<u128>(d_shift);
                if ((num % 3) == 0) {
                    u128 od = num / 3;
                    if (od > 0 && (od & 1) == 1) {
                        if (dep > 1 || od > 1000 || cyc_set.find(static_cast<uint64_t>(od)) == cyc_set.end()) {
                            nxt.push_back(od);
                        }
                    }
                }
            }
        }
        cur.swap(nxt);
        rec(dep, cur);
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic28_thermalization_guibas_3nd_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    auto p1 = run_pillar1_thermalization();
    auto p2 = run_pillar2_guibas();
    std::vector<Rev3ndRow> p3;
    run_rev3nd(1, {1, 2}, 44, p3);
    run_rev3nd(5, {1, 4, 2}, 44, p3);
    run_rev3nd(7, {5, 11, 20, 10}, 44, p3);
    run_rev3nd(11, {1, 7, 16, 8, 4, 2}, 44, p3);
    run_rev3nd(13, {1, 8, 4, 2}, 44, p3);

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6\n";

    for (const auto& r : p1) {
        out << "THERM," << r.ens << "," << r.step << ","
            << r.alive << "," << r.mean_rho_int << "," << r.mean_bitlen << ",0,0,0\n";
    }

    const std::array<std::string, 4> pnames = {"HHHH", "HTHT", "HTTH", "HHHT"};
    const std::array<double, 4> p_exact = {30.0, 20.0, 18.0, 16.0};
    for (int k = 0; k < 4; ++k) {
        double mu = p2.sum_wait[k] / p2.hit_cnt[k];
        double var = p2.sum_wait2[k] / p2.hit_cnt[k] - mu * mu;
        out << "GUIBAS," << pnames[k] << "," << p2.orbits << ","
            << p2.overflows << "," << p2.hit_cnt[k] << ","
            << mu << "," << var << "," << p_exact[k] << ",0\n";
    }

    const std::array<std::string, 4> legs = {"THH_vs_HHT", "HHT_vs_HTT", "HTT_vs_TTH", "TTH_vs_THH"};
    const std::array<double, 4> l_exact = {0.75, 2.0 / 3.0, 0.75, 2.0 / 3.0};
    for (int p = 0; p < 4; ++p) {
        double wr = static_cast<double>(p2.penney_wins[p]) / p2.penney_decided[p];
        out << "PENNEY," << legs[p] << "," << p2.penney_decided[p] << ","
            << p2.penney_wins[p] << "," << wr << "," << l_exact[p] << ",0,0,0\n";
    }

    for (const auto& r : p3) {
        out << "REV3ND," << r.d_shift << "," << r.depth << ","
            << r.cyc_len << "," << r.count << "," << r.mean_ln << "," << r.var_ln << ",0,0\n";
    }

    std::cout << "Topic 28 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

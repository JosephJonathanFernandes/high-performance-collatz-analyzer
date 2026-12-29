// Topic 29: Exact Glide Undershoot Memoryless Tail (10^24), Quadratic-Reciprocity
// Legendre-Symbol Autocorrelation Law (25.45M Bulk Steps at 10^16), and Exact 128-Bit
// Structured Families (2^k - 1, 2^k + 1, 3^k for k = 2..75).
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic29_undershoot_legendre_families_runner.cpp -o /tmp/topic29_runner
// Run:
//   /tmp/topic29_runner data/topic29_undershoot_legendre_families_raw.csv

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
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

// ---------- PILLAR 1: Exact Glide Undershoot H_- = ln(n0 / n_{tau_glide}) at 10^24 ----------
struct UndershootOut {
    uint64_t samples = 0;
    uint64_t overflows = 0;
    double sum_h = 0.0, sum_h2 = 0.0, sum_h3 = 0.0;
    // Survival counts P(H_- > k * ln 2) for k = 0..12
    std::array<uint64_t, 13> surv_ln2{};
    // Histogram in units of 0.1 * ln 2 over [0, 6 * ln 2) -> 60 bins
    std::array<uint64_t, 60> hist{};
};

UndershootOut run_pillar1_undershoot() {
    const uint64_t M_tot = 1000000;
    const u128 base = pow10_u128(24);
    const double inv_ln2 = 1.0 / std::log(2.0);
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    std::vector<UndershootOut> partial(n_threads);

    std::vector<std::thread> ws;
    for (int tid = 0; tid < n_threads; ++tid) {
        ws.emplace_back([&, tid]() {
            auto& out = partial[tid];
            SplitMix64 rng(0x29010000ULL ^ (static_cast<uint64_t>(tid) * 0x9e3779b97f4a7c15ULL));
            uint64_t cnt = M_tot / n_threads + (tid < static_cast<int>(M_tot % n_threads) ? 1 : 0);
            for (uint64_t i = 0; i < cnt; ++i) {
                u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
                u128 n = n0;
                while (n >= n0) {
                    if (n > U128_SAFE_3N1) {
                        out.overflows++;
                        break;
                    }
                    u128 q = 3 * n + 1;
                    n = q >> ctz128(q);
                }
                if (n < n0) {
                    double h = std::log(static_cast<double>(n0) / static_cast<double>(n));
                    double h_bits = h * inv_ln2;
                    out.samples++;
                    out.sum_h += h;
                    out.sum_h2 += h * h;
                    out.sum_h3 += h * h * h;
                    for (int k = 0; k <= 12; ++k) {
                        if (h_bits > static_cast<double>(k)) out.surv_ln2[k]++;
                    }
                    int b = static_cast<int>(std::floor(h_bits * 10.0));
                    if (b >= 0 && b < 60) out.hist[b]++;
                }
            }
        });
    }
    for (auto& w : ws) w.join();

    UndershootOut tot{};
    for (const auto& p : partial) {
        tot.samples += p.samples;
        tot.overflows += p.overflows;
        tot.sum_h += p.sum_h;
        tot.sum_h2 += p.sum_h2;
        tot.sum_h3 += p.sum_h3;
        for (int k = 0; k <= 12; ++k) tot.surv_ln2[k] += p.surv_ln2[k];
        for (int b = 0; b < 60; ++b) tot.hist[b] += p.hist[b];
    }
    return tot;
}

// ---------- PILLAR 2: Quadratic-Reciprocity Legendre-Symbol Autocorrelation (10^16 Bulk) ----------
struct LegendreRow {
    int p;
    uint64_t pairs = 0;
    int64_t sum_chi = 0;
    int64_t sum_prod1 = 0;  // chi(n_j) * chi(n_{j+1})
    int64_t sum_prod2 = 0;  // chi(n_j) * chi(n_{j+2})
    uint64_t pairs2 = 0;
};

std::vector<LegendreRow> run_pillar2_legendre() {
    const std::array<int, 9> primes = {5, 7, 11, 13, 17, 19, 23, 29, 31};
    // Precompute Legendre symbol lookup tables chi_p[r] in {-1, 0, +1}
    std::array<std::array<int8_t, 32>, 9> chi_lut{};
    for (size_t pi = 0; pi < 9; ++pi) {
        int p = primes[pi];
        chi_lut[pi].fill(-1);
        chi_lut[pi][0] = 0;
        for (int x = 1; x < p; ++x) {
            chi_lut[pi][(x * x) % p] = 1;
        }
    }

    std::vector<LegendreRow> rows(9);
    for (size_t pi = 0; pi < 9; ++pi) rows[pi].p = primes[pi];

    const uint64_t M_orbits = 300000;
    const uint64_t N_base = 10000000000000000ULL;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x29020000ULL);

    for (uint64_t i = 0; i < M_orbits; ++i) {
        u128 n = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        std::array<int8_t, 9> prev1{}, prev2{};
        int step = 0;
        while (n >= BULK_CUT) {
            for (size_t pi = 0; pi < 9; ++pi) {
                int p = primes[pi];
                int8_t c = chi_lut[pi][static_cast<int>(n % static_cast<u128>(p))];
                rows[pi].sum_chi += c;
                if (step >= 1) {
                    rows[pi].pairs++;
                    rows[pi].sum_prod1 += static_cast<int64_t>(prev1[pi]) * c;
                }
                if (step >= 2) {
                    rows[pi].pairs2++;
                    rows[pi].sum_prod2 += static_cast<int64_t>(prev2[pi]) * c;
                }
                prev2[pi] = prev1[pi];
                prev1[pi] = c;
            }
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
            ++step;
        }
    }
    return rows;
}

// ---------- PILLAR 3: Exact 128-Bit Structured Families (2^k - 1, 2^k + 1, 3^k) ----------
struct FamilyRow {
    int k;
    int K_mersenne;
    int K_fermat;
    int K_pow3;
    int ovf_m, ovf_f, ovf_3;
};

std::vector<FamilyRow> run_pillar3_families() {
    auto eval_K = [](u128 n, int& ovf) -> int {
        int K = 0;
        ovf = 0;
        while (n != 1) {
            if (n > U128_SAFE_3N1) {
                ovf = 1;
                return K;
            }
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
            ++K;
        }
        return K;
    };

    std::vector<FamilyRow> rows;
    u128 p3 = 3;
    for (int k = 2; k <= 75; ++k) {
        p3 *= 3;
        u128 mers = (static_cast<u128>(1) << k) - 1;
        u128 ferm = (static_cast<u128>(1) << k) + 1;
        int om = 0, of = 0, o3 = 0;
        int km = eval_K(mers, om);
        int kf = eval_K(ferm, of);
        int k3 = eval_K(p3, o3);
        rows.push_back({k, km, kf, k3, om, of, o3});
    }
    return rows;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic29_undershoot_legendre_families_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    auto p1 = run_pillar1_undershoot();
    auto p2 = run_pillar2_legendre();
    auto p3 = run_pillar3_families();

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6\n";

    double mu_h = p1.sum_h / p1.samples;
    double var_h = p1.sum_h2 / p1.samples - mu_h * mu_h;
    double m3_h = p1.sum_h3 / p1.samples - 3.0 * mu_h * var_h - mu_h * mu_h * mu_h;
    double sk_h = m3_h / std::pow(var_h, 1.5);
    out << "UNDERSHOOT_STAT,24," << p1.samples << ","
        << p1.overflows << "," << mu_h << "," << var_h << "," << sk_h << ",0,0\n";
    for (int k = 0; k <= 12; ++k) {
        out << "UNDERSHOOT_SURV," << k << "," << p1.surv_ln2[k] << ","
            << (static_cast<double>(p1.surv_ln2[k]) / p1.samples) << ",0,0,0,0,0\n";
    }
    for (int b = 0; b < 60; ++b) {
        out << "UNDERSHOOT_HIST," << b << "," << p1.hist[b] << ","
            << ((b + 0.5) * 0.1) << "," << (static_cast<double>(p1.hist[b]) / (p1.samples * 0.1)) << ",0,0,0,0\n";
    }

    for (const auto& r : p2) {
        double r1 = static_cast<double>(r.sum_prod1) / r.pairs;
        double r2 = static_cast<double>(r.sum_prod2) / r.pairs2;
        double mean_c = static_cast<double>(r.sum_chi) / (r.pairs + 300000);
        out << "LEGENDRE," << r.p << "," << r.pairs << ","
            << r1 << "," << r2 << "," << mean_c << ",0,0,0\n";
    }

    for (const auto& r : p3) {
        out << "FAMILY," << r.k << ",0,"
            << r.K_mersenne << "," << r.K_fermat << "," << r.K_pow3 << ","
            << r.ovf_m << "," << r.ovf_f << "," << r.ovf_3 << "\n";
    }

    std::cout << "Topic 29 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

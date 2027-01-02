// Topic 40: Step-Drift Variance 2(ln 2)^2 (10^12->10^24), Carry-Chain Length (10^24), and 3n-1 Peak Tail (10^16)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic40_variance_carry_3nm1_runner.cpp -o /tmp/topic40_runner
// Run:     /tmp/topic40_runner > data/topic40_variance_carry_3nm1_raw.csv

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <thread>
#include <vector>

using u64 = uint64_t;
using u128 = unsigned __int128;

namespace {

inline u64 splitmix64(u64& x) {
    u64 z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

inline int ctz128(u128 x) {
    u64 lo = static_cast<u64>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    u64 hi = static_cast<u64>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

constexpr u128 MAX_SAFE_3N1 = (std::numeric_limits<u128>::max() - 1) / 3;

u128 pow10_u128(int exp) {
    u128 r = 1;
    for (int i = 0; i < exp; ++i) r *= 10;
    return r;
}

u128 sample_odd_in_decade(u64& rng, int exp) {
    u128 lo = pow10_u128(exp);
    u128 hi = lo * 10;
    u128 span = hi - lo;
    u128 r = (static_cast<u128>(splitmix64(rng)) << 64) | splitmix64(rng);
    u128 n = lo + (r % span);
    n |= 1;
    return n;
}

// Pillar 1: Step-Drift Variance Var(X_t) in bulk (n > 10^6) across 10^12, 10^18, 10^24
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const double LN2 = std::log(2.0);
    const double LN3 = std::log(3.0);
    const double THEO_VAR = 2.0 * LN2 * LN2;

    for (int exp : {12, 18, 24}) {
        struct TData {
            double sx = 0.0, sx2 = 0.0;
            u64 tot = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x40110000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    while (n > 1000000ULL) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        double x = LN3 - static_cast<double>(v) * LN2;
                        td[t].sx += x;
                        td[t].sx2 += x * x;
                        td[t].tot++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        double sx = 0.0, sx2 = 0.0;
        u64 tot = 0;
        for (int t = 0; t < threads; ++t) {
            sx += td[t].sx;
            sx2 += td[t].sx2;
            tot += td[t].tot;
        }
        double mean = sx / static_cast<double>(tot);
        double var = (sx2 / static_cast<double>(tot)) - mean * mean;
        std::cout << "STEP_VAR,1e" << exp << "," << tot << ","
                  << std::fixed << std::setprecision(6) << var << "," << THEO_VAR << ",0,0,0\n";
    }
}

// Pillar 2: 3n+1 Carry-Chain Bit Fraction at 10^24 (200k odds, n > 10^6)
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        double sum_carry_frac = 0.0;
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x40220000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 a = n << 1;
                    u128 b = n + 1;
                    u128 m = a + b;
                    // Carries = (a ^ b ^ m) >> 1; popcount(carries) / bit_length(m)
                    u128 carries = (a ^ b ^ m) >> 1;
                    int c_bits = __builtin_popcountll(static_cast<u64>(carries)) +
                                 __builtin_popcountll(static_cast<u64>(carries >> 64));
                    int m_bits = 128 - (static_cast<u64>(m >> 64) ? __builtin_clzll(static_cast<u64>(m >> 64))
                                                                  : 64 + __builtin_clzll(static_cast<u64>(m)));
                    td[t].sum_carry_frac += static_cast<double>(c_bits) / static_cast<double>(m_bits);
                    td[t].tot++;
                    n = m >> ctz128(m);
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    double scf = 0.0;
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        scf += td[t].sum_carry_frac;
        tot += td[t].tot;
    }
    std::cout << "CARRY_FRAC,1e24," << tot << "," << std::fixed << std::setprecision(6)
              << (scf / static_cast<double>(tot)) << ",0.500000,0,0,0\n";
}

// Pillar 3: 3n-1 Peak-Ratio Tail at 10^16 (200k odds)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<double, 5> R_vals = {10.0, 25.0, 50.0, 100.0, 500.0};
    struct TData {
        std::array<u64, 5> exceed{};
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x40330000ULL + static_cast<u64>(t) * 733ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n0 = sample_odd_in_decade(rng, 16);
                u128 n = n0;
                u128 max_n = n0;
                int k = 0;
                while (n > 17 && k < 500) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n - 1;
                    if (m > max_n) max_n = m;
                    n = m >> ctz128(m);
                    k++;
                }
                td[t].tot++;
                double ratio = static_cast<double>(max_n) / static_cast<double>(n0);
                for (size_t j = 0; j < R_vals.size(); ++j) {
                    if (ratio > R_vals[j]) td[t].exceed[j]++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 5> exceed{};
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        tot += td[t].tot;
        for (size_t j = 0; j < R_vals.size(); ++j) exceed[j] += td[t].exceed[j];
    }
    for (size_t j = 0; j < R_vals.size(); ++j) {
        double p = static_cast<double>(exceed[j]) / static_cast<double>(tot);
        std::cout << "TAIL_3NM1,R" << static_cast<int>(R_vals[j]) << "," << tot << "," << exceed[j] << ","
                  << std::scientific << std::setprecision(6) << p << ","
                  << std::fixed << std::setprecision(5) << (R_vals[j] * p) << ",0,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1();
    run_pillar2();
    run_pillar3();
    return 0;
}

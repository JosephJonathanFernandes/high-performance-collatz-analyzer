// Topic 49: Binary Parity Block-Entropy (10^24), (3n+1, 5n+1, 7n+1) Mod-3 Law (10^12), and Stopping-Time CV (10^6->10^24)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic49_binary_mod3_cv_runner.cpp -o /tmp/topic49_runner
// Run:     /tmp/topic49_runner > data/topic49_binary_mod3_cv_raw.csv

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

constexpr u128 MAX_SAFE_7N1 = (std::numeric_limits<u128>::max() - 1) / 7;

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

// Pillar 1: Binary Parity Block-Entropy H(b1..bL)/L for L=1..4 at 10^24
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        std::array<u64, 16> cnt4{};
        u64 tot4 = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x49110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                int win = 0, len = 0;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_7N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    int b = (v == 1) ? 1 : 0;
                    win = ((win << 1) | b) & 15;
                    len++;
                    if (len >= 4) {
                        td[t].cnt4[win]++;
                        td[t].tot4++;
                    }
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 16> cnt4{};
    u64 tot4 = 0;
    for (int t = 0; t < threads; ++t) {
        tot4 += td[t].tot4;
        for (int j = 0; j < 16; ++j) cnt4[j] += td[t].cnt4[j];
    }
    for (int L = 1; L <= 4; ++L) {
        int stride = 1 << (4 - L);
        int states = 1 << L;
        double H = 0.0;
        for (int s = 0; s < states; ++s) {
            u64 c = 0;
            for (int j = 0; j < stride; ++j) c += cnt4[s * stride + j];
            if (c > 0) {
                double p = static_cast<double>(c) / static_cast<double>(tot4);
                H -= p * std::log2(p);
            }
        }
        std::cout << "BIN_H,L" << L << "," << tot4 << "," << std::fixed << std::setprecision(6)
                  << (H / static_cast<double>(L)) << ",1.000000,0,0,0\n";
    }
}

// Pillar 2: (3n+1, 5n+1, 7n+1) Mod-3 Residue Distribution at 10^12 (100k odds, K=60)
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int K_STEPS = 60;
    for (u64 a : {3ULL, 5ULL, 7ULL}) {
        struct TData {
            std::array<u64, 3> c{};
            u64 tot = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, a]() {
                u64 rng = 0x49220000ULL + a * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 12);
                    int k = 0;
                    while (n > 1 && k < K_STEPS && n <= MAX_SAFE_7N1) {
                        u128 m = a * n + 1;
                        n = m >> ctz128(m);
                        td[t].c[static_cast<size_t>(n % 3)]++;
                        td[t].tot++;
                        k++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<u64, 3> c{};
        u64 tot = 0;
        for (int t = 0; t < threads; ++t) {
            tot += td[t].tot;
            for (int r = 0; r < 3; ++r) c[r] += td[t].c[r];
        }
        std::cout << "MOD3_AN1," << a << "n+1," << tot << "," << std::fixed << std::setprecision(5)
                  << (static_cast<double>(c[0]) / tot) << ","
                  << (static_cast<double>(c[1]) / tot) << ","
                  << (static_cast<double>(c[2]) / tot) << ",0,0\n";
    }
}

// Pillar 3: Stopping-Time Coefficient of Variation CV(K) = sd(K)/E[K] across 10^6 -> 10^24
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    for (int exp : {6, 12, 18, 24}) {
        struct TData {
            double sk = 0.0, sk2 = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x49330000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    while (n > 1) {
                        if (n > MAX_SAFE_7N1) break;
                        u128 m = 3 * n + 1;
                        n = m >> ctz128(m);
                        k++;
                    }
                    double dk = static_cast<double>(k);
                    td[t].sk += dk;
                    td[t].sk2 += dk * dk;
                }
            });
        }
        for (auto& th : pool) th.join();

        double sk = 0.0, sk2 = 0.0;
        for (int t = 0; t < threads; ++t) {
            sk += td[t].sk;
            sk2 += td[t].sk2;
        }
        double ek = sk / static_cast<double>(N_SAMPLES);
        double sd = std::sqrt((sk2 / static_cast<double>(N_SAMPLES)) - ek * ek);
        double cv = sd / ek;
        std::cout << "CV_SCALE,1e" << exp << "," << N_SAMPLES << "," << std::fixed << std::setprecision(5)
                  << cv << "," << ek << "," << sd << ",0,0\n";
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

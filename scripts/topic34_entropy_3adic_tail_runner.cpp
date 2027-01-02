// Topic 34: Block-Entropy Rate h_KS, 3-Adic Bulk Residue Flux, and 3n+d Peak-Tail Universality
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic34_entropy_3adic_tail_runner.cpp -o /tmp/topic34_runner
// Run:     /tmp/topic34_runner > data/topic34_entropy_3adic_tail_raw.csv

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

// Pillar 1: Block-entropy H(v_1..v_L)/L for L=1..4 at 10^24 (6-bin: v=1..5, >=6)
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const int B = 6;
    const int B4 = B * B * B * B; // 1296

    struct TData {
        std::array<u64, B4> cnt4{};
        u64 total4 = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x34110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                int w0 = 0, w1 = 0, w2 = 0, len = 0;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    int b = std::min(v, B) - 1;
                    if (len >= 3) {
                        int idx = ((w0 * B + w1) * B + w2) * B + b;
                        td[t].cnt4[idx]++;
                        td[t].total4++;
                    }
                    w0 = w1;
                    w1 = w2;
                    w2 = b;
                    len++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, B4> cnt4{};
    u64 total4 = 0;
    for (int t = 0; t < threads; ++t) {
        total4 += td[t].total4;
        for (int i = 0; i < B4; ++i) cnt4[i] += td[t].cnt4[i];
    }

    auto calc_H = [&](int L) {
        int stride = 1;
        for (int k = 0; k < 4 - L; ++k) stride *= B;
        int n_states = B4 / stride;
        double H = 0.0;
        for (int s = 0; s < n_states; ++s) {
            u64 c = 0;
            for (int j = 0; j < stride; ++j) c += cnt4[s * stride + j];
            if (c > 0) {
                double p = static_cast<double>(c) / static_cast<double>(total4);
                H -= p * std::log2(p);
            }
        }
        return H / static_cast<double>(L);
    };

    for (int L = 1; L <= 4; ++L) {
        std::cout << "BLOCK_H,L" << L << "," << total4 << ","
                  << std::fixed << std::setprecision(6) << calc_H(L) << ",0,0,0,0\n";
    }
}

// Pillar 2: 3-Adic Bulk Residue Distribution (n mod 3 in {0, 1, 2}) at 10^16 and 10^24
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    for (int exp : {16, 24}) {
        struct TData {
            std::array<u64, 3> cnt{};
            u64 total = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x34220000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    while (n > 1000000ULL) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        n = m >> ctz128(m);
                        td[t].cnt[static_cast<int>(n % 3)]++;
                        td[t].total++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        u64 c0 = 0, c1 = 0, c2 = 0, tot = 0;
        for (int t = 0; t < threads; ++t) {
            c0 += td[t].cnt[0];
            c1 += td[t].cnt[1];
            c2 += td[t].cnt[2];
            tot += td[t].total;
        }
        double p1 = static_cast<double>(c1) / static_cast<double>(tot);
        double p2 = static_cast<double>(c2) / static_cast<double>(tot);
        std::cout << "MOD3_BULK,1e" << exp << "," << tot << "," << c0 << ","
                  << std::fixed << std::setprecision(6) << p1 << "," << p2 << ",0,0\n";
    }
}

// Pillar 3: 3n+d Peak-Ratio Tail Exponent at 10^16 (d in {1, 5, 7, 11, 13})
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const std::array<u64, 5> d_vals = {1, 5, 7, 11, 13};
    const std::array<double, 5> R_vals = {10.0, 25.0, 50.0, 100.0, 500.0};

    for (u64 d : d_vals) {
        struct TData {
            std::array<u64, 5> exceed{};
            u64 total = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x34330000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n0 = sample_odd_in_decade(rng, 16);
                    while (n0 % 3 == 0) n0 += 2;
                    u128 n = n0;
                    u128 max_n = n0;
                    int k = 0;
                    while (n > d && k < 500) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + d;
                        if (m > max_n) max_n = m;
                        n = m >> ctz128(m);
                        k++;
                    }
                    td[t].total++;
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
            tot += td[t].total;
            for (size_t j = 0; j < R_vals.size(); ++j) exceed[j] += td[t].exceed[j];
        }
        for (size_t j = 0; j < R_vals.size(); ++j) {
            double p = static_cast<double>(exceed[j]) / static_cast<double>(tot);
            std::cout << "TAIL_3ND,3n+" << d << "," << static_cast<int>(R_vals[j]) << ","
                      << exceed[j] << "," << tot << ","
                      << std::scientific << std::setprecision(6) << p << ","
                      << std::fixed << std::setprecision(5) << (R_vals[j] * p) << ",0\n";
        }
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

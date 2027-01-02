// Topic 42: Reverse-Tree Leaf Fraction (n<=10^7), Extreme 2-Adic Contractions (10^24), and 5n+d Universality (10^12)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic42_tree_v2_5nd_runner.cpp -o /tmp/topic42_runner
// Run:     /tmp/topic42_runner > data/topic42_tree_v2_5nd_raw.csv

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

constexpr u128 MAX_SAFE_5N1 = (std::numeric_limits<u128>::max() - 9) / 5;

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

// Pillar 1: Reverse Collatz Tree (n <= 10^7, BFS from 1) Mod-3 Leaf Fraction
void run_pillar1() {
    const u64 LIMIT = 10000000ULL;
    std::vector<u64> frontier = {1ULL};
    std::vector<u64> next_frontier;
    u64 total_nodes = 1;
    u64 c0 = 0, c1 = 1, c2 = 0;

    for (int depth = 1; depth <= 16; ++depth) {
        next_frontier.clear();
        for (u64 n : frontier) {
            if (n % 3 == 0) continue; // leaf: no odd predecessors
            int v_start = (n % 3 == 1) ? 2 : 1;
            for (int v = v_start; ; v += 2) {
                u128 num = (static_cast<u128>(n) << v) - 1;
                u128 pred = num / 3;
                if (pred > LIMIT) break;
                u64 p64 = static_cast<u64>(pred);
                if (p64 > 1 && (p64 & 1ULL)) {
                    next_frontier.push_back(p64);
                    total_nodes++;
                    int r = static_cast<int>(p64 % 3);
                    if (r == 0) c0++;
                    else if (r == 1) c1++;
                    else c2++;
                }
            }
        }
        frontier.swap(next_frontier);
        if (frontier.empty()) break;
    }
    double f0 = static_cast<double>(c0) / static_cast<double>(total_nodes);
    double f1 = static_cast<double>(c1) / static_cast<double>(total_nodes);
    double f2 = static_cast<double>(c2) / static_cast<double>(total_nodes);
    std::cout << "REVTREE,1e7," << total_nodes << "," << c0 << ","
              << std::fixed << std::setprecision(6) << f0 << "," << f1 << "," << f2 << ",0\n";
}

// Pillar 2: Extreme 2-Adic Contractions v_t in {8, 10, 12, 14, 16} at 10^24 (200k odds, n > 10^6)
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<int, 5> V_vals = {8, 10, 12, 14, 16};
    struct TData {
        std::array<u64, 5> cnt{};
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;

    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x42220000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_5N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    td[t].tot++;
                    for (size_t j = 0; j < V_vals.size(); ++j) {
                        if (v == V_vals[j]) td[t].cnt[j]++;
                    }
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 5> cnt{};
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        tot += td[t].tot;
        for (size_t j = 0; j < V_vals.size(); ++j) cnt[j] += td[t].cnt[j];
    }
    for (size_t j = 0; j < V_vals.size(); ++j) {
        double pe = static_cast<double>(cnt[j]) / static_cast<double>(tot);
        double pt = std::pow(0.5, V_vals[j]);
        std::cout << "EXTREME_V2,v" << V_vals[j] << "," << tot << "," << cnt[j] << ","
                  << std::scientific << std::setprecision(6) << pe << "," << pt << ",0,0\n";
    }
}

// Pillar 3: 5n+d (d in {1, 3, 7, 9}) Supercritical Growth Rate at 10^12 (50k orbits/d, K=100)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 50000;
    const int K_STEPS = 100;
    for (u64 d : {1ULL, 3ULL, 7ULL, 9ULL}) {
        struct TData {
            double sm = 0.0, sm2 = 0.0;
            u64 cnt = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x42330000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n0 = sample_odd_in_decade(rng, 12);
                    while (n0 % 5 == 0) n0 += 2;
                    u128 n = n0;
                    int k = 0;
                    while (k < K_STEPS && n <= MAX_SAFE_5N1) {
                        u128 m = 5 * n + d;
                        n = m >> ctz128(m);
                        k++;
                    }
                    if (k == K_STEPS) {
                        double mu = (std::log(static_cast<double>(n)) - std::log(static_cast<double>(n0))) / K_STEPS;
                        td[t].sm += mu;
                        td[t].sm2 += mu * mu;
                        td[t].cnt++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        double sm = 0.0, sm2 = 0.0;
        u64 cnt = 0;
        for (int t = 0; t < threads; ++t) {
            sm += td[t].sm;
            sm2 += td[t].sm2;
            cnt += td[t].cnt;
        }
        double mean = sm / static_cast<double>(cnt);
        double sd = std::sqrt((sm2 / static_cast<double>(cnt)) - mean * mean);
        std::cout << "GROWTH_5ND,5n+" << d << "," << cnt << ","
                  << std::fixed << std::setprecision(6) << mean << "," << sd << ",0.223144,0.098026,0\n";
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

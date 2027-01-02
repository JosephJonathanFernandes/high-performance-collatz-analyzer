// Topic 41: 3-Adic Valuation Geom(2/3) Law (10^24), Mod-3 / 2-Adic Decoupling, and 5n+1 Growth Rate (10^12)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic41_3adic_decoupling_5n1_runner.cpp -o /tmp/topic41_runner
// Run:     /tmp/topic41_runner > data/topic41_3adic_decoupling_5n1_raw.csv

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

inline int v3_u128(u128 x) {
    int c = 0;
    while (x > 0 && (x % 3) == 0) {
        x /= 3;
        c++;
    }
    return c;
}

constexpr u128 MAX_SAFE_3N1 = (std::numeric_limits<u128>::max() - 1) / 5;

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

// Pillar 1 & 2: 3-Adic Valuation Geom(2/3) & Mod-3 / 2-Adic Decoupling at 10^24 (200k odds, n > 10^6)
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        std::array<u64, 5> v3_r1{}; // k=1..4
        std::array<u64, 5> v3_r2{};
        u64 tot_r1 = 0, tot_r2 = 0;
        u64 v1_given_r1 = 0, v1_given_r2 = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;

    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x41110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    int r = static_cast<int>(n % 3);
                    u128 m = 3 * n + 1;
                    int v2 = ctz128(m);
                    if (r == 1) {
                        int k3 = std::min(v3_u128(n - 1), 4);
                        td[t].v3_r1[k3]++;
                        td[t].tot_r1++;
                        if (v2 == 1) td[t].v1_given_r1++;
                    } else if (r == 2) {
                        int k3 = std::min(v3_u128(n + 1), 4);
                        td[t].v3_r2[k3]++;
                        td[t].tot_r2++;
                        if (v2 == 1) td[t].v1_given_r2++;
                    }
                    n = m >> v2;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 5> v3_r1{}, v3_r2{};
    u64 tr1 = 0, tr2 = 0, v1r1 = 0, v1r2 = 0;
    for (int t = 0; t < threads; ++t) {
        tr1 += td[t].tot_r1;
        tr2 += td[t].tot_r2;
        v1r1 += td[t].v1_given_r1;
        v1r2 += td[t].v1_given_r2;
        for (int k = 1; k <= 4; ++k) {
            v3_r1[k] += td[t].v3_r1[k];
            v3_r2[k] += td[t].v3_r2[k];
        }
    }
    for (int k = 1; k <= 4; ++k) {
        double p1 = static_cast<double>(v3_r1[k]) / static_cast<double>(tr1);
        double p2 = static_cast<double>(v3_r2[k]) / static_cast<double>(tr2);
        double pt = 2.0 * std::pow(3.0, -k);
        std::cout << "V3_GEOM,k" << k << "," << tr1 << "," << tr2 << ","
                  << std::fixed << std::setprecision(6) << p1 << "," << p2 << "," << pt << ",0\n";
    }
    double pv1_r1 = static_cast<double>(v1r1) / static_cast<double>(tr1);
    double pv1_r2 = static_cast<double>(v1r2) / static_cast<double>(tr2);
    std::cout << "DECOUPLE,1e24," << tr1 << "," << tr2 << ","
              << std::fixed << std::setprecision(6) << pv1_r1 << "," << pv1_r2 << ",0.500000,0\n";
}

// Pillar 3: 5n+1 Growth Rate at 10^12 (100k odds, K=100 steps)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int K_STEPS = 100;
    struct TData {
        double sum_mu = 0.0, sum_mu2 = 0.0;
        u64 cnt = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x41330000ULL + static_cast<u64>(t) * 733ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n0 = sample_odd_in_decade(rng, 12);
                u128 n = n0;
                int k = 0;
                while (k < K_STEPS && n <= MAX_SAFE_3N1) {
                    u128 m = 5 * n + 1;
                    n = m >> ctz128(m);
                    k++;
                }
                if (k == K_STEPS) {
                    double mu = (std::log(static_cast<double>(n)) - std::log(static_cast<double>(n0))) / K_STEPS;
                    td[t].sum_mu += mu;
                    td[t].sum_mu2 += mu * mu;
                    td[t].cnt++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    double sm = 0.0, sm2 = 0.0;
    u64 cnt = 0;
    for (int t = 0; t < threads; ++t) {
        sm += td[t].sum_mu;
        sm2 += td[t].sum_mu2;
        cnt += td[t].cnt;
    }
    double mean = sm / static_cast<double>(cnt);
    double sd = std::sqrt((sm2 / static_cast<double>(cnt)) - mean * mean);
    double theo_mu = std::log(5.0 / 4.0);
    double theo_sd = std::sqrt(2.0 * std::log(2.0) * std::log(2.0) / K_STEPS);
    std::cout << "GROWTH_5N1,K100," << cnt << "," << std::fixed << std::setprecision(6)
              << mean << "," << sd << "," << theo_mu << "," << theo_sd << ",0\n";
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

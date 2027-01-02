// Topic 48: Inverse-Gaussian Skewness-Kurtosis Ratio 5/3 (10^6->10^24), P(v2>=2) Convergence, and (3n+1,5n+1,7n+1) Geom(1/2)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic48_ig_ratio_geom_runner.cpp -o /tmp/topic48_runner
// Run:     /tmp/topic48_runner > data/topic48_ig_ratio_geom_raw.csv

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

// Pillar 1 & 2: P(v2>=2) & Inverse-Gaussian Ratio gamma2 / gamma1^2 -> 5/3 across 10^6 -> 10^24
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;

    for (int exp : {6, 12, 18, 24}) {
        std::vector<std::vector<double>> tk(threads);
        std::vector<u64> vge2(threads, 0), steps(threads, 0);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x48110000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                tk[t].reserve(end - start);
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    while (n > 1) {
                        if (n > MAX_SAFE_7N1) break;
                        u128 m = 3 * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        k++;
                        steps[t]++;
                        if (v >= 2) vge2[t]++;
                    }
                    tk[t].push_back(static_cast<double>(k));
                }
            });
        }
        for (auto& th : pool) th.join();

        std::vector<double> all_k;
        all_k.reserve(N_SAMPLES);
        u64 tot_s = 0, tot_vge2 = 0;
        for (int t = 0; t < threads; ++t) {
            tot_s += steps[t];
            tot_vge2 += vge2[t];
            all_k.insert(all_k.end(), tk[t].begin(), tk[t].end());
        }
        double n_cnt = static_cast<double>(all_k.size());
        double mean = 0.0;
        for (double x : all_k) mean += x;
        mean /= n_cnt;
        double m2 = 0.0, m3 = 0.0, m4 = 0.0;
        for (double x : all_k) {
            double d = x - mean;
            double d2 = d * d;
            m2 += d2;
            m3 += d2 * d;
            m4 += d2 * d2;
        }
        m2 /= n_cnt;
        m3 /= n_cnt;
        m4 /= n_cnt;
        double skew = m3 / std::pow(m2, 1.5);
        double kurt = (m4 / (m2 * m2)) - 3.0;
        double ig_ratio = kurt / (skew * skew);
        double p_vge2 = static_cast<double>(tot_vge2) / static_cast<double>(tot_s);
        std::cout << "IG_RATIO,1e" << exp << "," << tot_s << "," << std::fixed << std::setprecision(6)
                  << p_vge2 << "," << std::setprecision(5) << skew << "," << kurt << ","
                  << ig_ratio << ",1.66667\n";
    }
}

// Pillar 3: (3n+1, 5n+1, 7n+1) Geom(1/2) Law at 10^12 (100k odds, K=60)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int K_STEPS = 60;
    for (u64 a : {3ULL, 5ULL, 7ULL}) {
        struct TData {
            u64 v1 = 0, tot = 0;
            double sv = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, a]() {
                u64 rng = 0x48330000ULL + a * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 12);
                    int k = 0;
                    while (n > 1 && k < K_STEPS && n <= MAX_SAFE_7N1) {
                        u128 m = a * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        if (v == 1) td[t].v1++;
                        td[t].sv += static_cast<double>(v);
                        td[t].tot++;
                        k++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        u64 v1 = 0, tot = 0;
        double sv = 0.0;
        for (int t = 0; t < threads; ++t) {
            v1 += td[t].v1;
            tot += td[t].tot;
            sv += td[t].sv;
        }
        std::cout << "GEOM_AN1," << a << "n+1," << tot << "," << std::fixed << std::setprecision(6)
                  << (static_cast<double>(v1) / static_cast<double>(tot)) << ","
                  << (sv / static_cast<double>(tot)) << ",0.500000,2.000000,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

// Topic 36: Glide-Time Distribution (10^16, 10^24), Stopping-Time Survival Tail (10^24), and 3n-1 Bulk Geom(1/2)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic36_glide_survival_3nm1_runner.cpp -o /tmp/topic36_runner
// Run:     /tmp/topic36_runner > data/topic36_glide_survival_3nm1_raw.csv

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

// Pillar 1 & 2: Glide-time G(n) at 10^16 & 10^24, plus K(n) survival tail at 10^24
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<int, 5> T_vals = {150, 200, 250, 300, 350};

    for (int exp : {16, 24}) {
        std::vector<std::vector<int>> g_vec(threads);
        std::vector<u64> g1_cnt(threads, 0);
        std::vector<std::array<u64, 5>> surv(threads);
        std::vector<std::thread> pool;

        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x36110000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                g_vec[t].reserve(end - start);
                for (int i = start; i < end; ++i) {
                    u128 n0 = sample_odd_in_decade(rng, exp);
                    u128 n = n0;
                    int k = 0;
                    int g = -1;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        n = m >> ctz128(m);
                        k++;
                        if (g < 0 && n < n0) g = k;
                    }
                    if (g > 0) {
                        g_vec[t].push_back(g);
                        if (g == 1) g1_cnt[t]++;
                    }
                    if (exp == 24) {
                        for (size_t j = 0; j < T_vals.size(); ++j) {
                            if (k > T_vals[j]) surv[t][j]++;
                        }
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        std::vector<int> all_g;
        all_g.reserve(N_SAMPLES);
        u64 g1 = 0;
        for (int t = 0; t < threads; ++t) {
            g1 += g1_cnt[t];
            all_g.insert(all_g.end(), g_vec[t].begin(), g_vec[t].end());
        }
        std::sort(all_g.begin(), all_g.end());
        double mean_g = 0.0;
        for (int x : all_g) mean_g += x;
        mean_g /= static_cast<double>(all_g.size());
        int p99 = all_g[static_cast<size_t>(0.99 * all_g.size())];
        int max_g = all_g.back();
        double frac_g1 = static_cast<double>(g1) / static_cast<double>(all_g.size());
        std::cout << "GLIDE,1e" << exp << "," << all_g.size() << ","
                  << std::fixed << std::setprecision(5) << mean_g << "," << frac_g1 << ","
                  << p99 << "," << max_g << ",0\n";

        if (exp == 24) {
            std::array<u64, 5> tot_surv{};
            for (int t = 0; t < threads; ++t) {
                for (size_t j = 0; j < T_vals.size(); ++j) tot_surv[j] += surv[t][j];
            }
            for (size_t j = 0; j < T_vals.size(); ++j) {
                double p = static_cast<double>(tot_surv[j]) / static_cast<double>(N_SAMPLES);
                std::cout << "SURVIVAL,T" << T_vals[j] << "," << N_SAMPLES << "," << tot_surv[j] << ","
                          << std::scientific << std::setprecision(6) << p << ",0,0,0\n";
            }
        }
    }
}

// Pillar 3: 3n-1 Bulk Valuation Distribution v_t in {1..6} at 10^16 (100,000 orbits, n > 10^6)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    struct TData {
        std::array<u64, 6> cnt{};
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x36330000ULL + static_cast<u64>(t) * 733ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 16);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n - 1;
                    int v = ctz128(m);
                    n = m >> v;
                    if (v <= 6) td[t].cnt[v - 1]++;
                    td[t].tot++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 6> cnt{};
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        tot += td[t].tot;
        for (int j = 0; j < 6; ++j) cnt[j] += td[t].cnt[j];
    }
    for (int j = 0; j < 6; ++j) {
        double p_emp = static_cast<double>(cnt[j]) / static_cast<double>(tot);
        double p_theo = std::pow(0.5, j + 1);
        std::cout << "GEOM_3NM1,v" << (j + 1) << "," << tot << "," << cnt[j] << ","
                  << std::fixed << std::setprecision(6) << p_emp << "," << p_theo << ",0,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

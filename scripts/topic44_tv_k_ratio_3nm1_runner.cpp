// Topic 44: 2-Adic TV Distance Convergence (10^6->10^24), E[K]/ln(N) Scaling, and 3n-1 vs 3n+1 Bulk Drift
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic44_tv_k_ratio_3nm1_runner.cpp -o /tmp/topic44_runner
// Run:     /tmp/topic44_runner > data/topic44_tv_k_ratio_3nm1_raw.csv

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

// Pillar 1 & 2: 2-Adic TV distance & E[K]/ln(N) across 10^6 -> 10^24
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const double THEO_RATIO = 1.0 / std::log(4.0 / 3.0);

    for (int exp : {6, 12, 18, 24}) {
        struct TData {
            std::array<u64, 9> v_cnt{}; // 1..8, >=9
            u64 steps = 0;
            double sum_k = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x44110000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        k++;
                        td[t].v_cnt[std::min(v, 9) - 1]++;
                        td[t].steps++;
                    }
                    td[t].sum_k += static_cast<double>(k);
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<u64, 9> v_cnt{};
        u64 steps = 0;
        double sum_k = 0.0;
        for (int t = 0; t < threads; ++t) {
            steps += td[t].steps;
            sum_k += td[t].sum_k;
            for (int j = 0; j < 9; ++j) v_cnt[j] += td[t].v_cnt[j];
        }
        double tv = 0.0;
        for (int j = 0; j < 9; ++j) {
            double pe = static_cast<double>(v_cnt[j]) / static_cast<double>(steps);
            double pt = (j < 8) ? std::pow(0.5, j + 1) : std::pow(0.5, 8);
            tv += std::abs(pe - pt);
        }
        tv *= 0.5;
        double mean_k = sum_k / static_cast<double>(N_SAMPLES);
        double ln_n = static_cast<double>(exp) * std::log(10.0) + 1.15;
        std::cout << "SCALE_TV,1e" << exp << "," << steps << ","
                  << std::fixed << std::setprecision(6) << tv << ","
                  << std::setprecision(5) << (mean_k / ln_n) << "," << THEO_RATIO << ",0,0\n";
    }
}

// Pillar 3: 3n+1 vs 3n-1 Bulk Step-Drift at 10^12 (100k odds each, n > 10^6)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const double LN2 = std::log(2.0);
    const double LN3 = std::log(3.0);

    for (int sign : {1, -1}) {
        struct TData {
            double sum_x = 0.0;
            u64 steps = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, sign]() {
                u64 rng = 0x44330000ULL + static_cast<u64>(sign + 2) * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 12);
                    while (n > 1000000ULL) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = (sign > 0) ? (3 * n + 1) : (3 * n - 1);
                        int v = ctz128(m);
                        n = m >> v;
                        td[t].sum_x += LN3 - static_cast<double>(v) * LN2;
                        td[t].steps++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        double sx = 0.0;
        u64 steps = 0;
        for (int t = 0; t < threads; ++t) {
            sx += td[t].sum_x;
            steps += td[t].steps;
        }
        std::string lbl = (sign > 0) ? "3n+1" : "3n-1";
        std::cout << "DRIFT_CMP," << lbl << "," << steps << ","
                  << std::fixed << std::setprecision(6) << (sx / static_cast<double>(steps)) << ",-0.287682,0,0,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

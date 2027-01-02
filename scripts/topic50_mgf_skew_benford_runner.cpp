// Topic 50: 2-Adic MGF E[e^(t*v)] (10^24), Skewness Scaling gamma1*sqrt(ln N), and (3n+1,5n+1,7n+1) Benford's Law
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic50_mgf_skew_benford_runner.cpp -o /tmp/topic50_runner
// Run:     /tmp/topic50_runner > data/topic50_mgf_skew_benford_raw.csv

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

inline int leading_digit_u128(u128 n) {
    while (n >= 1000000000ULL) n /= 1000000000ULL;
    u64 x = static_cast<u64>(n);
    while (x >= 10) x /= 10;
    return static_cast<int>(x);
}

// Pillar 1: 2-Adic MGF E[e^(t*v)] for t in {0.1, 0.2, 0.3, 0.4, 0.5} at 10^24
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<double, 5> t_vals = {0.1, 0.2, 0.3, 0.4, 0.5};
    struct TData {
        std::array<double, 5> sum_etv{};
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x50110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_7N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    td[t].tot++;
                    for (size_t j = 0; j < 5; ++j) {
                        td[t].sum_etv[j] += std::exp(t_vals[j] * static_cast<double>(v));
                    }
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<double, 5> sum_etv{};
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        tot += td[t].tot;
        for (size_t j = 0; j < 5; ++j) sum_etv[j] += td[t].sum_etv[j];
    }
    for (size_t j = 0; j < 5; ++j) {
        double m_emp = sum_etv[j] / static_cast<double>(tot);
        double et = std::exp(t_vals[j]);
        double m_theo = et / (2.0 - et);
        std::cout << "MGF,t" << std::fixed << std::setprecision(1) << t_vals[j] << "," << tot << ","
                  << std::setprecision(5) << m_emp << "," << m_theo << ",0,0,0\n";
    }
}

// Pillar 2: Skewness Scaling gamma1 * sqrt(ln N) across 10^6 -> 10^24
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    for (int exp : {6, 12, 18, 24}) {
        std::vector<std::vector<double>> tk(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x50220000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                tk[t].reserve(end - start);
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    while (n > 1) {
                        if (n > MAX_SAFE_7N1) break;
                        u128 m = 3 * n + 1;
                        n = m >> ctz128(m);
                        k++;
                    }
                    tk[t].push_back(static_cast<double>(k));
                }
            });
        }
        for (auto& th : pool) th.join();

        std::vector<double> all_k;
        all_k.reserve(N_SAMPLES);
        for (int t = 0; t < threads; ++t) all_k.insert(all_k.end(), tk[t].begin(), tk[t].end());
        double n_cnt = static_cast<double>(all_k.size());
        double mean = 0.0;
        for (double x : all_k) mean += x;
        mean /= n_cnt;
        double m2 = 0.0, m3 = 0.0;
        for (double x : all_k) {
            double d = x - mean;
            m2 += d * d;
            m3 += d * d * d;
        }
        m2 /= n_cnt;
        m3 /= n_cnt;
        double skew = m3 / std::pow(m2, 1.5);
        double ln_n = static_cast<double>(exp) * std::log(10.0) + 1.15;
        std::cout << "SKEW_SCALE,1e" << exp << "," << all_k.size() << ","
                  << std::fixed << std::setprecision(5) << skew << ","
                  << (skew * std::sqrt(ln_n)) << ",0,0,0\n";
    }
}

// Pillar 3: (3n+1, 5n+1, 7n+1) Benford's Law TV Distance at 10^12 (100k odds, K=60)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int K_STEPS = 60;
    for (u64 a : {3ULL, 5ULL, 7ULL}) {
        struct TData {
            std::array<u64, 10> ben{};
            u64 tot = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, a]() {
                u64 rng = 0x50330000ULL + a * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 12);
                    int k = 0;
                    while (n > 1 && k < K_STEPS && n <= MAX_SAFE_7N1) {
                        td[t].ben[leading_digit_u128(n)]++;
                        td[t].tot++;
                        u128 m = a * n + 1;
                        n = m >> ctz128(m);
                        k++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<u64, 10> ben{};
        u64 tot = 0;
        for (int t = 0; t < threads; ++t) {
            tot += td[t].tot;
            for (int dig = 1; dig <= 9; ++dig) ben[dig] += td[t].ben[dig];
        }
        double tv = 0.0;
        for (int dig = 1; dig <= 9; ++dig) {
            double pe = static_cast<double>(ben[dig]) / static_cast<double>(tot);
            double pt = std::log10(1.0 + 1.0 / static_cast<double>(dig));
            tv += std::abs(pe - pt);
        }
        tv *= 0.5;
        std::cout << "BENFORD_AN1," << a << "n+1," << tot << ","
                  << std::fixed << std::setprecision(6) << tv << ",0,0,0,0\n";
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

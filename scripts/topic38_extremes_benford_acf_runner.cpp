// Topic 38: Stopping-Time Extremal Ratios (10^6 -> 10^24), 3n+d Benford Universality, and Valuation ACF(1..5) at 10^24
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic38_extremes_benford_acf_runner.cpp -o /tmp/topic38_runner
// Run:     /tmp/topic38_runner > data/topic38_extremes_benford_acf_raw.csv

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

inline int leading_digit_u128(u128 n) {
    while (n >= 1000000000ULL) n /= 1000000000ULL;
    u64 x = static_cast<u64>(n);
    while (x >= 10) x /= 10;
    return static_cast<int>(x);
}

// Pillar 1: Extremal Stopping-Time Ratios K_max / ln(N) and K_min / ln(N) across 10^6 -> 10^24
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    for (int exp : {6, 12, 18, 24}) {
        std::vector<int> kmin(threads, 1000000), kmax(threads, 0);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x38110000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        n = m >> ctz128(m);
                        k++;
                    }
                    if (k < kmin[t]) kmin[t] = k;
                    if (k > kmax[t]) kmax[t] = k;
                }
            });
        }
        for (auto& th : pool) th.join();

        int g_min = *std::min_element(kmin.begin(), kmin.end());
        int g_max = *std::max_element(kmax.begin(), kmax.end());
        double ln_n = static_cast<double>(exp) * std::log(10.0) + 1.15;
        std::cout << "EXTREMES,1e" << exp << "," << N_SAMPLES << "," << g_min << "," << g_max << ","
                  << std::fixed << std::setprecision(5) << (g_min / ln_n) << "," << (g_max / ln_n) << ",0\n";
    }
}

// Pillar 2: 3n+d Benford's Law TV Distance at 10^16 (d in {1, 5, 7, 11, 13})
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    for (u64 d : {1ULL, 5ULL, 7ULL, 11ULL, 13ULL}) {
        struct TData {
            std::array<u64, 10> ben{};
            u64 tot = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x38220000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 16);
                    while (n % 3 == 0) n += 2;
                    int k = 0;
                    while (n > 1000000ULL && k < 500) {
                        if (n > MAX_SAFE_3N1) break;
                        td[t].ben[leading_digit_u128(n)]++;
                        td[t].tot++;
                        u128 m = 3 * n + d;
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
        std::cout << "BENFORD_3ND,3n+" << d << "," << tot << ","
                  << std::fixed << std::setprecision(6) << tv << ",0,0,0,0\n";
    }
}

// Pillar 3: Valuation Autocorrelation rho(tau) for tau=1..5 at 10^24 (200k odds, n > 10^6)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        std::array<double, 6> sum_xy{};
        std::array<u64, 6> cnt{};
        double sum_x = 0.0, sum_x2 = 0.0;
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x38330000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            std::array<int, 5> ring{};
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                int len = 0;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    double dv = static_cast<double>(v);
                    td[t].sum_x += dv;
                    td[t].sum_x2 += dv * dv;
                    td[t].tot++;
                    for (int tau = 1; tau <= 5; ++tau) {
                        if (len >= tau) {
                            int prev = ring[(len - tau) % 5];
                            td[t].sum_xy[tau] += dv * static_cast<double>(prev);
                            td[t].cnt[tau]++;
                        }
                    }
                    ring[len % 5] = v;
                    len++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    double sx = 0.0, sx2 = 0.0;
    u64 tot = 0;
    std::array<double, 6> sxy{};
    std::array<u64, 6> cnt{};
    for (int t = 0; t < threads; ++t) {
        sx += td[t].sum_x;
        sx2 += td[t].sum_x2;
        tot += td[t].tot;
        for (int tau = 1; tau <= 5; ++tau) {
            sxy[tau] += td[t].sum_xy[tau];
            cnt[tau] += td[t].cnt[tau];
        }
    }
    double mean = sx / static_cast<double>(tot);
    double var = (sx2 / static_cast<double>(tot)) - mean * mean;
    for (int tau = 1; tau <= 5; ++tau) {
        double exy = sxy[tau] / static_cast<double>(cnt[tau]);
        double rho = (exy - mean * mean) / var;
        std::cout << "ACF,tau" << tau << "," << cnt[tau] << ","
                  << std::fixed << std::setprecision(6) << rho << ",0,0,0,0\n";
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

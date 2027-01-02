// Topic 43: Binary Parity ACF (10^24), Stopping-Time Quantiles (10^6->10^24), and 7n+1 Growth (10^12)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic43_parity_quantiles_7n1_runner.cpp -o /tmp/topic43_runner
// Run:     /tmp/topic43_runner > data/topic43_parity_quantiles_7n1_raw.csv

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

// Pillar 1: Binary Parity ACF rho(tau) for b_t = 1_{v_t=1} at 10^24 (200k odds, n > 10^6)
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        std::array<u64, 5> sum_xy{};
        std::array<u64, 5> cnt{};
        u64 sum_x = 0, tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x43110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            std::array<int, 4> ring{};
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                int len = 0;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_7N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    int b = (v == 1) ? 1 : 0;
                    td[t].sum_x += b;
                    td[t].tot++;
                    for (int tau = 1; tau <= 4; ++tau) {
                        if (len >= tau) {
                            td[t].sum_xy[tau] += static_cast<u64>(b * ring[(len - tau) % 4]);
                            td[t].cnt[tau]++;
                        }
                    }
                    ring[len % 4] = b;
                    len++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    u64 sx = 0, tot = 0;
    std::array<u64, 5> sxy{}, cnt{};
    for (int t = 0; t < threads; ++t) {
        sx += td[t].sum_x;
        tot += td[t].tot;
        for (int tau = 1; tau <= 4; ++tau) {
            sxy[tau] += td[t].sum_xy[tau];
            cnt[tau] += td[t].cnt[tau];
        }
    }
    double p = static_cast<double>(sx) / static_cast<double>(tot);
    double var = p * (1.0 - p);
    for (int tau = 1; tau <= 4; ++tau) {
        double exy = static_cast<double>(sxy[tau]) / static_cast<double>(cnt[tau]);
        double rho = (exy - p * p) / var;
        std::cout << "PARITY_ACF,tau" << tau << "," << cnt[tau] << ","
                  << std::fixed << std::setprecision(6) << rho << "," << p << ",0,0,0\n";
    }
}

// Pillar 2: Stopping-Time Quantiles (Q10, Q50, Q90, Q99) across 10^6 -> 10^24
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    for (int exp : {6, 12, 18, 24}) {
        std::vector<std::vector<int>> tk(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x43220000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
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
                    tk[t].push_back(k);
                }
            });
        }
        for (auto& th : pool) th.join();

        std::vector<int> all_k;
        all_k.reserve(N_SAMPLES);
        for (int t = 0; t < threads; ++t) all_k.insert(all_k.end(), tk[t].begin(), tk[t].end());
        std::sort(all_k.begin(), all_k.end());
        int q10 = all_k[static_cast<size_t>(0.10 * all_k.size())];
        int q50 = all_k[static_cast<size_t>(0.50 * all_k.size())];
        int q90 = all_k[static_cast<size_t>(0.90 * all_k.size())];
        int q99 = all_k[static_cast<size_t>(0.99 * all_k.size())];
        double ln_n = static_cast<double>(exp) * std::log(10.0) + 1.15;
        double iqr_scaled = static_cast<double>(q90 - q10) / std::sqrt(ln_n);
        std::cout << "QUANTILES,1e" << exp << "," << all_k.size() << "," << q10 << "," << q50 << ","
                  << q90 << "," << q99 << "," << std::fixed << std::setprecision(4) << iqr_scaled << "\n";
    }
}

// Pillar 3: 7n+1 Supercritical Growth Rate at 10^12 (100k odds, K=60 steps)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int K_STEPS = 60;
    struct TData {
        double sm = 0.0, sm2 = 0.0;
        u64 cnt = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x43330000ULL + static_cast<u64>(t) * 733ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n0 = sample_odd_in_decade(rng, 12);
                u128 n = n0;
                int k = 0;
                while (k < K_STEPS && n <= MAX_SAFE_7N1) {
                    u128 m = 7 * n + 1;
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
    double theo_mu = std::log(7.0 / 4.0);
    double theo_sd = std::sqrt(2.0 * std::log(2.0) * std::log(2.0) / K_STEPS);
    std::cout << "GROWTH_7N1,K60," << cnt << "," << std::fixed << std::setprecision(6)
              << mean << "," << sd << "," << theo_mu << "," << theo_sd << ",0\n";
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1();
    run_pillar2();
    run_pillar3();
    return 0;
}

// Topic 39: Hamming-Weight Drift (10^24), 3n+d Stopping-Time CLT (10^16), and Mod-12 Joint Stationary Law (10^24)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic39_hamming_clt_mod12_runner.cpp -o /tmp/topic39_runner
// Run:     /tmp/topic39_runner > data/topic39_hamming_clt_mod12_raw.csv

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

inline int popcount128(u128 x) {
    return __builtin_popcountll(static_cast<u64>(x)) + __builtin_popcountll(static_cast<u64>(x >> 64));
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

// Pillar 1 & 3: Hamming-weight drift & Mod-12 joint stationary law at 10^24 (200k odds, n > 10^6)
void run_pillar1_and_3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        double sum_dpop = 0.0, sum_dpop2 = 0.0;
        u64 tot = 0;
        std::array<u64, 12> mod12{};
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;

    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x39110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                int p_prev = popcount128(n);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n + 1;
                    n = m >> ctz128(m);
                    int p_cur = popcount128(n);
                    double dp = static_cast<double>(p_cur - p_prev);
                    td[t].sum_dpop += dp;
                    td[t].sum_dpop2 += dp * dp;
                    td[t].tot++;
                    td[t].mod12[static_cast<size_t>(n % 12)]++;
                    p_prev = p_cur;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    double sdp = 0.0, sdp2 = 0.0;
    u64 tot = 0;
    std::array<u64, 12> m12{};
    for (int t = 0; t < threads; ++t) {
        sdp += td[t].sum_dpop;
        sdp2 += td[t].sum_dpop2;
        tot += td[t].tot;
        for (int r = 0; r < 12; ++r) m12[r] += td[t].mod12[r];
    }
    double mean_dp = sdp / static_cast<double>(tot);
    double sd_dp = std::sqrt((sdp2 / static_cast<double>(tot)) - mean_dp * mean_dp);
    double theo_dp = -0.5 * std::log2(4.0 / 3.0);
    std::cout << "HAMMING,1e24," << tot << "," << std::fixed << std::setprecision(6)
              << mean_dp << "," << sd_dp << "," << theo_dp << ",0,0\n";

    for (int r : {1, 5, 7, 11}) {
        double p = static_cast<double>(m12[r]) / static_cast<double>(tot);
        double p_theo = (r % 3 == 1) ? (1.0 / 6.0) : (1.0 / 3.0);
        std::cout << "MOD12,r" << r << "," << tot << "," << m12[r] << ","
                  << std::fixed << std::setprecision(6) << p << "," << p_theo << ",0,0\n";
    }
}

// Pillar 2: 3n+d Stopping-Time CLT at 10^16 (d in {1, 5, 7, 11, 13}, 100k coprime orbits/d)
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    for (u64 d : {1ULL, 5ULL, 7ULL, 11ULL, 13ULL}) {
        std::vector<std::vector<double>> tk(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x39220000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                tk[t].reserve(end - start);
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 16);
                    while (n % 3 == 0) n += 2;
                    int k = 0;
                    while (n > d && k < 1000) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + d;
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
        double m2 = 0.0, m3 = 0.0, m4 = 0.0;
        for (double x : all_k) {
            double diff = x - mean;
            double d2 = diff * diff;
            m2 += d2;
            m3 += d2 * diff;
            m4 += d2 * d2;
        }
        m2 /= n_cnt;
        m3 /= n_cnt;
        m4 /= n_cnt;
        double sd = std::sqrt(m2);
        double skew = m3 / std::pow(m2, 1.5);
        double kurt = (m4 / (m2 * m2)) - 3.0;
        std::cout << "CLT_3ND,3n+" << d << "," << all_k.size() << ","
                  << std::fixed << std::setprecision(4) << mean << "," << sd << ","
                  << std::setprecision(5) << skew << "," << kurt << ",0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_3();
    run_pillar2();
    return 0;
}

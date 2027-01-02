// Topic 33: Stopping-Time CLT (Skewness/Kurtosis -> 0), 2-Adic Valuation Mutual Information, and 3n-1 Cycle Basins
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic33_clt_entropy_basin_runner.cpp -o /tmp/topic33_runner
// Run:     /tmp/topic33_runner > data/topic33_clt_entropy_basin_raw.csv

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

// Pillar 1: Stopping-time CLT (mean, std, skewness, excess kurtosis) across 10^6 -> 10^24
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<int, 4> scales = {6, 12, 18, 24};

    for (int exp : scales) {
        std::vector<std::vector<double>> tk(threads);
        std::vector<u64> ov(threads, 0);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t]() {
                u64 rng = 0x33110000ULL + static_cast<u64>(exp) * 1013ULL + static_cast<u64>(t) * 829ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                tk[t].reserve(end - start);
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    bool ok = true;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) {
                            ov[t]++;
                            ok = false;
                            break;
                        }
                        u128 m = 3 * n + 1;
                        n = m >> ctz128(m);
                        k++;
                    }
                    if (ok) tk[t].push_back(static_cast<double>(k));
                }
            });
        }
        for (auto& th : pool) th.join();

        std::vector<double> all_k;
        all_k.reserve(N_SAMPLES);
        u64 total_ov = 0;
        for (int t = 0; t < threads; ++t) {
            total_ov += ov[t];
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
        double sd = std::sqrt(m2);
        double skew = m3 / std::pow(m2, 1.5);
        double kurt = (m4 / (m2 * m2)) - 3.0;
        std::cout << "CLT,1e" << exp << "," << all_k.size() << ","
                  << std::fixed << std::setprecision(4) << mean << "," << sd << ","
                  << std::setprecision(5) << skew << "," << kurt << "," << total_ov << "\n";
    }
}

// Pillar 2: 2-Adic Valuation Entropy H(v) and Mutual Information I(v_t; v_{t+1}) in bulk
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<int, 2> scales = {16, 24};
    const int BINS = 8; // v in 1..7, >=8

    for (int exp : scales) {
        struct TData {
            std::array<std::array<u64, BINS>, BINS> mat{};
            u64 total_pairs = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t]() {
                u64 rng = 0x33220000ULL + static_cast<u64>(exp) * 2027ULL + static_cast<u64>(t) * 617ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int prev_b = -1;
                    while (n > 1000000ULL) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        int b = std::min(v, BINS) - 1;
                        if (prev_b >= 0) {
                            td[t].mat[prev_b][b]++;
                            td[t].total_pairs++;
                        }
                        prev_b = b;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<std::array<u64, BINS>, BINS> mat{};
        std::array<u64, BINS> row_sum{}, col_sum{};
        u64 total = 0;
        for (int t = 0; t < threads; ++t) {
            total += td[t].total_pairs;
            for (int r = 0; r < BINS; ++r) {
                for (int c = 0; c < BINS; ++c) {
                    mat[r][c] += td[t].mat[r][c];
                    row_sum[r] += td[t].mat[r][c];
                    col_sum[c] += td[t].mat[r][c];
                }
            }
        }
        double H_v = 0.0;
        for (int c = 0; c < BINS; ++c) {
            if (col_sum[c] > 0) {
                double p = static_cast<double>(col_sum[c]) / static_cast<double>(total);
                H_v -= p * std::log2(p);
            }
        }
        double I_mut = 0.0;
        for (int r = 0; r < BINS; ++r) {
            for (int c = 0; c < BINS; ++c) {
                if (mat[r][c] > 0) {
                    double p_xy = static_cast<double>(mat[r][c]) / static_cast<double>(total);
                    double p_x = static_cast<double>(row_sum[r]) / static_cast<double>(total);
                    double p_y = static_cast<double>(col_sum[c]) / static_cast<double>(total);
                    I_mut += p_xy * std::log2(p_xy / (p_x * p_y));
                }
            }
        }
        std::cout << "ENTROPY,1e" << exp << "," << total << ","
                  << std::fixed << std::setprecision(6) << H_v << "," << I_mut << ",0,0,0\n";
    }
}

// Pillar 3: 3n-1 Cycle Basins over 100,000 odd integers in [10^6, 10^6 + 200,000)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const u64 START_ODD = 1000001ULL;
    const u64 N_ODDS = 100000ULL;

    struct TData {
        u64 c1 = 0;    // reaches 1
        u64 c5 = 0;    // reaches {5, 7}
        u64 c17 = 0;   // reaches 17-cycle
        u64 other = 0; // >500 steps
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 i_start = (N_ODDS * static_cast<u64>(t)) / static_cast<u64>(threads);
            u64 i_end = (N_ODDS * static_cast<u64>(t + 1)) / static_cast<u64>(threads);
            for (u64 i = i_start; i < i_end; ++i) {
                u128 n = START_ODD + 2 * i;
                int k = 0;
                int basin = 0;
                while (k < 500) {
                    if (n == 1) { basin = 1; break; }
                    if (n == 5 || n == 7) { basin = 5; break; }
                    if (n == 17) { basin = 17; break; }
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n - 1;
                    n = m >> ctz128(m);
                    k++;
                }
                if (basin == 1) td[t].c1++;
                else if (basin == 5) td[t].c5++;
                else if (basin == 17) td[t].c17++;
                else td[t].other++;
            }
        });
    }
    for (auto& th : pool) th.join();

    u64 c1 = 0, c5 = 0, c17 = 0, other = 0;
    for (int t = 0; t < threads; ++t) {
        c1 += td[t].c1;
        c5 += td[t].c5;
        c17 += td[t].c17;
        other += td[t].other;
    }
    std::cout << "BASIN_3NM1,1e6," << N_ODDS << "," << c1 << "," << c5 << "," << c17 << "," << other << ",0\n";
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1();
    run_pillar2();
    run_pillar3();
    return 0;
}

// Topic 32: 2-Adic Cylinder Law, Martingale Peak Tail (alpha=1), and (3n+1, 5n+1, 7n+1) Phase Transition
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic32_cylinder_martingale_runner.cpp -o /tmp/topic32_runner
// Run:     /tmp/topic32_runner > data/topic32_cylinder_martingale_raw.csv

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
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

constexpr u128 MAX_SAFE_3N1 = (std::numeric_limits<u128>::max() - 1) / 7;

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

// Pillar 1: 2-Adic Cylinder Law & Conditional Residual Stopping Time (m=8)
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::vector<int> scales = {16, 24};

    for (int exp : scales) {
        // Track m=8 sum s = v1+...+v8 in [8..32]
        const int S_MAX = 33;
        struct ThreadData {
            std::array<u64, S_MAX> cnt{};
            std::array<double, S_MAX> sum_k_rem{};
            std::array<double, S_MAX> sum_k_rem2{};
            u64 overflows = 0;
        };
        std::vector<ThreadData> tdata(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t]() {
                u64 rng = 0x32100000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 977ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    int k = 0;
                    int s8 = 0;
                    bool ok = true;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) {
                            tdata[t].overflows++;
                            ok = false;
                            break;
                        }
                        u128 m = 3 * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        k++;
                        if (k <= 8) s8 += v;
                    }
                    if (ok && k >= 8 && s8 < S_MAX) {
                        double rem = static_cast<double>(k - 8);
                        tdata[t].cnt[s8]++;
                        tdata[t].sum_k_rem[s8] += rem;
                        tdata[t].sum_k_rem2[s8] += rem * rem;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<u64, S_MAX> cnt{};
        std::array<double, S_MAX> sum_k_rem{};
        std::array<double, S_MAX> sum_k_rem2{};
        u64 ov = 0;
        for (int t = 0; t < threads; ++t) {
            ov += tdata[t].overflows;
            for (int s = 8; s < S_MAX; ++s) {
                cnt[s] += tdata[t].cnt[s];
                sum_k_rem[s] += tdata[t].sum_k_rem[s];
                sum_k_rem2[s] += tdata[t].sum_k_rem2[s];
            }
        }
        for (int s = 10; s <= 24; ++s) {
            if (cnt[s] < 50) continue;
            double mean = sum_k_rem[s] / static_cast<double>(cnt[s]);
            double var = (sum_k_rem2[s] / static_cast<double>(cnt[s])) - mean * mean;
            double se = std::sqrt(std::max(0.0, var) / static_cast<double>(cnt[s]));
            std::cout << "CYLINDER,1e" << exp << "," << s << "," << cnt[s] << ","
                      << std::fixed << std::setprecision(5) << mean << "," << se << "," << ov << "\n";
        }
    }
}

// Pillar 2: Martingale Peak Tail P(M(n)/n > R) * R at 10^16 and 10^24
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const std::vector<std::pair<int, int>> configs = {{16, 400000}, {24, 200000}};
    const std::array<double, 7> R_vals = {5.0, 10.0, 25.0, 50.0, 100.0, 500.0, 1000.0};

    for (auto [exp, N_SAMPLES] : configs) {
        struct ThreadData {
            std::array<u64, 7> exceed{};
            u64 total = 0;
            u64 overflows = 0;
        };
        std::vector<ThreadData> tdata(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp, N_SAMPLES]() {
                u64 rng = 0x55550000ULL + static_cast<u64>(exp) * 3001ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n0 = sample_odd_in_decade(rng, exp);
                    u128 n = n0;
                    u128 max_n = n0;
                    bool ok = true;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) {
                            tdata[t].overflows++;
                            ok = false;
                            break;
                        }
                        u128 m = 3 * n + 1;
                        if (m > max_n) max_n = m;
                        int v = ctz128(m);
                        n = m >> v;
                    }
                    if (!ok) continue;
                    tdata[t].total++;
                    double ratio = static_cast<double>(max_n) / static_cast<double>(n0);
                    for (size_t j = 0; j < R_vals.size(); ++j) {
                        if (ratio > R_vals[j]) tdata[t].exceed[j]++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<u64, 7> exceed{};
        u64 total = 0, ov = 0;
        for (int t = 0; t < threads; ++t) {
            total += tdata[t].total;
            ov += tdata[t].overflows;
            for (size_t j = 0; j < R_vals.size(); ++j) exceed[j] += tdata[t].exceed[j];
        }
        for (size_t j = 0; j < R_vals.size(); ++j) {
            double p = static_cast<double>(exceed[j]) / static_cast<double>(total);
            double rp = R_vals[j] * p;
            std::cout << "PEAK_TAIL,1e" << exp << "," << static_cast<int>(R_vals[j]) << ","
                      << exceed[j] << "," << total << ","
                      << std::scientific << std::setprecision(6) << p << ","
                      << std::fixed << std::setprecision(5) << rp << "," << ov << "\n";
        }
    }
}

// Pillar 3: (3n+1, 5n+1, 7n+1) Phase Transition at 10^12 (100k orbits, K_max=150)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int EXP = 12;
    const int K_MAX = 150;
    const std::array<u64, 3> a_vals = {3, 5, 7};

    for (u64 a : a_vals) {
        struct ThreadData {
            u64 terminated = 0;
            u64 escaped = 0;
            u64 total_steps = 0;
            double sum_log_ratio = 0.0;
        };
        std::vector<ThreadData> tdata(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, a]() {
                u64 rng = 0x77770000ULL + a * 997ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n0 = sample_odd_in_decade(rng, EXP);
                    u128 n = n0;
                    int k = 0;
                    while (n > 1 && k < K_MAX) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = static_cast<u128>(a) * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        k++;
                    }
                    if (n == 1) {
                        tdata[t].terminated++;
                    } else {
                        tdata[t].escaped++;
                    }
                    tdata[t].total_steps += static_cast<u64>(k);
                    tdata[t].sum_log_ratio += std::log(static_cast<double>(n)) - std::log(static_cast<double>(n0));
                }
            });
        }
        for (auto& th : pool) th.join();

        u64 term = 0, esc = 0, steps = 0;
        double sum_lr = 0.0;
        for (int t = 0; t < threads; ++t) {
            term += tdata[t].terminated;
            esc += tdata[t].escaped;
            steps += tdata[t].total_steps;
            sum_lr += tdata[t].sum_log_ratio;
        }
        double p_esc = static_cast<double>(esc) / static_cast<double>(N_SAMPLES);
        double mu_emp = sum_lr / static_cast<double>(steps);
        double mu_theo = std::log(static_cast<double>(a) / 4.0);
        std::cout << "PHASE," << a << "n+1," << term << "," << esc << ","
                  << std::fixed << std::setprecision(5) << p_esc << ","
                  << std::setprecision(6) << mu_emp << "," << mu_theo << "\n";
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

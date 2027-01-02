// Topic 37: Benford's Law in 10^24 Bulk, Up/Down Run-Length Law, and 3n+d Glide Universality
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic37_benford_runs_glide_runner.cpp -o /tmp/topic37_runner
// Run:     /tmp/topic37_runner > data/topic37_benford_runs_glide_raw.csv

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

// Pillar 1 & 2: Benford's Law & Up/Down Run-Length Law in 10^24 Bulk
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;

    struct TData {
        std::array<u64, 10> benford{};
        u64 benford_tot = 0;
        std::array<u64, 8> run_len{}; // L=1..7, >=8
        u64 run_cnt = 0;
        u64 run_sum = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;

    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x37110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                int cur_dir = -1;
                int cur_len = 0;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    int d = leading_digit_u128(n);
                    td[t].benford[d]++;
                    td[t].benford_tot++;

                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    int dir = (v == 1) ? 1 : 0;
                    if (dir == cur_dir) {
                        cur_len++;
                    } else {
                        if (cur_len > 0) {
                            td[t].run_len[std::min(cur_len, 8) - 1]++;
                            td[t].run_cnt++;
                            td[t].run_sum += static_cast<u64>(cur_len);
                        }
                        cur_dir = dir;
                        cur_len = 1;
                    }
                }
                if (cur_len > 0) {
                    td[t].run_len[std::min(cur_len, 8) - 1]++;
                    td[t].run_cnt++;
                    td[t].run_sum += static_cast<u64>(cur_len);
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 10> benford{};
    u64 b_tot = 0;
    std::array<u64, 8> run_len{};
    u64 r_cnt = 0, r_sum = 0;
    for (int t = 0; t < threads; ++t) {
        b_tot += td[t].benford_tot;
        for (int d = 1; d <= 9; ++d) benford[d] += td[t].benford[d];
        r_cnt += td[t].run_cnt;
        r_sum += td[t].run_sum;
        for (int j = 0; j < 8; ++j) run_len[j] += td[t].run_len[j];
    }

    for (int d = 1; d <= 9; ++d) {
        double p_emp = static_cast<double>(benford[d]) / static_cast<double>(b_tot);
        double p_theo = std::log10(1.0 + 1.0 / static_cast<double>(d));
        std::cout << "BENFORD,d" << d << "," << b_tot << "," << benford[d] << ","
                  << std::fixed << std::setprecision(6) << p_emp << "," << p_theo << ",0,0\n";
    }
    double mean_run = static_cast<double>(r_sum) / static_cast<double>(r_cnt);
    for (int j = 0; j < 6; ++j) {
        double p_emp = static_cast<double>(run_len[j]) / static_cast<double>(r_cnt);
        double p_theo = std::pow(0.5, j + 1);
        std::cout << "RUNLEN,L" << (j + 1) << "," << r_cnt << "," << run_len[j] << ","
                  << std::fixed << std::setprecision(6) << p_emp << "," << p_theo << ","
                  << mean_run << ",0\n";
    }
}

// Pillar 3: 3n+d Glide-Time Universality at 10^16 (d in {1, 5, 7, 11, 13})
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const std::array<u64, 5> d_vals = {1, 5, 7, 11, 13};

    for (u64 d : d_vals) {
        struct TData {
            u64 cnt = 0;
            u64 g1 = 0;
            double sum_g = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x37330000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n0 = sample_odd_in_decade(rng, 16);
                    while (n0 % 3 == 0) n0 += 2;
                    u128 n = n0;
                    int k = 0;
                    while (n > d && k < 500) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + d;
                        n = m >> ctz128(m);
                        k++;
                        if (n < n0) {
                            td[t].cnt++;
                            td[t].sum_g += static_cast<double>(k);
                            if (k == 1) td[t].g1++;
                            break;
                        }
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        u64 cnt = 0, g1 = 0;
        double sg = 0.0;
        for (int t = 0; t < threads; ++t) {
            cnt += td[t].cnt;
            g1 += td[t].g1;
            sg += td[t].sum_g;
        }
        std::cout << "GLIDE_3ND,3n+" << d << "," << cnt << "," << g1 << ","
                  << std::fixed << std::setprecision(5) << (sg / static_cast<double>(cnt)) << ","
                  << (static_cast<double>(g1) / static_cast<double>(cnt)) << ",0,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

// Topic 46: 2-Adic KL Divergence (10^6->10^24), Step-vs-Traj Drift Gap, and 3n-1 Mod-12 Flip (10^12)
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic46_kl_drift_gap_runner.cpp -o /tmp/topic46_runner
// Run:     /tmp/topic46_runner > data/topic46_kl_drift_gap_raw.csv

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

// Pillar 1 & 2: KL Divergence & Step-vs-Traj Drift Gap across 10^6 -> 10^24
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const double LN2 = std::log(2.0);
    const double LN3 = std::log(3.0);

    for (int exp : {6, 12, 18, 24}) {
        struct TData {
            std::array<u64, 9> v_cnt{};
            u64 steps = 0;
            double sum_step_x = 0.0;
            double sum_traj_mu = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x46110000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, exp);
                    double sx_traj = 0.0;
                    int k = 0;
                    while (n > 1) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + 1;
                        int v = ctz128(m);
                        n = m >> v;
                        double x = LN3 - static_cast<double>(v) * LN2;
                        sx_traj += x;
                        td[t].sum_step_x += x;
                        td[t].v_cnt[std::min(v, 9) - 1]++;
                        td[t].steps++;
                        k++;
                    }
                    if (k > 0) td[t].sum_traj_mu += sx_traj / static_cast<double>(k);
                }
            });
        }
        for (auto& th : pool) th.join();

        std::array<u64, 9> v_cnt{};
        u64 steps = 0;
        double s_step = 0.0, s_traj = 0.0;
        for (int t = 0; t < threads; ++t) {
            steps += td[t].steps;
            s_step += td[t].sum_step_x;
            s_traj += td[t].sum_traj_mu;
            for (int j = 0; j < 9; ++j) v_cnt[j] += td[t].v_cnt[j];
        }
        double kl = 0.0;
        for (int j = 0; j < 9; ++j) {
            if (v_cnt[j] == 0) continue;
            double pe = static_cast<double>(v_cnt[j]) / static_cast<double>(steps);
            double pt = (j < 8) ? std::pow(0.5, j + 1) : std::pow(0.5, 8);
            kl += pe * std::log2(pe / pt);
        }
        double mu_step = s_step / static_cast<double>(steps);
        double mu_traj = s_traj / static_cast<double>(N_SAMPLES);
        std::cout << "KL_GAP,1e" << exp << "," << steps << ","
                  << std::scientific << std::setprecision(4) << kl << ","
                  << std::fixed << std::setprecision(6) << mu_step << "," << mu_traj << ","
                  << (mu_step - mu_traj) << ",0\n";
    }
}

// Pillar 3: 3n-1 Mod-12 Joint Stationary Law at 10^12 (100k odds, n > 10^6)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    struct TData {
        std::array<u64, 12> m12{};
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x46330000ULL + static_cast<u64>(t) * 733ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 12);
                while (n % 3 == 0) n += 2;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n - 1;
                    n = m >> ctz128(m);
                    td[t].m12[static_cast<size_t>(n % 12)]++;
                    td[t].tot++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<u64, 12> m12{};
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        tot += td[t].tot;
        for (int r = 0; r < 12; ++r) m12[r] += td[t].m12[r];
    }
    for (int r : {1, 5, 7, 11}) {
        double p = static_cast<double>(m12[r]) / static_cast<double>(tot);
        double pt = (r % 3 == 1) ? (1.0 / 3.0) : (1.0 / 6.0);
        std::cout << "MOD12_3NM1,r" << r << "," << tot << "," << m12[r] << ","
                  << std::fixed << std::setprecision(6) << p << "," << pt << ",0,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

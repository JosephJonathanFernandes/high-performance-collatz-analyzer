// Topic 47: Valuation Spectral Density S(omega) (10^24), Joint (n mod 3, v2) Independence, and (3n+1, 5n+1, 7n+1) Carry Fraction
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic47_spectrum_joint_carry_runner.cpp -o /tmp/topic47_runner
// Run:     /tmp/topic47_runner > data/topic47_spectrum_joint_carry_raw.csv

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

// Pillar 1 & 2: Spectral Density S(omega) & Joint (n mod 3, v2) Independence at 10^24
void run_pillar1_and_2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<double, 4> omegas = {M_PI / 4.0, M_PI / 2.0, 3.0 * M_PI / 4.0, M_PI};
    const std::array<const char*, 4> w_labels = {"pi/4", "pi/2", "3pi/4", "pi"};

    struct TData {
        std::array<double, 4> sum_pwr{};
        u64 n_orbits = 0;
        std::array<std::array<u64, 4>, 2> joint{}; // r in {1,2}, v in {1,2,3,>=4}
        u64 tot_steps = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;

    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x47110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                std::array<double, 4> re{}, im{};
                int len = 0;
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_7N1) break;
                    int r = static_cast<int>(n % 3);
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    if (r == 1 || r == 2) {
                        td[t].joint[r - 1][std::min(v, 4) - 1]++;
                        td[t].tot_steps++;
                    }
                    double dv = static_cast<double>(v) - 2.0;
                    for (size_t j = 0; j < 4; ++j) {
                        re[j] += dv * std::cos(omegas[j] * len);
                        im[j] -= dv * std::sin(omegas[j] * len);
                    }
                    n = m >> v;
                    len++;
                }
                if (len > 0) {
                    td[t].n_orbits++;
                    for (size_t j = 0; j < 4; ++j) {
                        td[t].sum_pwr[j] += (re[j] * re[j] + im[j] * im[j]) / static_cast<double>(len);
                    }
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    std::array<double, 4> sp{};
    u64 n_orb = 0, tot_s = 0;
    std::array<std::array<u64, 4>, 2> joint{};
    for (int t = 0; t < threads; ++t) {
        n_orb += td[t].n_orbits;
        tot_s += td[t].tot_steps;
        for (size_t j = 0; j < 4; ++j) sp[j] += td[t].sum_pwr[j];
        for (int r = 0; r < 2; ++r)
            for (int v = 0; v < 4; ++v) joint[r][v] += td[t].joint[r][v];
    }

    for (size_t j = 0; j < 4; ++j) {
        std::cout << "SPECTRUM," << w_labels[j] << "," << n_orb << ","
                  << std::fixed << std::setprecision(5) << (sp[j] / static_cast<double>(n_orb))
                  << ",2.00000,0,0,0\n";
    }

    std::array<u64, 2> r_sum{};
    std::array<u64, 4> c_sum{};
    for (int r = 0; r < 2; ++r)
        for (int v = 0; v < 4; ++v) {
            r_sum[r] += joint[r][v];
            c_sum[v] += joint[r][v];
        }
    double chi2 = 0.0;
    for (int r = 0; r < 2; ++r) {
        for (int v = 0; v < 4; ++v) {
            double exp_c = static_cast<double>(r_sum[r]) * static_cast<double>(c_sum[v]) / static_cast<double>(tot_s);
            double d = static_cast<double>(joint[r][v]) - exp_c;
            chi2 += (d * d) / exp_c;
        }
    }
    double z = (chi2 - 3.0) / std::sqrt(6.0);
    std::cout << "JOINT_MOD3,1e24," << tot_s << ",3," << std::fixed << std::setprecision(4)
              << chi2 << "," << z << ",0,0\n";
}

// Pillar 3: (3n+1, 5n+1, 7n+1) Carry-Bit Fraction at 10^12 (100k odds, K=60)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const int K_STEPS = 60;
    for (u64 a : {3ULL, 5ULL, 7ULL}) {
        struct TData {
            double scf = 0.0;
            u64 steps = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, a]() {
                u64 rng = 0x47330000ULL + a * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 12);
                    int k = 0;
                    while (n > 1 && k < K_STEPS && n <= MAX_SAFE_7N1) {
                        u128 b = (a - 1) * n + 1;
                        u128 m = a * n + 1;
                        u128 carries = (n ^ b ^ m) >> 1;
                        int c_bits = __builtin_popcountll(static_cast<u64>(carries)) +
                                     __builtin_popcountll(static_cast<u64>(carries >> 64));
                        int m_bits = 128 - (static_cast<u64>(m >> 64) ? __builtin_clzll(static_cast<u64>(m >> 64))
                                                                      : 64 + __builtin_clzll(static_cast<u64>(m)));
                        td[t].scf += static_cast<double>(c_bits) / static_cast<double>(m_bits);
                        td[t].steps++;
                        n = m >> ctz128(m);
                        k++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        double scf = 0.0;
        u64 steps = 0;
        for (int t = 0; t < threads; ++t) {
            scf += td[t].scf;
            steps += td[t].steps;
        }
        std::cout << "CARRY_AN1," << a << "n+1," << steps << "," << std::fixed << std::setprecision(6)
                  << (scf / static_cast<double>(steps)) << ",0,0,0,0\n";
    }
}

}  // namespace

int main() {
    std::cout << "section,label,param,col1,col2,col3,col4,col5\n";
    run_pillar1_and_2();
    run_pillar3();
    return 0;
}

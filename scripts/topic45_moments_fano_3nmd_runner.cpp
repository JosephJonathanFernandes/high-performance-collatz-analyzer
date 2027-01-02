// Topic 45: 2-Adic Valuation Moments (10^24), Wald Fano Factor Var(K)/E[K] (10^6->10^24), and 3n-d Bulk Drift
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic45_moments_fano_3nmd_runner.cpp -o /tmp/topic45_runner
// Run:     /tmp/topic45_runner > data/topic45_moments_fano_3nmd_raw.csv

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

// Pillar 1: 2-Adic Valuation Moments E[v], Var(v), E[2^-v] at 10^24 (200k odds, n > 10^6)
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    struct TData {
        double sv = 0.0, sv2 = 0.0, s2mv = 0.0;
        u64 tot = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x45110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n + 1;
                    int v = ctz128(m);
                    n = m >> v;
                    double dv = static_cast<double>(v);
                    td[t].sv += dv;
                    td[t].sv2 += dv * dv;
                    td[t].s2mv += std::ldexp(1.0, -v);
                    td[t].tot++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    double sv = 0.0, sv2 = 0.0, s2mv = 0.0;
    u64 tot = 0;
    for (int t = 0; t < threads; ++t) {
        sv += td[t].sv;
        sv2 += td[t].sv2;
        s2mv += td[t].s2mv;
        tot += td[t].tot;
    }
    double ev = sv / static_cast<double>(tot);
    double varv = (sv2 / static_cast<double>(tot)) - ev * ev;
    double e2mv = s2mv / static_cast<double>(tot);
    std::cout << "V2_MOMENTS,1e24," << tot << "," << std::fixed << std::setprecision(6)
              << ev << "," << varv << "," << e2mv << ",0,0\n";
}

// Pillar 2: Wald Fano Factor Var(K)/E[K] across 10^6 -> 10^24
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const double THEO_FANO = 2.0 / std::pow(2.0 - std::log2(3.0), 2);
    for (int exp : {6, 12, 18, 24}) {
        struct TData {
            double sk = 0.0, sk2 = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x45220000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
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
                    double dk = static_cast<double>(k);
                    td[t].sk += dk;
                    td[t].sk2 += dk * dk;
                }
            });
        }
        for (auto& th : pool) th.join();

        double sk = 0.0, sk2 = 0.0;
        for (int t = 0; t < threads; ++t) {
            sk += td[t].sk;
            sk2 += td[t].sk2;
        }
        double ek = sk / static_cast<double>(N_SAMPLES);
        double vark = (sk2 / static_cast<double>(N_SAMPLES)) - ek * ek;
        std::cout << "FANO,1e" << exp << "," << N_SAMPLES << "," << std::fixed << std::setprecision(4)
                  << (vark / ek) << "," << THEO_FANO << ",0,0,0\n";
    }
}

// Pillar 3: 3n-d (d in {1, 5, 7, 11}) Bulk Step-Drift at 10^12 (100k coprime orbits/d, n > 10^6)
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const double LN2 = std::log(2.0);
    const double LN3 = std::log(3.0);

    for (u64 d : {1ULL, 5ULL, 7ULL, 11ULL}) {
        struct TData {
            double sx = 0.0;
            u64 steps = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x45330000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 12);
                    while (n % 3 == 0) n += 2;
                    int k = 0;
                    while (n > 1000000ULL && k < 500) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n - d;
                        int v = ctz128(m);
                        n = m >> v;
                        td[t].sx += LN3 - static_cast<double>(v) * LN2;
                        td[t].steps++;
                        k++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        double sx = 0.0;
        u64 steps = 0;
        for (int t = 0; t < threads; ++t) {
            sx += td[t].sx;
            steps += td[t].steps;
        }
        std::cout << "DRIFT_3NMD,3n-" << d << "," << steps << "," << std::fixed << std::setprecision(6)
                  << (sx / static_cast<double>(steps)) << ",-0.287682,0,0,0\n";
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

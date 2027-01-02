// Topic 35: Mod-p Equidistribution (p=5,7,11,13) at 10^24, Orbit Coalescence, and 3n+d Mod-3 Flip
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic35_modp_coalescence_3nd_runner.cpp -o /tmp/topic35_runner
// Run:     /tmp/topic35_runner > data/topic35_modp_coalescence_3nd_raw.csv

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <thread>
#include <unordered_set>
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

// Pillar 1: Mod-p equidistribution (p in {5, 7, 11, 13}) in 10^24 bulk (n > 10^6)
void run_pillar1() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 200000;
    const std::array<int, 4> primes = {5, 7, 11, 13};

    struct TData {
        std::array<u64, 5> c5{};
        std::array<u64, 7> c7{};
        std::array<u64, 11> c11{};
        std::array<u64, 13> c13{};
        u64 total = 0;
    };
    std::vector<TData> td(threads);
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) {
        pool.emplace_back([&, t]() {
            u64 rng = 0x35110000ULL + static_cast<u64>(t) * 977ULL;
            int start = (N_SAMPLES * t) / threads;
            int end = (N_SAMPLES * (t + 1)) / threads;
            for (int i = start; i < end; ++i) {
                u128 n = sample_odd_in_decade(rng, 24);
                while (n > 1000000ULL) {
                    if (n > MAX_SAFE_3N1) break;
                    u128 m = 3 * n + 1;
                    n = m >> ctz128(m);
                    td[t].c5[static_cast<size_t>(n % 5)]++;
                    td[t].c7[static_cast<size_t>(n % 7)]++;
                    td[t].c11[static_cast<size_t>(n % 11)]++;
                    td[t].c13[static_cast<size_t>(n % 13)]++;
                    td[t].total++;
                }
            }
        });
    }
    for (auto& th : pool) th.join();

    u64 tot = 0;
    std::array<u64, 5> c5{};
    std::array<u64, 7> c7{};
    std::array<u64, 11> c11{};
    std::array<u64, 13> c13{};
    for (int t = 0; t < threads; ++t) {
        tot += td[t].total;
        for (int j = 0; j < 5; ++j) c5[j] += td[t].c5[j];
        for (int j = 0; j < 7; ++j) c7[j] += td[t].c7[j];
        for (int j = 0; j < 11; ++j) c11[j] += td[t].c11[j];
        for (int j = 0; j < 13; ++j) c13[j] += td[t].c13[j];
    }

    auto report_chi2 = [&](int p, const u64* arr) {
        double exp_c = static_cast<double>(tot) / static_cast<double>(p);
        double chi2 = 0.0;
        for (int j = 0; j < p; ++j) {
            double d = static_cast<double>(arr[j]) - exp_c;
            chi2 += (d * d) / exp_c;
        }
        double df = static_cast<double>(p - 1);
        double z = (chi2 - df) / std::sqrt(2.0 * df);
        std::cout << "MODP,p" << p << "," << tot << "," << (p - 1) << ","
                  << std::fixed << std::setprecision(4) << chi2 << "," << z << ",0,0\n";
    };
    report_chi2(primes[0], c5.data());
    report_chi2(primes[1], c7.data());
    report_chi2(primes[2], c11.data());
    report_chi2(primes[3], c13.data());
}

// Pillar 2: Orbit Coalescence above 10^3 across 10^6, 10^12, 10^18 (50,000 pairs/scale)
void run_pillar2() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_PAIRS = 50000;
    for (int exp : {6, 12, 18}) {
        struct TData {
            u64 coll_above_1k = 0;
            double sum_log_coll = 0.0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, exp]() {
                u64 rng = 0x35220000ULL + static_cast<u64>(exp) * 1009ULL + static_cast<u64>(t) * 613ULL;
                int start = (N_PAIRS * t) / threads;
                int end = (N_PAIRS * (t + 1)) / threads;
                std::vector<u64> path1;
                path1.reserve(256);
                for (int i = start; i < end; ++i) {
                    u128 n1 = sample_odd_in_decade(rng, exp);
                    u128 n2 = sample_odd_in_decade(rng, exp);
                    path1.clear();
                    while (n1 > 1000ULL) {
                        if (n1 > MAX_SAFE_3N1) break;
                        if (n1 <= std::numeric_limits<u64>::max()) path1.push_back(static_cast<u64>(n1));
                        u128 m = 3 * n1 + 1;
                        n1 = m >> ctz128(m);
                    }
                    std::sort(path1.begin(), path1.end());
                    while (n2 > 1000ULL) {
                        if (n2 > MAX_SAFE_3N1) break;
                        if (n2 <= std::numeric_limits<u64>::max()) {
                            u64 v = static_cast<u64>(n2);
                            if (std::binary_search(path1.begin(), path1.end(), v)) {
                                td[t].coll_above_1k++;
                                td[t].sum_log_coll += std::log10(static_cast<double>(v));
                                break;
                            }
                        }
                        u128 m = 3 * n2 + 1;
                        n2 = m >> ctz128(m);
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        u64 coll = 0;
        double slc = 0.0;
        for (int t = 0; t < threads; ++t) {
            coll += td[t].coll_above_1k;
            slc += td[t].sum_log_coll;
        }
        double frac = static_cast<double>(coll) / static_cast<double>(N_PAIRS);
        double mean_log = coll > 0 ? slc / static_cast<double>(coll) : 0.0;
        std::cout << "COALESCE,1e" << exp << "," << N_PAIRS << "," << coll << ","
                  << std::fixed << std::setprecision(5) << frac << "," << mean_log << ",0,0\n";
    }
}

// Pillar 3: 3n+d (d in {1, 5, 7, 11, 13}) Mod-3 (1/3, 2/3) Flip at 10^16
void run_pillar3() {
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    const int N_SAMPLES = 100000;
    const std::array<u64, 5> d_vals = {1, 5, 7, 11, 13};

    for (u64 d : d_vals) {
        struct TData {
            u64 c1 = 0, c2 = 0, tot = 0;
        };
        std::vector<TData> td(threads);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t, d]() {
                u64 rng = 0x35330000ULL + d * 997ULL + static_cast<u64>(t) * 733ULL;
                int start = (N_SAMPLES * t) / threads;
                int end = (N_SAMPLES * (t + 1)) / threads;
                for (int i = start; i < end; ++i) {
                    u128 n = sample_odd_in_decade(rng, 16);
                    while (n % 3 == 0) n += 2;
                    int k = 0;
                    while (n > 1000000ULL && k < 500) {
                        if (n > MAX_SAFE_3N1) break;
                        u128 m = 3 * n + d;
                        n = m >> ctz128(m);
                        int r = static_cast<int>(n % 3);
                        if (r == 1) td[t].c1++;
                        else if (r == 2) td[t].c2++;
                        td[t].tot++;
                        k++;
                    }
                }
            });
        }
        for (auto& th : pool) th.join();

        u64 c1 = 0, c2 = 0, tot = 0;
        for (int t = 0; t < threads; ++t) {
            c1 += td[t].c1;
            c2 += td[t].c2;
            tot += td[t].tot;
        }
        double p1 = static_cast<double>(c1) / static_cast<double>(tot);
        double p2 = static_cast<double>(c2) / static_cast<double>(tot);
        std::cout << "MOD3_3ND,3n+" << d << "," << tot << "," << (d % 3) << ","
                  << std::fixed << std::setprecision(6) << p1 << "," << p2 << ",0,0\n";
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

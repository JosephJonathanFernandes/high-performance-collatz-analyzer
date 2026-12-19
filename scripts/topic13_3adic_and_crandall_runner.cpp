// Topic 13: Tao's 3-Adic Syracuse Stationary Measure (mod 3..243) & m-Step
// Relaxation, 3n-1 Three-Basin Invariance & Cumulants, and 5n+1 Supercritical
// Cramér-Lundberg Capture Scaling (theta* = -0.34908136).
//
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic13_3adic_and_crandall_runner.cpp -o /tmp/topic13_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

namespace {

__extension__ using u128 = unsigned __int128;

constexpr uint64_t BULK_THRESH = 10000ULL;
constexpr int MOD243 = 243;
constexpr int MOD27 = 27;
constexpr int MAX_RELAX_K = 6;
constexpr int MAX_K_BIN = 8192;

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline int ctz_u128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

// Experiment 1: 3-adic stationary distribution (mod 243, bulk n > 10^4, step >= 5)
// and step-by-step relaxation (mod 27 for k = 0..6) at 10^15
struct ThreeAdicAcc {
    uint64_t bulk_steps = 0;
    std::array<uint64_t, MOD243> hist243{};
    std::array<std::array<uint64_t, MOD27>, MAX_RELAX_K + 1> relax27{};
    std::array<uint64_t, MAX_RELAX_K + 1> relax_cnt{};

    void merge(const ThreeAdicAcc& o) {
        bulk_steps += o.bulk_steps;
        for (int r = 0; r < MOD243; ++r) hist243[static_cast<size_t>(r)] += o.hist243[static_cast<size_t>(r)];
        for (int k = 0; k <= MAX_RELAX_K; ++k) {
            relax_cnt[static_cast<size_t>(k)] += o.relax_cnt[static_cast<size_t>(k)];
            for (int r = 0; r < MOD27; ++r) {
                relax27[static_cast<size_t>(k)][static_cast<size_t>(r)] +=
                    o.relax27[static_cast<size_t>(k)][static_cast<size_t>(r)];
            }
        }
    }
};

void run_3adic_experiment(uint64_t lo, uint64_t hi, uint64_t sample_count,
                          uint64_t seed, unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<ThreeAdicAcc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= sample_count) break;
        uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& a = accs[t];
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t h = splitmix64(seed + i);
                uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                uint64_t n = lo + 2 * off;
                u128 cur = n;
                int step = 0;
                while (cur != 1) {
                    if (step <= MAX_RELAX_K) {
                        uint64_t r27 = static_cast<uint64_t>(cur % MOD27);
                        a.relax27[static_cast<size_t>(step)][static_cast<size_t>(r27)]++;
                        a.relax_cnt[static_cast<size_t>(step)]++;
                    }
                    if (step >= 5 && cur > BULK_THRESH) {
                        uint64_t r243 = static_cast<uint64_t>(cur % MOD243);
                        a.hist243[static_cast<size_t>(r243)]++;
                        a.bulk_steps++;
                    }
                    u128 nxt = cur * 3 + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    step++;
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    ThreeAdicAcc tot;
    for (const auto& a : accs) tot.merge(a);

    std::cout << "THREEADIC_BULK," << tot.bulk_steps;
    for (int r = 0; r < MOD243; ++r) std::cout << "," << tot.hist243[static_cast<size_t>(r)];
    std::cout << "\n";

    for (int k = 0; k <= MAX_RELAX_K; ++k) {
        std::cout << "THREEADIC_RELAX," << k << "," << tot.relax_cnt[static_cast<size_t>(k)];
        for (int r = 0; r < MOD27; ++r) {
            std::cout << "," << tot.relax27[static_cast<size_t>(k)][static_cast<size_t>(r)];
        }
        std::cout << "\n";
    }
}

// Experiment 2: 3n - 1 Three-Basin Invariance & Bulk Cumulants (10^6 -> 10^16)
inline int classify_3nm1_cycle(u128 x) {
    if (x == 1) return 0;                                         // {1}
    if (x == 5 || x == 7) return 1;                               // {5, 7}
    if (x == 17 || x == 25 || x == 37 || x == 41 || x == 55 || x == 61 || x == 91) return 2;
    return -1;
}

struct ThreeNm1Acc {
    uint64_t count = 0;
    std::array<uint64_t, 4> basin{};  // 0:{1}, 1:{5,7}, 2:{17..91}, 3:other/timeout
    long double sum_ln_n = 0.0L;
    std::vector<uint64_t> hist_K;

    ThreeNm1Acc() : hist_K(MAX_K_BIN, 0) {}

    void merge(const ThreeNm1Acc& o) {
        count += o.count;
        for (size_t i = 0; i < 4; ++i) basin[i] += o.basin[i];
        sum_ln_n += o.sum_ln_n;
        for (size_t b = 0; b < MAX_K_BIN; ++b) hist_K[b] += o.hist_K[b];
    }
};

void run_3nm1_experiment(const std::string& label, uint64_t lo, uint64_t hi,
                         uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<ThreeNm1Acc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= sample_count) break;
        uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& a = accs[t];
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t h = splitmix64(seed + i);
                uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                uint64_t n = lo + 2 * off;
                u128 cur = n;
                uint64_t K = 0;
                int cyc = -1;
                while (K < 10000) {
                    cyc = classify_3nm1_cycle(cur);
                    if (cyc >= 0) break;
                    u128 nxt = cur * 3 - 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    K++;
                }
                a.count++;
                a.sum_ln_n += std::log(static_cast<long double>(n));
                a.basin[static_cast<size_t>(cyc >= 0 ? cyc : 3)]++;
                size_t bin = (K < static_cast<uint64_t>(MAX_K_BIN))
                                 ? static_cast<size_t>(K)
                                 : static_cast<size_t>(MAX_K_BIN - 1);
                a.hist_K[bin]++;
            }
        });
    }
    for (auto& th : threads) th.join();

    ThreeNm1Acc tot;
    for (const auto& a : accs) tot.merge(a);

    long double N = static_cast<long double>(tot.count);
    long double mean_ln = tot.sum_ln_n / N;
    long double mean_K = 0.0L;
    for (size_t k = 0; k < MAX_K_BIN; ++k) {
        if (tot.hist_K[k] != 0) mean_K += static_cast<long double>(tot.hist_K[k]) * k;
    }
    mean_K /= N;
    long double m2 = 0.0L, m3 = 0.0L;
    for (size_t k = 0; k < MAX_K_BIN; ++k) {
        if (tot.hist_K[k] != 0) {
            long double d = static_cast<long double>(k) - mean_K;
            long double w = static_cast<long double>(tot.hist_K[k]);
            m2 += w * d * d;
            m3 += w * d * d * d;
        }
    }
    m2 /= N;
    m3 /= N;

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "THREENM1," << label << "," << static_cast<double>(mean_ln) << "," << tot.count
              << "," << tot.basin[0] << "," << tot.basin[1] << "," << tot.basin[2] << "," << tot.basin[3]
              << "," << static_cast<double>(mean_K) << "," << static_cast<double>(m2)
              << "," << static_cast<double>(m3) << "\n";
}

// Experiment 3: 5n + 1 Supercritical Cramér-Lundberg Capture Scaling
inline int classify_5np1_cycle(u128 x) {
    if (x == 1 || x == 3) return 0;              // {1, 3}
    if (x == 13 || x == 33 || x == 83) return 1; // {13, 33, 83}
    if (x == 17 || x == 27 || x == 43) return 2; // {17, 27, 43}
    return -1;
}

struct FiveNp1Acc {
    uint64_t count = 0;
    std::array<uint64_t, 3> captured{};
    uint64_t hit_le100 = 0;
    uint64_t escaped = 0;
    uint64_t timeout = 0;
    long double sum_ln_n = 0.0L;

    void merge(const FiveNp1Acc& o) {
        count += o.count;
        for (size_t i = 0; i < 3; ++i) captured[i] += o.captured[i];
        hit_le100 += o.hit_le100;
        escaped += o.escaped;
        timeout += o.timeout;
        sum_ln_n += o.sum_ln_n;
    }
};

void run_5np1_experiment(const std::string& label, bool uniform, uint64_t lo, uint64_t hi,
                         uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    const u128 ESCAPE_CAP = (static_cast<u128>(1) << 110);
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    uint64_t total_items = uniform ? sample_count : odd_span;
    std::vector<FiveNp1Acc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (total_items + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= total_items) break;
        uint64_t e = std::min(total_items - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& a = accs[t];
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t n = 0;
                if (!uniform) {
                    n = lo + 2 * i;
                } else {
                    uint64_t h = splitmix64(seed + i);
                    uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                    n = lo + 2 * off;
                }
                u128 cur = n;
                bool low100 = false;
                int cyc = -1;
                bool esc = false;
                for (int step = 0; step < 4000; ++step) {
                    if (cur <= 100) low100 = true;
                    cyc = classify_5np1_cycle(cur);
                    if (cyc >= 0) break;
                    if (cur > ESCAPE_CAP) {
                        esc = true;
                        break;
                    }
                    u128 nxt = cur * 5 + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                }
                a.count++;
                a.sum_ln_n += std::log(static_cast<long double>(n));
                if (low100) a.hit_le100++;
                if (cyc >= 0) {
                    a.captured[static_cast<size_t>(cyc)]++;
                } else if (esc) {
                    a.escaped++;
                } else {
                    a.timeout++;
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    FiveNp1Acc tot;
    for (const auto& a : accs) tot.merge(a);

    uint64_t cap_tot = tot.captured[0] + tot.captured[1] + tot.captured[2];
    std::cout << std::fixed << std::setprecision(10);
    std::cout << "FIVENP1," << label << "," << lo << "," << hi << ","
              << static_cast<double>(tot.sum_ln_n / tot.count) << "," << tot.count << ","
              << cap_tot << "," << tot.captured[0] << "," << tot.captured[1] << "," << tot.captured[2]
              << "," << tot.hit_le100 << "," << tot.escaped << "," << tot.timeout << "\n";
}

}  // namespace

int main() {
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 2;

    // 1. Tao's 3-adic stationary measure (1M uniform odds at 10^15 -> ~95M bulk steps)
    run_3adic_experiment(1000000000000001ULL, 1999999999999999ULL, 1000000ULL, 515ULL, num_threads);

    // 2. 3n - 1 Three-basin invariance & bulk cumulants (500k uniform odds each, 10^6 -> 10^16)
    run_3nm1_experiment("1e6",  1000001ULL,           1999999ULL,           500000ULL, 606ULL, num_threads);
    run_3nm1_experiment("1e8",  100000001ULL,         199999999ULL,         500000ULL, 608ULL, num_threads);
    run_3nm1_experiment("1e10", 10000000001ULL,       19999999999ULL,       500000ULL, 610ULL, num_threads);
    run_3nm1_experiment("1e12", 1000000000001ULL,     1999999999999ULL,     500000ULL, 612ULL, num_threads);
    run_3nm1_experiment("1e14", 100000000000001ULL,   199999999999999ULL,   500000ULL, 614ULL, num_threads);
    run_3nm1_experiment("1e16", 10000000000000001ULL, 19999999999999999ULL, 500000ULL, 616ULL, num_threads);

    // 3. 5n + 1 Supercritical Cramér-Lundberg capture scaling (10^4 -> 10^9)
    run_5np1_experiment("1e4", false,       10001ULL,       19999ULL,      0ULL, 704ULL, num_threads);
    run_5np1_experiment("1e5", false,      100001ULL,      199999ULL,      0ULL, 705ULL, num_threads);
    run_5np1_experiment("1e6", true,      1000001ULL,     1999999ULL, 200000ULL, 706ULL, num_threads);
    run_5np1_experiment("1e7", true,     10000001ULL,    19999999ULL, 200000ULL, 707ULL, num_threads);
    run_5np1_experiment("1e8", true,    100000001ULL,   199999999ULL, 200000ULL, 708ULL, num_threads);
    run_5np1_experiment("1e9", true,   1000000001ULL,  1999999999ULL, 200000ULL, 709ULL, num_threads);

    return 0;
}

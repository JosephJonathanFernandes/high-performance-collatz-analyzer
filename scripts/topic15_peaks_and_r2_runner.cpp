// Topic 15: Exact Zipf Peak-Excursion Law P(max S^k(n) / n > R) ~ C_peak * R^{-1}
// across 6 decades of R (5M trajectories at 10^15) AND Exact 2-Adic Bayes-Optimal
// Stopping-Time Predictability Frontier R^2(k; N) = (1 - log2(3)/2) * k / log2(N).
//
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic15_peaks_and_r2_runner.cpp -o /tmp/topic15_runner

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

// Experiment 1: Exact Peak-Excursion Survival Tail P(max_odd S^k(n) / n > R)
constexpr std::array<uint64_t, 16> R_THRESH = {
    2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000,
    10000, 20000, 50000, 100000, 1000000
};

struct PeakAcc {
    uint64_t count = 0;
    std::array<uint64_t, R_THRESH.size()> exceed_odd{};  // max odd iterate S^k(n) > R * n
    std::array<uint64_t, R_THRESH.size()> exceed_raw{};  // max raw 3*S^k(n)+1 > R * n
    double max_ratio_odd = 0.0;
    uint64_t max_ratio_n = 0;

    void merge(const PeakAcc& o) {
        count += o.count;
        for (size_t i = 0; i < R_THRESH.size(); ++i) {
            exceed_odd[i] += o.exceed_odd[i];
            exceed_raw[i] += o.exceed_raw[i];
        }
        if (o.max_ratio_odd > max_ratio_odd) {
            max_ratio_odd = o.max_ratio_odd;
            max_ratio_n = o.max_ratio_n;
        }
    }
};

void run_peak_experiment(const std::string& label, uint64_t lo, uint64_t hi,
                         uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<PeakAcc> accs(num_threads);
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
                u128 start = n;
                u128 cur = n;
                u128 max_odd = n;
                u128 max_raw = n;
                while (cur != 1) {
                    u128 nxt = cur * 3 + 1;
                    if (nxt > max_raw) max_raw = nxt;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    if (cur > max_odd) max_odd = cur;
                }
                a.count++;
                for (size_t j = 0; j < R_THRESH.size(); ++j) {
                    u128 bound = start * static_cast<u128>(R_THRESH[j]);
                    if (max_odd > bound) a.exceed_odd[j]++;
                    if (max_raw > bound) a.exceed_raw[j]++;
                }
                double ratio = static_cast<double>(max_odd) / static_cast<double>(n);
                if (ratio > a.max_ratio_odd) {
                    a.max_ratio_odd = ratio;
                    a.max_ratio_n = n;
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    PeakAcc tot;
    for (const auto& a : accs) tot.merge(a);

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "PEAK_META," << label << "," << tot.count << "," << tot.max_ratio_odd << "," << tot.max_ratio_n << "\n";
    for (size_t j = 0; j < R_THRESH.size(); ++j) {
        std::cout << "PEAK_TAIL," << label << "," << R_THRESH[j] << "," << tot.count
                  << "," << tot.exceed_odd[j] << "," << tot.exceed_raw[j] << "\n";
    }
}

// Experiment 2: Exact Bayes-Optimal R^2(k; N) = Var(E[K | n mod 2^k]) / Var(K)
// Using exact ANOVA unbiased variance-component estimator across all 2^(k-1) odd classes
// for k in {2, 4, 6, 8, 10, 12, 14, 16}.
constexpr int MAX_K_BITS = 16;
constexpr size_t NUM_ODD_CLASSES = 1ULL << (MAX_K_BITS - 1);  // 32,768 odd classes mod 2^16

struct ClassAcc {
    uint64_t count = 0;
    uint64_t sum_K = 0;
    uint64_t sum_K2 = 0;
};

void run_r2_frontier(const std::string& label, uint64_t lo, uint64_t hi,
                     uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<std::vector<ClassAcc>> per_thread(num_threads, std::vector<ClassAcc>(NUM_ODD_CLASSES));
    std::vector<long double> sum_log2(num_threads, 0.0L);
    std::vector<std::thread> threads;
    uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= sample_count) break;
        uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& vec = per_thread[t];
            long double sl2 = 0.0L;
            constexpr uint64_t MASK = (1ULL << MAX_K_BITS) - 1;
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t h = splitmix64(seed + i);
                uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                uint64_t n = lo + 2 * off;
                sl2 += std::log2(static_cast<long double>(n));

                u128 cur = n;
                uint64_t K = 0;
                while (cur != 1) {
                    u128 nxt = cur * 3 + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    K++;
                }
                size_t cls = static_cast<size_t>((n & MASK) >> 1);
                vec[cls].count++;
                vec[cls].sum_K += K;
                vec[cls].sum_K2 += K * K;
            }
            sum_log2[t] = sl2;
        });
    }
    for (auto& th : threads) th.join();

    std::vector<ClassAcc> agg(NUM_ODD_CLASSES);
    long double tot_log2 = 0.0L;
    uint64_t tot_N = 0;
    long double tot_K = 0.0L, tot_K2 = 0.0L;
    for (unsigned int t = 0; t < num_threads; ++t) {
        tot_log2 += sum_log2[t];
        for (size_t c = 0; c < NUM_ODD_CLASSES; ++c) {
            agg[c].count += per_thread[t][c].count;
            agg[c].sum_K += per_thread[t][c].sum_K;
            agg[c].sum_K2 += per_thread[t][c].sum_K2;
        }
    }
    for (size_t c = 0; c < NUM_ODD_CLASSES; ++c) {
        tot_N += agg[c].count;
        tot_K += static_cast<long double>(agg[c].sum_K);
        tot_K2 += static_cast<long double>(agg[c].sum_K2);
    }
    double mean_log2_n = static_cast<double>(tot_log2 / tot_N);
    long double grand_mean = tot_K / tot_N;
    long double total_var = (tot_K2 / tot_N) - grand_mean * grand_mean;

    // Fold 2^16 classes down to k in {2, 4, 6, 8, 10, 12, 14, 16}
    for (int k : {2, 4, 6, 8, 10, 12, 14, 16}) {
        size_t num_cls = 1ULL << (k - 1);
        size_t mask = num_cls - 1;
        std::vector<ClassAcc> folded(num_cls);
        for (size_t c = 0; c < NUM_ODD_CLASSES; ++c) {
            size_t fc = c & mask;
            folded[fc].count += agg[c].count;
            folded[fc].sum_K += agg[c].sum_K;
            folded[fc].sum_K2 += agg[c].sum_K2;
        }
        // Raw R^2 = SS_between / SS_total
        // Unbiased ANOVA R^2 = (MS_between - MS_within) / (MS_between + (n0 - 1)*MS_within)
        // Equivalently: Var_between_unbiased = SS_between/N - (G - 1)/N * MS_within
        long double ss_between = 0.0L;
        long double ss_within = 0.0L;
        uint64_t active_g = 0;
        for (size_t fc = 0; fc < num_cls; ++fc) {
            if (folded[fc].count == 0) continue;
            active_g++;
            long double nc = static_cast<long double>(folded[fc].count);
            long double mc = static_cast<long double>(folded[fc].sum_K) / nc;
            ss_between += nc * (mc - grand_mean) * (mc - grand_mean);
            ss_within += static_cast<long double>(folded[fc].sum_K2) - nc * mc * mc;
        }
        long double ss_total = total_var * tot_N;
        long double r2_raw = ss_between / ss_total;
        long double ms_within = ss_within / static_cast<long double>(tot_N - active_g);
        long double var_between_unb = (ss_between - static_cast<long double>(active_g - 1) * ms_within) / static_cast<long double>(tot_N);
        long double r2_unb = var_between_unb / total_var;

        std::cout << std::fixed << std::setprecision(10);
        std::cout << "R2_FRONTIER," << label << "," << mean_log2_n << "," << k << "," << tot_N
                  << "," << static_cast<double>(r2_raw) << "," << static_cast<double>(r2_unb) << "\n";
    }
}

}  // namespace

int main() {
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 2;

    // 1. Exact Zipf Peak-Excursion Law (5M uniform odds at 10^15 + 2M at 10^10)
    run_peak_experiment("1e10", 10000000001ULL,      19999999999ULL,      2000000ULL, 1510ULL, num_threads);
    run_peak_experiment("1e15", 1000000000000001ULL, 1999999999999999ULL, 5000000ULL, 1515ULL, num_threads);

    // 2. Exact 2-Adic Bayes-Optimal R^2(k; N) Frontier (4M uniform odds each at 10^8, 10^12, 10^16)
    run_r2_frontier("1e8",  100000001ULL,         199999999ULL,         4000000ULL, 1608ULL, num_threads);
    run_r2_frontier("1e12", 1000000000001ULL,     1999999999999ULL,     4000000ULL, 1612ULL, num_threads);
    run_r2_frontier("1e16", 10000000000000001ULL, 19999999999999999ULL, 4000000ULL, 1616ULL, num_threads);

    return 0;
}

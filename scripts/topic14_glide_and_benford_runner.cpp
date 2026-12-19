// Topic 14: Exact Terras-Everett Glide (First-Descent Stopping Time) Census
// across 10^6 -> 10^16 AND Multi-Base Benford Fourier-Mode Contraction
// (Bases 3, 4, 8, 10, 16) at 10^15.
//
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic14_glide_and_benford_runner.cpp -o /tmp/topic14_runner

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

constexpr int MAX_GLIDE_BIN = 512;
constexpr int MAX_BENF_K = 12;
constexpr uint64_t BULK_THRESH = 10000ULL;
constexpr std::array<int, 5> BASES = {3, 4, 8, 10, 16};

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

inline double log_u128(u128 x) {
    return std::log(static_cast<double>(x));
}

// Experiment 1: Exact Terras-Everett Glide Stopping Time tau(n) = min{k >= 1 : S^k(n) < n}
struct GlideAcc {
    uint64_t count = 0;
    uint64_t max_tau = 0;
    uint64_t max_tau_n = 0;
    std::array<uint64_t, MAX_GLIDE_BIN> hist{};

    void merge(const GlideAcc& o) {
        count += o.count;
        if (o.max_tau > max_tau || (o.max_tau == max_tau && o.max_tau_n < max_tau_n)) {
            max_tau = o.max_tau;
            max_tau_n = o.max_tau_n;
        }
        for (size_t i = 0; i < MAX_GLIDE_BIN; ++i) hist[i] += o.hist[i];
    }
};

void run_glide_experiment(const std::string& label, uint64_t lo, uint64_t hi,
                          uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<GlideAcc> accs(num_threads);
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
                uint64_t tau = 0;
                while (true) {
                    u128 nxt = cur * 3 + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    tau++;
                    if (cur < start) break;
                }
                a.count++;
                size_t bin = (tau < static_cast<uint64_t>(MAX_GLIDE_BIN))
                                 ? static_cast<size_t>(tau)
                                 : static_cast<size_t>(MAX_GLIDE_BIN - 1);
                a.hist[bin]++;
                if (tau > a.max_tau) {
                    a.max_tau = tau;
                    a.max_tau_n = n;
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    GlideAcc tot;
    for (const auto& a : accs) tot.merge(a);

    std::cout << "GLIDE," << label << "," << tot.count << "," << tot.max_tau << "," << tot.max_tau_n;
    for (int k = 1; k <= 120; ++k) {
        std::cout << "," << tot.hist[static_cast<size_t>(k)];
    }
    // Tail count k > 120
    uint64_t tail = 0;
    for (int k = 121; k < MAX_GLIDE_BIN; ++k) tail += tot.hist[static_cast<size_t>(k)];
    std::cout << "," << tail << "\n";
}

// Experiment 2: Multi-base Benford 1st Fourier mode F_1^(B)(k) (k = 0..12)
// and steady-state bulk leading-digit histograms (Bases 3, 4, 8, 10, 16)
struct BenfAcc {
    std::array<uint64_t, MAX_BENF_K + 1> step_cnt{};
    std::array<std::array<double, MAX_BENF_K + 1>, 5> sum_cos{};
    std::array<std::array<double, MAX_BENF_K + 1>, 5> sum_sin{};
    uint64_t bulk_cnt = 0;
    std::array<std::array<uint64_t, 16>, 5> bulk_digits{};

    void merge(const BenfAcc& o) {
        for (int k = 0; k <= MAX_BENF_K; ++k) {
            step_cnt[static_cast<size_t>(k)] += o.step_cnt[static_cast<size_t>(k)];
            for (size_t b = 0; b < 5; ++b) {
                sum_cos[b][static_cast<size_t>(k)] += o.sum_cos[b][static_cast<size_t>(k)];
                sum_sin[b][static_cast<size_t>(k)] += o.sum_sin[b][static_cast<size_t>(k)];
            }
        }
        bulk_cnt += o.bulk_cnt;
        for (size_t b = 0; b < 5; ++b) {
            for (size_t d = 0; d < 16; ++d) bulk_digits[b][d] += o.bulk_digits[b][d];
        }
    }
};

void run_benford_experiment(uint64_t lo, uint64_t hi, uint64_t sample_count,
                            uint64_t seed, unsigned int num_threads) {
    constexpr double TWO_PI = 6.283185307179586476925286766559;
    std::array<double, 5> inv_lnB{};
    for (size_t b = 0; b < 5; ++b) inv_lnB[b] = 1.0 / std::log(static_cast<double>(BASES[b]));

    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<BenfAcc> accs(num_threads);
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
                    if (step <= MAX_BENF_K) {
                        double lx = log_u128(cur);
                        a.step_cnt[static_cast<size_t>(step)]++;
                        for (size_t b = 0; b < 5; ++b) {
                            double ang = TWO_PI * lx * inv_lnB[b];
                            a.sum_cos[b][static_cast<size_t>(step)] += std::cos(ang);
                            a.sum_sin[b][static_cast<size_t>(step)] += std::sin(ang);
                        }
                    } else if (cur > BULK_THRESH) {
                        double lx = log_u128(cur);
                        a.bulk_cnt++;
                        for (size_t b = 0; b < 5; ++b) {
                            double lb = lx * inv_lnB[b];
                            double frac = lb - std::floor(lb);
                            int d = static_cast<int>(std::floor(std::pow(static_cast<double>(BASES[b]), frac)));
                            if (d < 1) d = 1;
                            if (d >= BASES[b]) d = BASES[b] - 1;
                            a.bulk_digits[b][static_cast<size_t>(d)]++;
                        }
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

    BenfAcc tot;
    for (const auto& a : accs) tot.merge(a);

    std::cout << std::fixed << std::setprecision(10);
    for (size_t b = 0; b < 5; ++b) {
        std::cout << "BENF_FOURIER," << BASES[b];
        for (int k = 0; k <= MAX_BENF_K; ++k) {
            double cnt = static_cast<double>(tot.step_cnt[static_cast<size_t>(k)]);
            double re = tot.sum_cos[b][static_cast<size_t>(k)] / cnt;
            double im = tot.sum_sin[b][static_cast<size_t>(k)] / cnt;
            double mag = std::sqrt(re * re + im * im);
            std::cout << "," << mag;
        }
        std::cout << "\n";
    }
    for (size_t b = 0; b < 5; ++b) {
        std::cout << "BENF_BULK," << BASES[b] << "," << tot.bulk_cnt;
        for (int d = 1; d < BASES[b]; ++d) {
            std::cout << "," << tot.bulk_digits[b][static_cast<size_t>(d)];
        }
        std::cout << "\n";
    }
}

}  // namespace

int main() {
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 2;

    // 1. Terras-Everett Glide census (2M uniform odd integers each at 10^6, 10^10, 10^15)
    run_glide_experiment("1e6",  1000001ULL,          1999999ULL,          2000000ULL, 806ULL, num_threads);
    run_glide_experiment("1e10", 10000000001ULL,      19999999999ULL,      2000000ULL, 810ULL, num_threads);
    run_glide_experiment("1e15", 1000000000000001ULL, 1999999999999999ULL, 2000000ULL, 815ULL, num_threads);

    // 2. Multi-base Benford Fourier contraction & bulk leading digits (500k uniform odds at 10^15)
    run_benford_experiment(1000000000000001ULL, 1999999999999999ULL, 500000ULL, 915ULL, num_threads);

    return 0;
}

// Topic 30: Forward-Orbit Annealed Lyapunov Moment Spectrum Lambda(q) at 10^24,
// Scale-Invariant Terminal-Funnel Precursor Spectrum (4^m - 1)/3 (10^6..10^24), and
// Exact 3n+1 Binary Carry-Chain Markov Measure (1/3, 1/6, 1/6, 1/3; mean run 6 bits).
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic30_lyapunov_precursor_carry_runner.cpp -o /tmp/topic30_runner
// Run:
//   /tmp/topic30_runner data/topic30_lyapunov_precursor_carry_raw.csv

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

__extension__ using u128 = unsigned __int128;

namespace {

constexpr u128 U128_MAX_VAL = ~static_cast<u128>(0);
constexpr u128 U128_SAFE_3N1 = (U128_MAX_VAL - 1) / 3;

struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    uint64_t next() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    u128 next_u128_mod(u128 mod) {
        u128 hi = static_cast<u128>(next());
        u128 lo = static_cast<u128>(next());
        return ((hi << 64) | lo) % mod;
    }
};

inline int ctz128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

inline int bitlen128(u128 x) {
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    if (hi != 0) return 128 - __builtin_clzll(hi);
    uint64_t lo = static_cast<uint64_t>(x);
    return (lo != 0) ? (64 - __builtin_clzll(lo)) : 0;
}

u128 pow10_u128(int exp) {
    u128 r = 1;
    for (int i = 0; i < exp; ++i) r *= 10;
    return r;
}

// ---------- PILLAR 1: Forward-Orbit Annealed Lyapunov Spectrum Lambda(q) at 10^24 ----------
constexpr int NQ = 13;
const std::array<double, NQ> Q_VALS = {
    -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.438018, 0.7, 1.0, 1.25, 1.5, 1.75, 2.0
};

struct LyapPartial {
    uint64_t orbits = 0;
    uint64_t overflows = 0;
    std::array<double, NQ> sum_j10{};
    std::array<double, NQ> sum_j20{};
    std::array<double, NQ> sum_j30{};
};

LyapPartial run_pillar1_lyapunov() {
    const uint64_t M_tot = 500000;
    const u128 base = pow10_u128(24);
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    std::vector<LyapPartial> partial(n_threads);

    std::vector<std::thread> ws;
    for (int tid = 0; tid < n_threads; ++tid) {
        ws.emplace_back([&, tid]() {
            auto& out = partial[tid];
            SplitMix64 rng(0x30010000ULL ^ (static_cast<uint64_t>(tid) * 0x9e3779b97f4a7c15ULL));
            uint64_t cnt = M_tot / n_threads + (tid < static_cast<int>(M_tot % n_threads) ? 1 : 0);
            for (uint64_t i = 0; i < cnt; ++i) {
                u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
                double ln0 = std::log(static_cast<double>(n0));
                u128 n = n0;
                out.orbits++;
                for (int j = 1; j <= 30; ++j) {
                    if (n > U128_SAFE_3N1) {
                        out.overflows++;
                        break;
                    }
                    u128 q = 3 * n + 1;
                    n = q >> ctz128(q);
                    if (j == 10 || j == 20 || j == 30) {
                        double lr = std::log(static_cast<double>(n)) - ln0;
                        auto& arr = (j == 10) ? out.sum_j10 : ((j == 20) ? out.sum_j20 : out.sum_j30);
                        for (int qi = 0; qi < NQ; ++qi) {
                            arr[qi] += std::exp(Q_VALS[qi] * lr);
                        }
                    }
                }
            }
        });
    }
    for (auto& w : ws) w.join();

    LyapPartial tot{};
    for (const auto& p : partial) {
        tot.orbits += p.orbits;
        tot.overflows += p.overflows;
        for (int qi = 0; qi < NQ; ++qi) {
            tot.sum_j10[qi] += p.sum_j10[qi];
            tot.sum_j20[qi] += p.sum_j20[qi];
            tot.sum_j30[qi] += p.sum_j30[qi];
        }
    }
    return tot;
}

// ---------- PILLAR 2: Terminal-Funnel Precursor Spectrum (4^m - 1)/3 (10^6..10^24) ----------
struct PrecursorScale {
    int exp10;
    int samples;
    uint64_t overflows;
    // m = 1..8 (and m >= 9 in bin 9) -> v_K = 2*m, n_{K-1} = (4^m - 1)/3
    std::array<uint64_t, 10> m_counts{};
    double sum_m = 0.0;
};

PrecursorScale run_precursor_scale(int exp10, int M) {
    const u128 base = pow10_u128(exp10);
    SplitMix64 rng(0x30020000ULL ^ (static_cast<uint64_t>(exp10) * 0x9e3779b97f4a7c15ULL));
    PrecursorScale res{};
    res.exp10 = exp10;
    res.samples = M;

    for (int i = 0; i < M; ++i) {
        u128 n = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        int last_v = 0;
        while (n != 1) {
            if (n > U128_SAFE_3N1) {
                res.overflows++;
                break;
            }
            u128 q = 3 * n + 1;
            last_v = ctz128(q);
            n = q >> last_v;
        }
        int m = last_v / 2;  // since 3*n_{K-1}+1 = 2^{last_v} => last_v = 2*m
        if (m >= 1) {
            res.sum_m += m;
            res.m_counts[std::min(m, 9)]++;
        }
    }
    return res;
}

// ---------- PILLAR 3: Exact 3n+1 Binary Carry-Chain Markov Measure at 10^24 ----------
struct CarryStepRow {
    int step;
    uint64_t bit_samples = 0;
    std::array<uint64_t, 4> state_cnt{};  // (b_{i-1}, c_i) in {00, 01, 10, 11}
    uint64_t c_prev1 = 0;
    uint64_t c_prev1_next1 = 0;
};

std::vector<CarryStepRow> run_pillar3_carry() {
    const std::array<int, 5> target_steps = {0, 5, 10, 20, 30};
    std::vector<CarryStepRow> rows(5);
    for (int s = 0; s < 5; ++s) rows[s].step = target_steps[s];

    const int M = 200000;
    const u128 base = pow10_u128(24);
    SplitMix64 rng(0x30030000ULL);

    auto measure_carry = [](u128 n, CarryStepRow& row) {
        int L = bitlen128(n);
        int c = 1;  // bit 0 has b_0 = 1 and +1 => carry into bit 1 is 1
        int b_prev = 1;
        for (int i = 1; i < L; ++i) {
            int b_cur = static_cast<int>((n >> i) & 1U);
            int sum = b_cur + b_prev + c;
            int c_next = (sum >= 2) ? 1 : 0;
            if (i >= 8 && i <= L - 8) {
                int st = (b_prev << 1) | c;
                row.state_cnt[st]++;
                row.bit_samples++;
                if (c == 1) {
                    row.c_prev1++;
                    if (c_next == 1) row.c_prev1_next1++;
                }
            }
            c = c_next;
            b_prev = b_cur;
        }
    };

    for (int i = 0; i < M; ++i) {
        u128 n = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        for (int j = 0; j <= 30; ++j) {
            for (int s = 0; s < 5; ++s) {
                if (j == target_steps[s]) measure_carry(n, rows[s]);
            }
            if (n == 1 || n > U128_SAFE_3N1) break;
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
        }
    }
    return rows;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic30_lyapunov_precursor_carry_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    auto p1 = run_pillar1_lyapunov();

    const std::vector<int> exps = {6, 8, 10, 12, 15, 18, 21, 24};
    std::vector<PrecursorScale> p2(exps.size());
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < exps.size(); idx += n_threads) {
                    p2[idx] = run_precursor_scale(exps[idx], 200000);
                }
            });
        }
        for (auto& w : ws) w.join();
    }

    auto p3 = run_pillar3_carry();

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6,v7,v8,v9\n";

    for (int qi = 0; qi < NQ; ++qi) {
        double q = Q_VALS[qi];
        double l10 = std::log(p1.sum_j10[qi] / p1.orbits) / 10.0;
        double l20 = std::log(p1.sum_j20[qi] / p1.orbits) / 20.0;
        double l30 = std::log(p1.sum_j30[qi] / p1.orbits) / 30.0;
        double th = q * std::log(3.0) - std::log(std::pow(2.0, 1.0 + q) - 1.0);
        out << "LYAP," << qi << "," << q << ","
            << p1.orbits << "," << p1.overflows << ","
            << l10 << "," << l20 << "," << l30 << "," << th << ",0,0,0\n";
    }

    for (const auto& s : p2) {
        out << "PRECURSOR," << s.exp10 << "," << s.samples << ","
            << s.overflows << "," << (s.sum_m / s.samples) << ","
            << (static_cast<double>(s.m_counts[1]) / s.samples) << ","
            << (static_cast<double>(s.m_counts[2]) / s.samples) << ","
            << (static_cast<double>(s.m_counts[3]) / s.samples) << ","
            << (static_cast<double>(s.m_counts[4]) / s.samples) << ","
            << (static_cast<double>(s.m_counts[5]) / s.samples) << ","
            << (static_cast<double>(s.m_counts[6]) / s.samples) << ","
            << (static_cast<double>(s.m_counts[7] + s.m_counts[8] + s.m_counts[9]) / s.samples) << "\n";
    }

    for (const auto& r : p3) {
        double bs = static_cast<double>(r.bit_samples);
        double p00 = r.state_cnt[0] / bs;
        double p01 = r.state_cnt[1] / bs;
        double p10 = r.state_cnt[2] / bs;
        double p11 = r.state_cnt[3] / bs;
        double pc1 = p01 + p11;
        double pc1_given_b1 = p11 / (p10 + p11);
        double p_pers = static_cast<double>(r.c_prev1_next1) / r.c_prev1;
        double mean_run = 1.0 / (1.0 - p_pers);
        out << "CARRY," << r.step << "," << r.bit_samples << ","
            << p00 << "," << p01 << "," << p10 << "," << p11 << ","
            << pc1 << "," << pc1_given_b1 << "," << p_pers << "," << mean_run << ",0\n";
    }

    std::cout << "Topic 30 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

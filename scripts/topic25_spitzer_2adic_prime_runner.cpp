// Topic 25: Spitzer Exact Peak-Time & No-Overshoot Identity (10^6..10^24),
// 2-Adic Ultrametric Variogram & Coalescence Spike (10^16), and Prime-Divisibility
// 2-Step Selection Rule (-3 in <2> mod p) across 24.4M Bulk Odd Steps.
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic25_spitzer_2adic_prime_runner.cpp -o /tmp/topic25_runner
// Run:
//   /tmp/topic25_runner data/topic25_spitzer_2adic_prime_raw.csv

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

u128 pow10_u128(int exp) {
    u128 r = 1;
    for (int i = 0; i < exp; ++i) r *= 10;
    return r;
}

// ---------- PILLAR 1: Spitzer Exact Peak-Time & No-Overshoot Identity ----------
struct SpitzerScale {
    int exp10;
    int samples;
    uint64_t overflows;
    double mean_ln_n;
    double p_peak0;
    double mean_tau;
    double var_tau;
    double mean_above;
    double mean_tau_over_K;
    std::array<uint64_t, 22> tau_pmf{};  // 0..20, 21 = >=21
};

SpitzerScale run_spitzer_scale(int exp10, int M) {
    const u128 base = pow10_u128(exp10);
    SplitMix64 rng(0x25252525ULL ^ (static_cast<uint64_t>(exp10) * 0x9e3779b97f4a7c15ULL));

    SpitzerScale res{};
    res.exp10 = exp10;
    res.samples = M;
    double sum_ln = 0.0, sum_tau = 0.0, sum_tau2 = 0.0, sum_above = 0.0, sum_ratio = 0.0;
    uint64_t cnt_peak0 = 0;

    for (int i = 0; i < M; ++i) {
        u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        sum_ln += std::log(static_cast<double>(n0));
        u128 n = n0;
        u128 peak = n0;
        int tau_peak = 0;
        int above = 0;
        int K = 0;

        while (n != 1) {
            if (n > U128_SAFE_3N1) {
                res.overflows++;
                break;
            }
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
            ++K;
            if (n > n0) ++above;
            if (n > peak) {
                peak = n;
                tau_peak = K;
            }
        }
        if (tau_peak == 0) ++cnt_peak0;
        sum_tau += tau_peak;
        sum_tau2 += static_cast<double>(tau_peak) * tau_peak;
        sum_above += above;
        sum_ratio += (K > 0) ? (static_cast<double>(tau_peak) / K) : 0.0;
        res.tau_pmf[std::min(tau_peak, 21)]++;
    }
    res.mean_ln_n = sum_ln / M;
    res.p_peak0 = static_cast<double>(cnt_peak0) / M;
    res.mean_tau = sum_tau / M;
    res.var_tau = sum_tau2 / M - res.mean_tau * res.mean_tau;
    res.mean_above = sum_above / M;
    res.mean_tau_over_K = sum_ratio / M;
    return res;
}

// ---------- PILLAR 2: 2-Adic Ultrametric Variogram & Coalescence Spike ----------
struct VariogramRow {
    int b;
    int pairs;
    double s2_vario;
    double s1_abs;
    double kurt_dK;
    double p_equal_K;
    double p_bulk_merge;
    double var_K;
};

VariogramRow run_variogram_b(int b, int M_pairs) {
    const uint64_t N_base = 10000000000000000ULL;  // 10^16
    const u128 delta = static_cast<u128>(1) << b;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x26262626ULL ^ (static_cast<uint64_t>(b) * 0xbf58476d1ce4e5b9ULL));

    auto run_one = [&](u128 n, uint64_t& last_bulk) -> int {
        int K = 0;
        last_bulk = 0;
        while (n != 1) {
            if (n >= BULK_CUT) last_bulk = static_cast<uint64_t>(n < (static_cast<u128>(1) << 63) ? n : 0);
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
            ++K;
        }
        return K;
    };

    double sum_d2 = 0.0, sum_d4 = 0.0, sum_abs = 0.0;
    double sum_K = 0.0, sum_K2 = 0.0;
    uint64_t eq_K = 0, bulk_merge = 0;

    for (int i = 0; i < M_pairs; ++i) {
        u128 n1 = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        u128 n2 = n1 + delta;
        uint64_t lb1 = 0, lb2 = 0;
        int k1 = run_one(n1, lb1);
        int k2 = run_one(n2, lb2);
        double d = static_cast<double>(k2 - k1);
        double d2 = d * d;
        sum_d2 += d2;
        sum_d4 += d2 * d2;
        sum_abs += std::abs(d);
        sum_K += k1;
        sum_K2 += static_cast<double>(k1) * k1;
        if (k1 == k2) ++eq_K;
        if (lb1 != 0 && lb1 == lb2) ++bulk_merge;
    }
    double s2 = sum_d2 / M_pairs;
    double m4 = sum_d4 / M_pairs;
    double kurt = (s2 > 0.0) ? (m4 / (s2 * s2) - 3.0) : 0.0;
    double mk = sum_K / M_pairs;
    double vk = sum_K2 / M_pairs - mk * mk;
    return {
        b, M_pairs, s2, sum_abs / M_pairs, kurt,
        static_cast<double>(eq_K) / M_pairs,
        static_cast<double>(bulk_merge) / M_pairs,
        vk
    };
}

// ---------- PILLAR 3: Prime-Divisibility 2-Step Selection Rule & v_p Survival ----------
struct PrimeSelection {
    int p;
    uint64_t total_steps = 0;
    uint64_t hit_p = 0;
    uint64_t ret_1 = 0;
    uint64_t ret_2 = 0;
    uint64_t ret_3 = 0;
    std::array<uint64_t, 4> vp_counts{};  // v_p = 0, 1, 2, >=3
};

std::vector<PrimeSelection> run_pillar3_primes() {
    const std::array<int, 9> primes = {5, 7, 11, 13, 17, 19, 23, 29, 31};
    std::vector<PrimeSelection> ps(9);
    for (size_t i = 0; i < 9; ++i) ps[i].p = primes[i];

    const uint64_t M_orbits = 300000;
    const uint64_t N_base = 10000000000000000ULL;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x27272727ULL);

    for (uint64_t i = 0; i < M_orbits; ++i) {
        u128 n = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        std::array<uint8_t, 9> d_prev1{};
        std::array<uint8_t, 9> d_prev2{};
        std::array<uint8_t, 9> d_prev3{};

        while (n >= BULK_CUT) {
            for (size_t pi = 0; pi < 9; ++pi) {
                int p = primes[pi];
                uint64_t rem = static_cast<uint64_t>(n % static_cast<u128>(p));
                uint8_t is_div = (rem == 0) ? 1 : 0;
                ps[pi].total_steps++;
                if (is_div) {
                    ps[pi].hit_p++;
                    if (d_prev1[pi]) ps[pi].ret_1++;
                    if (d_prev2[pi]) ps[pi].ret_2++;
                    if (d_prev3[pi]) ps[pi].ret_3++;
                    // Compute exact v_p(n) capped at 3
                    u128 t = n / static_cast<u128>(p);
                    int vp = 1;
                    while (vp < 3 && (t % static_cast<u128>(p)) == 0) {
                        t /= static_cast<u128>(p);
                        ++vp;
                    }
                    ps[pi].vp_counts[vp]++;
                } else {
                    ps[pi].vp_counts[0]++;
                }
                d_prev3[pi] = d_prev2[pi];
                d_prev2[pi] = d_prev1[pi];
                d_prev1[pi] = is_div;
            }
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
        }
    }
    return ps;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic25_spitzer_2adic_prime_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    // Pillar 1: 8 scales in parallel
    const std::vector<int> exps = {6, 8, 10, 12, 15, 18, 21, 24};
    std::vector<SpitzerScale> p1(exps.size());
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < exps.size(); idx += n_threads) {
                    p1[idx] = run_spitzer_scale(exps[idx], 200000);
                }
            });
        }
        for (auto& w : ws) w.join();
    }

    // Pillar 2: 15 dyadic bit-depths b in parallel
    const std::vector<int> bs = {1, 2, 4, 6, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48};
    std::vector<VariogramRow> p2(bs.size());
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < bs.size(); idx += n_threads) {
                    p2[idx] = run_variogram_b(bs[idx], 50000);
                }
            });
        }
        for (auto& w : ws) w.join();
    }

    // Pillar 3: Prime-divisibility selection rule across 300k 10^16 bulk orbits
    auto p3 = run_pillar3_primes();

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6,v7,v8\n";

    for (const auto& s : p1) {
        out << "SPITZER," << s.exp10 << "," << s.samples << ","
            << s.overflows << "," << s.mean_ln_n << ","
            << s.p_peak0 << "," << s.mean_tau << "," << s.var_tau << ","
            << s.mean_above << "," << s.mean_tau_over_K << ",0\n";
        if (s.exp10 == 24) {
            for (int t = 0; t <= 21; ++t) {
                out << "TAU_PMF,24," << t << "," << s.tau_pmf[t] << ","
                    << (static_cast<double>(s.tau_pmf[t]) / s.samples) << ",0,0,0,0,0,0\n";
            }
        }
    }

    for (const auto& r : p2) {
        out << "VARIOGRAM," << r.b << "," << r.pairs << ","
            << r.s2_vario << "," << r.s1_abs << "," << r.kurt_dK << ","
            << r.p_equal_K << "," << r.p_bulk_merge << "," << r.var_K << ",0,0\n";
    }

    for (const auto& r : p3) {
        out << "PRIME_SEL," << r.p << "," << r.total_steps << ","
            << r.hit_p << "," << r.ret_1 << "," << r.ret_2 << "," << r.ret_3 << ","
            << r.vp_counts[0] << "," << r.vp_counts[1] << "," << r.vp_counts[2] << ","
            << r.vp_counts[3] << "\n";
    }

    std::cout << "Topic 25 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

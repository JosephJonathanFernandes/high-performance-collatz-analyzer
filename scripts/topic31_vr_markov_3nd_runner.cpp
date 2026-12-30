// Topic 31: Exact Halving-to-Odd Renewal Variance Var(V - 2K)/E[K] -> 2 (10^6..10^24),
// 6x6 Valuation Transition Matrix P(v_{j+1}=b | v_j=a) in FIXED40 vs BULK vs FULL (10^16),
// and 3n+d (d=1,5,7,11,13) 128-Bit Bulk Drift & Cumulant Universality at 10^16.
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic31_vr_markov_3nd_runner.cpp -o /tmp/topic31_runner
// Run:
//   /tmp/topic31_runner data/topic31_vr_markov_3nd_raw.csv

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
constexpr u128 U128_SAFE_3ND = (U128_MAX_VAL - 13) / 3;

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

// ---------- PILLAR 1: Halving-to-Odd Renewal Variance (10^6..10^24) ----------
struct VKScale {
    int exp10;
    int samples;
    uint64_t overflows;
    double mean_ln_n;
    double mean_K, var_K;
    double mean_V, var_V;
    double mean_W, var_W;  // W = V - 2*K
    double cov_KW;
};

VKScale run_vk_scale(int exp10, int M) {
    const u128 base = pow10_u128(exp10);
    SplitMix64 rng(0x31010000ULL ^ (static_cast<uint64_t>(exp10) * 0x9e3779b97f4a7c15ULL));

    VKScale res{};
    res.exp10 = exp10;
    res.samples = M;
    double sum_ln = 0.0, sum_K = 0.0, sum_K2 = 0.0;
    double sum_V = 0.0, sum_V2 = 0.0;
    double sum_W = 0.0, sum_W2 = 0.0, sum_KW = 0.0;

    for (int i = 0; i < M; ++i) {
        u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        sum_ln += std::log(static_cast<double>(n0));
        u128 n = n0;
        int K = 0, V = 0;
        while (n != 1) {
            if (n > U128_SAFE_3N1) {
                res.overflows++;
                break;
            }
            u128 q = 3 * n + 1;
            int v = ctz128(q);
            n = q >> v;
            ++K;
            V += v;
        }
        double dK = static_cast<double>(K);
        double dV = static_cast<double>(V);
        double dW = dV - 2.0 * dK;
        sum_K += dK; sum_K2 += dK * dK;
        sum_V += dV; sum_V2 += dV * dV;
        sum_W += dW; sum_W2 += dW * dW;
        sum_KW += dK * dW;
    }
    res.mean_ln_n = sum_ln / M;
    res.mean_K = sum_K / M;
    res.var_K = sum_K2 / M - res.mean_K * res.mean_K;
    res.mean_V = sum_V / M;
    res.var_V = sum_V2 / M - res.mean_V * res.mean_V;
    res.mean_W = sum_W / M;
    res.var_W = sum_W2 / M - res.mean_W * res.mean_W;
    res.cov_KW = sum_KW / M - res.mean_K * res.mean_W;
    return res;
}

// ---------- PILLAR 2: 6x6 Valuation Transition Matrix (FIXED40 vs BULK vs FULL at 10^16) ----------
struct TransMat {
    std::string mode;
    uint64_t total_pairs = 0;
    std::array<std::array<uint64_t, 6>, 6> cnt{};  // indices 0..5 -> v in {1,2,3,4,5,>=6}
};

std::array<TransMat, 3> run_pillar2_trans() {
    std::array<TransMat, 3> mats;
    mats[0].mode = "FIXED40";
    mats[1].mode = "BULK";
    mats[2].mode = "FULL";

    const uint64_t M_orbits = 300000;
    const uint64_t N_base = 10000000000000000ULL;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x31020000ULL);

    for (uint64_t i = 0; i < M_orbits; ++i) {
        u128 n = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        int prev_v = -1;
        int step = 0;
        bool in_bulk = true;
        while (n != 1) {
            if (in_bulk && n < BULK_CUT) in_bulk = false;
            u128 q = 3 * n + 1;
            int v = ctz128(q);
            n = q >> v;
            ++step;
            int b = std::min(v, 6) - 1;
            if (prev_v >= 0) {
                if (step <= 40) {
                    mats[0].cnt[prev_v][b]++;
                    mats[0].total_pairs++;
                }
                if (in_bulk) {
                    mats[1].cnt[prev_v][b]++;
                    mats[1].total_pairs++;
                }
                mats[2].cnt[prev_v][b]++;
                mats[2].total_pairs++;
            }
            prev_v = b;
        }
    }
    return mats;
}

// ---------- PILLAR 3: 3n+d (d=1,5,7,11,13) Bulk Drift & Cumulant Universality at 10^16 ----------
struct ThreeNdRow {
    int d_shift;
    int samples;
    uint64_t overflows;
    double mean_ln_n;
    double mean_K, k2_K, k3_K;
    double mu_step;
    uint64_t total_steps;
};

ThreeNdRow run_3nd_d(int d_shift, int M) {
    const uint64_t N_base = 10000000000000000ULL;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x31030000ULL ^ static_cast<uint64_t>(d_shift * 997));

    std::vector<int> K_vals(M);
    uint64_t overflows = 0, tot_steps = 0;
    double sum_ln = 0.0, sum_dlog = 0.0;

    for (int i = 0; i < M; ++i) {
        u128 n0 = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        // Ensure gcd(n0, d_shift) == 1 so it stays in the primitive coprime orbit
        while (d_shift > 1 && (n0 % static_cast<u128>(d_shift)) == 0) {
            n0 += 2;
        }
        sum_ln += std::log(static_cast<double>(n0));
        u128 n = n0;
        int K = 0;
        while (n >= BULK_CUT) {
            if (n > U128_SAFE_3ND) {
                ++overflows;
                break;
            }
            double l_pre = std::log(static_cast<double>(n));
            u128 q = 3 * n + static_cast<u128>(d_shift);
            int v = ctz128(q);
            n = q >> v;
            double l_post = std::log(static_cast<double>(n));
            sum_dlog += (l_post - l_pre);
            ++K;
            ++tot_steps;
        }
        K_vals[i] = K;
    }

    double mK = 0.0;
    for (int k : K_vals) mK += k;
    mK /= M;
    double m2 = 0.0, m3 = 0.0;
    for (int k : K_vals) {
        double d = k - mK;
        m2 += d * d;
        m3 += d * d * d;
    }
    m2 /= M;
    m3 /= M;
    return {
        d_shift, M, overflows, sum_ln / M,
        mK, m2, m3,
        sum_dlog / static_cast<double>(tot_steps),
        tot_steps
    };
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic31_vr_markov_3nd_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    const std::vector<int> exps = {6, 8, 10, 12, 15, 18, 21, 24};
    std::vector<VKScale> p1(exps.size());
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < exps.size(); idx += n_threads) {
                    p1[idx] = run_vk_scale(exps[idx], 200000);
                }
            });
        }
        for (auto& w : ws) w.join();
    }

    auto p2 = run_pillar2_trans();

    const std::vector<int> ds = {1, 5, 7, 11, 13};
    std::vector<ThreeNdRow> p3(ds.size());
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < ds.size(); idx += n_threads) {
                    p3[idx] = run_3nd_d(ds[idx], 100000);
                }
            });
        }
        for (auto& w : ws) w.join();
    }

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6,v7,v8,v9\n";

    for (const auto& s : p1) {
        out << "VK_SCALE," << s.exp10 << "," << s.samples << ","
            << s.overflows << "," << s.mean_ln_n << ","
            << s.mean_K << "," << s.var_K << ","
            << s.mean_V << "," << s.var_V << ","
            << s.mean_W << "," << s.var_W << "," << s.cov_KW << "\n";
    }

    for (const auto& m : p2) {
        for (int a = 0; a < 6; ++a) {
            uint64_t row_sum = 0;
            for (int b = 0; b < 6; ++b) row_sum += m.cnt[a][b];
            out << "TRANSMAT," << m.mode << "," << (a + 1) << ","
                << row_sum << ","
                << m.cnt[a][0] << "," << m.cnt[a][1] << ","
                << m.cnt[a][2] << "," << m.cnt[a][3] << ","
                << m.cnt[a][4] << "," << m.cnt[a][5] << ",0,0\n";
        }
    }

    for (const auto& r : p3) {
        out << "THREE_ND," << r.d_shift << "," << r.samples << ","
            << r.overflows << "," << r.mean_ln_n << ","
            << r.mean_K << "," << r.k2_K << "," << r.k3_K << ","
            << r.mu_step << "," << r.total_steps << ",0,0\n";
    }

    std::cout << "Topic 31 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

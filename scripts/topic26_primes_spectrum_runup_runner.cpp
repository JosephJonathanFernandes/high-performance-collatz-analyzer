// Topic 26: Exhaustive 20M Prime vs. Composite & Twin-Prime Collatz Equivalence,
// Exact Multi-Step Prime-Divisibility Return Spectrum (L=1..8 at 10^16), and
// Global Maximum Run-Up Gumbel Universality (10^6..10^24).
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic26_primes_spectrum_runup_runner.cpp -o /tmp/topic26_runner
// Run:
//   /tmp/topic26_runner data/topic26_primes_spectrum_runup_raw.csv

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

// ---------- PILLAR 1: Exhaustive 20M Prime vs. Composite & Twin-Prime Test ----------
struct ShellStats {
    int k_bit;  // shell [2^k, 2^{k+1})
    uint64_t n_prime = 0, n_comp = 0;
    double sum_K_p = 0.0, sum_K2_p = 0.0, sum_ln_p = 0.0, sum_logR_p = 0.0;
    double sum_K_c = 0.0, sum_K2_c = 0.0, sum_ln_c = 0.0, sum_logR_c = 0.0;
    uint64_t twin_pairs = 0, twin_eq_K = 0;
    uint64_t gen_pairs = 0, gen_eq_K = 0;
    uint64_t mod6_5_pairs = 0, mod6_5_eq_K = 0;  // control: n == 5 (mod 6) vs n+2 == 1 (mod 6)
};

struct Pillar1Out {
    uint64_t total_odd_primes = 0;
    uint64_t total_odd_comps = 0;
    uint64_t total_twin_pairs = 0;
    uint64_t total_twin_eq = 0;
    uint64_t total_gen_pairs = 0;
    uint64_t total_gen_eq = 0;
    uint64_t total_m65_pairs = 0;
    uint64_t total_m65_eq = 0;
    std::vector<ShellStats> shells;
};

Pillar1Out run_pillar1_primes() {
    const uint32_t N_MAX = 20000000U;
    // Odd-only Sieve of Eratosthenes for odd n < 20,000,000 (index i -> 2i+1)
    const uint32_t N_ODD = N_MAX / 2;
    std::vector<uint8_t> is_prime(N_ODD, 1);
    is_prime[0] = 0;  // 1 is not prime
    for (uint32_t p = 3; p * p < N_MAX; p += 2) {
        if (is_prime[p >> 1]) {
            for (uint32_t m = p * p; m < N_MAX; m += 2 * p) {
                is_prime[m >> 1] = 0;
            }
        }
    }

    // Shells [2^k, 2^{k+1}) for k = 14..23 (note 2^24 = 16,777,216 < 20,000,000)
    const std::vector<int> ks = {14, 16, 18, 20, 21, 22, 23};
    Pillar1Out out{};
    out.shells.resize(ks.size());
    for (size_t i = 0; i < ks.size(); ++i) out.shells[i].k_bit = ks[i];

    auto shell_idx = [&](uint32_t n) -> int {
        int b = 31 - __builtin_clz(n);
        for (size_t i = 0; i < ks.size(); ++i) {
            if (ks[i] == b) return static_cast<int>(i);
        }
        return -1;
    };

    int prev_K = 0;
    uint8_t prev_prime = 0;
    uint32_t prev_n = 1;

    for (uint32_t i = 1; i < N_ODD; ++i) {
        uint32_t n0 = 2 * i + 1;
        uint64_t n = n0;
        uint64_t peak = n0;
        int K = 0;
        while (n != 1) {
            u128 q = static_cast<u128>(3) * n + 1;
            n = static_cast<uint64_t>(q >> ctz128(q));
            if (n > peak) peak = n;
            ++K;
        }
        uint8_t ip = is_prime[i];
        if (ip) out.total_odd_primes++;
        else out.total_odd_comps++;

        int si = shell_idx(n0);
        if (si >= 0) {
            auto& sh = out.shells[si];
            double lnn = std::log(static_cast<double>(n0));
            double logr = std::log(static_cast<double>(peak) / static_cast<double>(n0));
            if (ip) {
                sh.n_prime++;
                sh.sum_K_p += K;
                sh.sum_K2_p += static_cast<double>(K) * K;
                sh.sum_ln_p += lnn;
                sh.sum_logR_p += logr;
            } else {
                sh.n_comp++;
                sh.sum_K_c += K;
                sh.sum_K2_c += static_cast<double>(K) * K;
                sh.sum_ln_c += lnn;
                sh.sum_logR_c += logr;
            }
        }

        // Pair comparison (prev_n, n0) = (n0 - 2, n0) for prev_n >= 5
        if (prev_n >= 5) {
            bool eq = (K == prev_K);
            out.total_gen_pairs++;
            if (eq) out.total_gen_eq++;
            bool is_m65 = (prev_n % 6 == 5);
            if (is_m65) {
                out.total_m65_pairs++;
                if (eq) out.total_m65_eq++;
            }
            bool is_twin = (prev_prime && ip);
            if (is_twin) {
                out.total_twin_pairs++;
                if (eq) out.total_twin_eq++;
            }
            int spi = shell_idx(prev_n);
            if (spi >= 0) {
                auto& sh = out.shells[spi];
                sh.gen_pairs++;
                if (eq) sh.gen_eq_K++;
                if (is_m65) {
                    sh.mod6_5_pairs++;
                    if (eq) sh.mod6_5_eq_K++;
                }
                if (is_twin) {
                    sh.twin_pairs++;
                    if (eq) sh.twin_eq_K++;
                }
            }
        }
        prev_K = K;
        prev_prime = ip;
        prev_n = n0;
    }
    return out;
}

// ---------- PILLAR 2: Multi-Step Prime-Divisibility Return Spectrum (L = 1..8) ----------
struct PrimeLagRow {
    int p;
    uint64_t total_steps = 0;
    std::array<uint64_t, 9> eligible_L{};  // hit_p with at least L future bulk steps
    std::array<uint64_t, 9> ret_L{};       // p | n_j and p | n_{j+L}
};

std::vector<PrimeLagRow> run_pillar2_prime_spectrum() {
    const std::array<int, 7> primes = {5, 7, 11, 13, 17, 19, 23};
    std::vector<PrimeLagRow> rows(7);
    for (size_t i = 0; i < 7; ++i) rows[i].p = primes[i];

    const uint64_t M_orbits = 300000;
    const uint64_t N_base = 10000000000000000ULL;
    const u128 BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x26262626ULL);

    std::vector<u128> traj;
    traj.reserve(256);

    for (uint64_t i = 0; i < M_orbits; ++i) {
        u128 n = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        traj.clear();
        while (n >= BULK_CUT) {
            traj.push_back(n);
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
        }
        const size_t T = traj.size();
        for (size_t pi = 0; pi < 7; ++pi) {
            int p = primes[pi];
            rows[pi].total_steps += T;
            // Precompute divisibility flags for this trajectory
            std::vector<uint8_t> div(T, 0);
            for (size_t j = 0; j < T; ++j) {
                div[j] = ((traj[j] % static_cast<u128>(p)) == 0) ? 1 : 0;
            }
            for (size_t j = 0; j < T; ++j) {
                if (!div[j]) continue;
                for (int L = 1; L <= 8; ++L) {
                    if (j + static_cast<size_t>(L) < T) {
                        rows[pi].eligible_L[L]++;
                        if (div[j + static_cast<size_t>(L)]) rows[pi].ret_L[L]++;
                    }
                }
            }
        }
    }
    return rows;
}

// ---------- PILLAR 3: Global Maximum Run-Up Gumbel Universality (10^6..10^24) ----------
struct RunupScale {
    int exp10;
    int samples;
    uint64_t overflows;
    double mean_ln_n;
    double mean_U_full, var_U_full, skew_U_full;
    double mean_U_bulk, var_U_bulk, skew_U_bulk;
    double mean_R_init, var_R_init;
};

RunupScale run_runup_scale(int exp10, int M) {
    const u128 base = pow10_u128(exp10);
    SplitMix64 rng(0x28282828ULL ^ (static_cast<uint64_t>(exp10) * 0x9e3779b97f4a7c15ULL));

    std::vector<double> u_full(M), u_bulk(M), r_init(M);
    uint64_t overflows = 0;
    double sum_ln = 0.0;

    for (int i = 0; i < M; ++i) {
        u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        double ln0 = std::log(static_cast<double>(n0));
        sum_ln += ln0;

        u128 n = n0;
        double min_ln_f = ln0, max_u_f = 0.0;
        double min_ln_b = ln0, max_u_b = 0.0;
        double max_ln = ln0;
        bool in_bulk = (n0 >= 10000);

        while (n != 1) {
            if (n > U128_SAFE_3N1) {
                ++overflows;
                break;
            }
            u128 q = 3 * n + 1;
            n = q >> ctz128(q);
            double lnc = std::log(static_cast<double>(n));
            if (lnc > max_ln) max_ln = lnc;
            if (lnc < min_ln_f) min_ln_f = lnc;
            else if (lnc - min_ln_f > max_u_f) max_u_f = lnc - min_ln_f;

            if (in_bulk) {
                if (n < 10000) {
                    in_bulk = false;
                } else {
                    if (lnc < min_ln_b) min_ln_b = lnc;
                    else if (lnc - min_ln_b > max_u_b) max_u_b = lnc - min_ln_b;
                }
            }
        }
        u_full[i] = max_u_f;
        u_bulk[i] = max_u_b;
        r_init[i] = max_ln - ln0;
    }

    auto stats = [](const std::vector<double>& v, double& mu, double& var, double& sk) {
        double s = 0.0;
        for (double x : v) s += x;
        mu = s / v.size();
        double s2 = 0.0, s3 = 0.0;
        for (double x : v) {
            double d = x - mu;
            s2 += d * d;
            s3 += d * d * d;
        }
        var = s2 / v.size();
        sk = (var > 0.0) ? ((s3 / v.size()) / std::pow(var, 1.5)) : 0.0;
    };

    RunupScale res{};
    res.exp10 = exp10;
    res.samples = M;
    res.overflows = overflows;
    res.mean_ln_n = sum_ln / M;
    stats(u_full, res.mean_U_full, res.var_U_full, res.skew_U_full);
    stats(u_bulk, res.mean_U_bulk, res.var_U_bulk, res.skew_U_bulk);
    double dummy = 0.0;
    stats(r_init, res.mean_R_init, res.var_R_init, dummy);
    return res;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic26_primes_spectrum_runup_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    auto p1 = run_pillar1_primes();
    auto p2 = run_pillar2_prime_spectrum();

    const std::vector<int> exps = {6, 8, 10, 12, 15, 18, 21, 24};
    std::vector<RunupScale> p3(exps.size());
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    {
        std::vector<std::thread> ws;
        for (int tid = 0; tid < n_threads; ++tid) {
            ws.emplace_back([&, tid]() {
                for (size_t idx = tid; idx < exps.size(); idx += n_threads) {
                    p3[idx] = run_runup_scale(exps[idx], 200000);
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

    out << "PRIME_TOT,ALL,20000000,"
        << p1.total_odd_primes << "," << p1.total_odd_comps << ","
        << p1.total_twin_pairs << "," << p1.total_twin_eq << ","
        << p1.total_m65_pairs << "," << p1.total_m65_eq << ","
        << p1.total_gen_pairs << "," << p1.total_gen_eq << ",0\n";

    for (const auto& sh : p1.shells) {
        double mp = sh.sum_K_p / sh.n_prime;
        double vp = sh.sum_K2_p / sh.n_prime - mp * mp;
        double mc = sh.sum_K_c / sh.n_comp;
        double vc = sh.sum_K2_c / sh.n_comp - mc * mc;
        out << "PRIME_SHELL," << sh.k_bit << "," << sh.n_prime << ","
            << sh.n_comp << "," << mp << "," << vp << "," << (sh.sum_ln_p / sh.n_prime) << ","
            << mc << "," << vc << "," << (sh.sum_ln_c / sh.n_comp) << ","
            << (static_cast<double>(sh.twin_eq_K) / std::max<uint64_t>(1, sh.twin_pairs)) << ","
            << (static_cast<double>(sh.mod6_5_eq_K) / std::max<uint64_t>(1, sh.mod6_5_pairs)) << "\n";
    }

    for (const auto& r : p2) {
        for (int L = 1; L <= 8; ++L) {
            double prob = static_cast<double>(r.ret_L[L]) / std::max<uint64_t>(1, r.eligible_L[L]);
            out << "PRIME_LAG," << r.p << "," << L << ","
                << r.eligible_L[L] << "," << r.ret_L[L] << "," << prob << ",0,0,0,0,0,0\n";
        }
    }

    for (const auto& s : p3) {
        out << "RUNUP," << s.exp10 << "," << s.samples << ","
            << s.overflows << "," << s.mean_ln_n << ","
            << s.mean_U_full << "," << s.var_U_full << "," << s.skew_U_full << ","
            << s.mean_U_bulk << "," << s.var_U_bulk << "," << s.skew_U_bulk << ","
            << s.mean_R_init << "\n";
    }

    std::cout << "Topic 26 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

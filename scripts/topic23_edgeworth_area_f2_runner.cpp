// Topic 23: 4th-Order Cumulants & Edgeworth-Berry-Esseen Convergence (10^6..10^24),
// Universal Brownian-Bridge Trajectory Area Law, and Exhaustive Carry-Free F2[x] Collatz.
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic23_edgeworth_area_f2_runner.cpp -o /tmp/topic23_runner
// Run:
//   /tmp/topic23_runner data/topic23_edgeworth_area_f2_raw.csv

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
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
        u128 r = (hi << 64) | lo;
        return r % mod;
    }
};

inline int ctz128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

inline double normal_cdf(double z) {
    return 0.5 * std::erfc(-z * 0.70710678118654752440);
}

inline double normal_pdf(double z) {
    return 0.39894228040143267794 * std::exp(-0.5 * z * z);
}

// Compute exact Geometric-Step Renewal RW cumulant slopes c1, c2, c3, c4
// via derivatives of psi(theta) = theta * ln 3 - ln(2^{1+theta} - 1) at theta = 0,
// where Lambda_K(t)/x = -theta_-(t) solves psi(theta_-(t)) = -t.
// Note: X_i = ln 3 - v_i * ln 2, v_i ~ Geom(1/2) on {1,2,...}.
// Cumulants of X:
//   mu1 = ln(3/4) < 0
//   mu2 = 2 (ln 2)^2
//   mu3 = -6 (ln 2)^3
//   mu4 = 26 (ln 2)^4  (since for Geom(1/2) on {1,2,...}, k1=2, k2=2, k3=6, k4=26)
struct RenewalSlopes {
    double c1, c2, c3, c4;
};

RenewalSlopes geom_renewal_slopes() {
    const double l2 = std::log(2.0);
    const double a = std::log(4.0 / 3.0);  // |mu1|
    const double k2 = 2.0 * l2 * l2;
    const double k3 = -6.0 * l2 * l2 * l2;
    const double k4 = 26.0 * l2 * l2 * l2 * l2;
    // psi(th) = -a*th + (k2/2)*th^2 + (k3/6)*th^3 + (k4/24)*th^4 + ...
    // Let y = -th(t) satisfy a*y + (k2/2)*y^2 - (k3/6)*y^3 + (k4/24)*y^4 = t?
    // Careful with signs! psi(th) = mu1*th + (k2/2)*th^2 + (k3/6)*th^3 + (k4/24)*th^4.
    // We solve psi(th) = -t for th = -y (so y > 0 for t > 0):
    //   -mu1*y + (k2/2)*y^2 - (k3/6)*y^3 + (k4/24)*y^4 = -t  => wait:
    //   psi(-y) = -mu1*y + (k2/2)*y^2 - (k3/6)*y^3 + (k4/24)*y^4 = a*y + (k2/2)*y^2 - (k3/6)*y^3 + (k4/24)*y^4.
    // Wait: we want E[e^{t K}] = exp(-x * th(t)) where E[e^{th * X}] = e^{-t} => psi(th) = -t!
    // Check: for t > 0, e^{-t} < 1, so psi(th) < 0. Since psi'(0) = mu1 = -a < 0,
    // psi(th) < 0 corresponds to th > 0! Wait: X has negative drift, so S_K <= -x.
    // Wald's martingale: E[exp(th * S_K - K * psi(th))] = 1.
    // Set psi(th) = t (so -psi(th) = -t, wait: we want +t*K in exponent, so set psi(th) = -t!).
    // Then E[exp(th * (-x) + t * K)] = 1 => E[exp(t * K)] = exp(x * th(t))!
    // Check sign: for small t > 0, psi(th) = -a*th + ... = -t => th(t) = +t/a > 0!
    // YES! Lambda_K(t) / x = th(t) where -a*th + (k2/2)*th^2 + (k3/6)*th^3 + (k4/24)*th^4 = -t,
    // i.e. a*th - (k2/2)*th^2 - (k3/6)*th^3 - (k4/24)*th^4 = t!
    // Let th(t) = c1*t + (c2/2)*t^2 + (c3/6)*t^3 + (c4/24)*t^4.
    // Substitute and match powers of t:
    // t^1: a*c1 = 1  => c1 = 1/a
    // t^2: a*(c2/2) - (k2/2)*c1^2 = 0 => c2 = k2 / a^3
    // t^3: a*(c3/6) - k2*c1*(c2/2) - (k3/6)*c1^3 = 0
    //      => c3 = (3*k2*c1*c2 + k3*c1^3) / a = 3*k2^2 / a^5 + k3 / a^4
    //      (Note k3 < 0, so c3 = 3*k2^2/a^5 - |k3|/a^4 = 1405.844 - 291.711 = 1114.133! Matches Topic 11!)
    // t^4: a*(c4/24) - (k2/2)*(2*c1*(c3/6) + (c2/2)^2) - (k3/6)*(3*c1^2*(c2/2)) - (k4/24)*c1^4 = 0
    //      Multiply by 24:
    //      a*c4 = k2*(4*c1*c3 + 3*c2^2) + 6*k3*c1^2*c2 + k4*c1^4
    //      => c4 = (15*k2^3/a^7 + 10*k2*k3/a^6 + k4/a^5) !
    const double c1 = 1.0 / a;
    const double c2 = k2 / (a * a * a);
    const double c3 = (3.0 * k2 * c1 * c2 + k3 * c1 * c1 * c1) / a;
    const double c4 = (k2 * (4.0 * c1 * c3 + 3.0 * c2 * c2) + 6.0 * k3 * c1 * c1 * c2 + k4 * c1 * c1 * c1 * c1) / a;
    return {c1, c2, c3, c4};
}

RenewalSlopes ig_renewal_slopes() {
    const double l2 = std::log(2.0);
    const double a = std::log(4.0 / 3.0);
    const double k2 = 2.0 * l2 * l2;
    const double c1 = 1.0 / a;
    const double c2 = k2 / (a * a * a);
    const double c3 = 3.0 * k2 * k2 / std::pow(a, 5);
    const double c4 = 15.0 * k2 * k2 * k2 / std::pow(a, 7);
    return {c1, c2, c3, c4};
}

u128 pow10_u128(int exp) {
    u128 r = 1;
    for (int i = 0; i < exp; ++i) r *= 10;
    return r;
}

struct ScaleResult {
    int exp10;
    int samples;
    uint64_t overflows;
    double mean_ln_n;
    double mean_ln_bulk;
    // Pillar 1: K moments & cumulants
    double mean_K, k2_K, k3_K, k4_K;
    double skew_K, kurt_K;
    double ks_gauss, ks_edge1_geom, ks_edge2_geom, ks_edge1_ig, ks_edge1_emp;
    std::array<double, 7> q_emp;
    // Pillar 2: Trajectory Area & Time Above n
    double mean_A_full, var_A_full, skew_A_full;
    double mean_A_bulk, var_A_bulk, skew_A_bulk;
    double mean_phi_plus, var_phi_plus;
    std::array<uint64_t, 60> area_hist;
};

ScaleResult run_scale(int exp10, int M, const RenewalSlopes& geom_s, const RenewalSlopes& ig_s) {
    const u128 base = pow10_u128(exp10);
    const double ln_M_bulk = std::log(10000.0);
    SplitMix64 rng(0x23232323ULL ^ (static_cast<uint64_t>(exp10) * 0x9e3779b97f4a7c15ULL));

    std::vector<int> K_vals(M);
    std::vector<double> A_full_vals(M);
    std::vector<double> A_bulk_vals(M);
    std::vector<double> phi_vals(M);
    uint64_t overflows = 0;
    double sum_ln_n = 0.0;
    double sum_ln_bulk = 0.0;

    for (int i = 0; i < M; ++i) {
        u128 n0 = (base + rng.next_u128_mod(base)) | static_cast<u128>(1);
        double ln_n0 = std::log(static_cast<double>(n0));
        sum_ln_n += ln_n0;
        sum_ln_bulk += (ln_n0 - ln_M_bulk);

        u128 n = n0;
        int K = 0;
        int above = 0;
        double sum_ln = 0.0;
        int K_bulk = 0;
        double sum_ln_b = 0.0;
        bool in_bulk = (n0 > 10000);

        while (n != 1) {
            double ln_cur = std::log(static_cast<double>(n));
            sum_ln += ln_cur;
            if (in_bulk) {
                sum_ln_b += ln_cur;
                ++K_bulk;
            }
            if (n > U128_SAFE_3N1) {
                ++overflows;
                break;
            }
            u128 next = 3 * n + 1;
            int v = ctz128(next);
            n = next >> v;
            ++K;
            if (n > n0) ++above;
            if (in_bulk && n < 10000) in_bulk = false;
        }
        K_vals[i] = K;
        A_full_vals[i] = (K > 0) ? (sum_ln / (static_cast<double>(K) * ln_n0)) : 0.0;
        A_bulk_vals[i] = (K_bulk > 0) ? ((sum_ln_b - K_bulk * ln_M_bulk) / (static_cast<double>(K_bulk) * (ln_n0 - ln_M_bulk))) : 0.0;
        phi_vals[i] = (K > 0) ? (static_cast<double>(above) / static_cast<double>(K)) : 0.0;
    }

    ScaleResult res{};
    res.exp10 = exp10;
    res.samples = M;
    res.overflows = overflows;
    res.mean_ln_n = sum_ln_n / M;
    res.mean_ln_bulk = sum_ln_bulk / M;

    // Two-pass exact central moments for K
    double mean_K = 0.0;
    for (int k : K_vals) mean_K += static_cast<double>(k);
    mean_K /= M;
    double m2 = 0.0, m3 = 0.0, m4 = 0.0;
    for (int k : K_vals) {
        double d = static_cast<double>(k) - mean_K;
        double d2 = d * d;
        m2 += d2;
        m3 += d2 * d;
        m4 += d2 * d2;
    }
    m2 /= M;
    m3 /= M;
    m4 /= M;
    double k4 = m4 - 3.0 * m2 * m2;
    double sd_K = std::sqrt(m2);

    res.mean_K = mean_K;
    res.k2_K = m2;
    res.k3_K = m3;
    res.k4_K = k4;
    res.skew_K = m3 / (sd_K * sd_K * sd_K);
    res.kurt_K = k4 / (m2 * m2);

    // Sort K_vals for exact KS distances and quantiles
    std::sort(K_vals.begin(), K_vals.end());
    const double q_probs[7] = {0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99};
    for (int qi = 0; qi < 7; ++qi) {
        int idx = std::min(M - 1, static_cast<int>(std::floor(q_probs[qi] * M)));
        res.q_emp[qi] = (static_cast<double>(K_vals[idx]) - mean_K) / sd_K;
    }

    const double g1_geom = (geom_s.c3 / std::pow(geom_s.c2, 1.5)) / std::sqrt(res.mean_ln_n);
    const double g2_geom = (geom_s.c4 / (geom_s.c2 * geom_s.c2)) / res.mean_ln_n;
    const double g1_ig = (ig_s.c3 / std::pow(ig_s.c2, 1.5)) / std::sqrt(res.mean_ln_n);
    const double g1_emp = res.skew_K;

    double ks_g = 0.0, ks_e1g = 0.0, ks_e2g = 0.0, ks_e1ig = 0.0, ks_e1e = 0.0;
    for (int i = 0; i < M; ++i) {
        // Evaluate at each jump point (continuity-corrected by +0.5/sd_K? No, exact standardized EDF!)
        double z = (static_cast<double>(K_vals[i]) - mean_K) / sd_K;
        double F_lo = static_cast<double>(i) / M;
        double F_hi = static_cast<double>(i + 1) / M;

        double phi = normal_pdf(z);
        double Phi = normal_cdf(z);
        double He2 = z * z - 1.0;
        double He3 = z * z * z - 3.0 * z;
        double He5 = z * z * z * z * z - 10.0 * z * z * z + 15.0 * z;

        double Fe1_g = Phi - (g1_geom / 6.0) * He2 * phi;
        double Fe2_g = Fe1_g - (g2_geom / 24.0) * He3 * phi - (g1_geom * g1_geom / 72.0) * He5 * phi;
        double Fe1_ig = Phi - (g1_ig / 6.0) * He2 * phi;
        double Fe1_e = Phi - (g1_emp / 6.0) * He2 * phi;

        auto upd = [&](double& best, double F_th) {
            double d1 = std::abs(F_lo - F_th);
            double d2 = std::abs(F_hi - F_th);
            if (d1 > best) best = d1;
            if (d2 > best) best = d2;
        };
        upd(ks_g, Phi);
        upd(ks_e1g, Fe1_g);
        upd(ks_e2g, Fe2_g);
        upd(ks_e1ig, Fe1_ig);
        upd(ks_e1e, Fe1_e);
    }
    res.ks_gauss = ks_g;
    res.ks_edge1_geom = ks_e1g;
    res.ks_edge2_geom = ks_e2g;
    res.ks_edge1_ig = ks_e1ig;
    res.ks_edge1_emp = ks_e1e;

    // Two-pass moments for A_full, A_bulk, phi_plus
    auto calc_moments = [&](const std::vector<double>& v, double& mean, double& var, double& skew) {
        double s = 0.0;
        for (double x : v) s += x;
        mean = s / v.size();
        double s2 = 0.0, s3 = 0.0;
        for (double x : v) {
            double d = x - mean;
            s2 += d * d;
            s3 += d * d * d;
        }
        var = s2 / v.size();
        skew = (var > 0.0) ? ((s3 / v.size()) / std::pow(var, 1.5)) : 0.0;
    };
    calc_moments(A_full_vals, res.mean_A_full, res.var_A_full, res.skew_A_full);
    calc_moments(A_bulk_vals, res.mean_A_bulk, res.var_A_bulk, res.skew_A_bulk);
    double dummy_skew = 0.0;
    calc_moments(phi_vals, res.mean_phi_plus, res.var_phi_plus, dummy_skew);

    res.area_hist.fill(0);
    for (double a : A_full_vals) {
        int b = static_cast<int>(std::floor(a / 0.025));  // 60 bins over [0, 1.5)
        if (b < 0) b = 0;
        if (b >= 60) b = 59;
        res.area_hist[b]++;
    }
    return res;
}

struct F2Row {
    int deg;
    uint64_t count;
    uint64_t f2_nonterm;
    double f2_mean_K, f2_var_K;
    int f2_max_K;
    uint64_t f2_max_poly;
    double int_mean_K, int_var_K;
    int int_max_K;
    uint64_t int_max_n;
};

struct F2AltRow {
    std::string map_name;
    int deg;
    uint64_t count;
    uint64_t hit1;
    uint64_t cycles;
    uint64_t escaped_deg60;
    int max_cycle_len;
};

F2Row run_f2_degree(int d) {
    const uint64_t count = (d == 0) ? 1ULL : (1ULL << (d - 1));
    const uint64_t hi_bit = 1ULL << d;
    uint64_t nonterm = 0;
    double f2_sum = 0.0, f2_sum2 = 0.0;
    int f2_max_K = 0;
    uint64_t f2_max_poly = 0;

    double int_sum = 0.0, int_sum2 = 0.0;
    int int_max_K = 0;
    uint64_t int_max_n = 0;

    for (uint64_t mid = 0; mid < count; ++mid) {
        uint64_t p0 = hi_bit | (mid << 1) | 1ULL;
        // 1. Carry-free F2[x] Syracuse: q = (x+1)p + 1 = (p<<1) ^ p ^ 1, strip x
        uint64_t p = p0;
        int k_f2 = 0;
        while (p != 1 && k_f2 < 10000) {
            uint64_t q = (p << 1) ^ p ^ 1ULL;
            p = q >> __builtin_ctzll(q);
            ++k_f2;
        }
        if (p != 1) ++nonterm;
        f2_sum += k_f2;
        f2_sum2 += static_cast<double>(k_f2) * k_f2;
        if (k_f2 > f2_max_K) {
            f2_max_K = k_f2;
            f2_max_poly = p0;
        }

        // 2. Integer 3n+1 Syracuse on exact same odd bitstring p0
        uint64_t n = p0;
        int k_int = 0;
        while (n != 1) {
            uint64_t q = 3 * n + 1;
            n = q >> __builtin_ctzll(q);
            ++k_int;
        }
        int_sum += k_int;
        int_sum2 += static_cast<double>(k_int) * k_int;
        if (k_int > int_max_K) {
            int_max_K = k_int;
            int_max_n = p0;
        }
    }
    double f2_mean = f2_sum / count;
    double f2_var = f2_sum2 / count - f2_mean * f2_mean;
    double int_mean = int_sum / count;
    double int_var = int_sum2 / count - int_mean * int_mean;
    return {d, count, nonterm, f2_mean, f2_var, f2_max_K, f2_max_poly, int_mean, int_var, int_max_K, int_max_n};
}

F2AltRow run_f2_alt(const std::string& name, uint64_t mult_mask, int d) {
    const uint64_t count = 1ULL << (d - 1);
    const uint64_t hi_bit = 1ULL << d;
    uint64_t hit1 = 0, cycles = 0, escaped = 0;
    int max_cyc = 0;

    auto step = [&](uint64_t p) -> uint64_t {
        uint64_t q = 1ULL;  // + 1
        uint64_t m = mult_mask;
        int shift = 0;
        while (m) {
            if (m & 1ULL) q ^= (p << shift);
            m >>= 1;
            ++shift;
        }
        return q >> __builtin_ctzll(q);
    };

    for (uint64_t mid = 0; mid < count; ++mid) {
        uint64_t p0 = hi_bit | (mid << 1) | 1ULL;
        uint64_t tort = p0, hare = p0;
        bool done = false;
        for (int s = 0; s < 1000; ++s) {
            if (hare == 1) {
                ++hit1;
                done = true;
                break;
            }
            if (hare >= (1ULL << 58)) {
                ++escaped;
                done = true;
                break;
            }
            tort = step(tort);
            hare = step(hare);
            if (hare == 1) {
                ++hit1;
                done = true;
                break;
            }
            if (hare >= (1ULL << 58)) {
                ++escaped;
                done = true;
                break;
            }
            hare = step(hare);
            if (tort == hare) {
                // Measure cycle length
                int clen = 1;
                uint64_t cur = step(tort);
                while (cur != tort && clen < 2000) {
                    cur = step(cur);
                    ++clen;
                }
                if (tort == 1) {
                    ++hit1;
                } else {
                    ++cycles;
                    if (clen > max_cyc) max_cyc = clen;
                }
                done = true;
                break;
            }
        }
        if (!done) ++escaped;
    }
    return {name, d, count, hit1, cycles, escaped, max_cyc};
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic23_edgeworth_area_f2_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    const auto geom_s = geom_renewal_slopes();
    const auto ig_s = ig_renewal_slopes();

    const std::vector<int> exps = {6, 8, 10, 12, 15, 18, 21, 24};
    const int M = 200000;
    std::vector<ScaleResult> scales(exps.size());

    // Run scales in parallel (2 threads to match VM cores)
    std::vector<std::thread> workers;
    const int n_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
    for (int tid = 0; tid < n_threads; ++tid) {
        workers.emplace_back([&, tid]() {
            for (size_t idx = tid; idx < exps.size(); idx += n_threads) {
                scales[idx] = run_scale(exps[idx], M, geom_s, ig_s);
            }
        });
    }
    for (auto& w : workers) w.join();

    // Pillar 3: Exhaustive F2[x] vs Integer 3n+1 for d = 1..20
    std::vector<F2Row> f2_rows;
    f2_rows.reserve(20);
    for (int d = 1; d <= 20; ++d) {
        f2_rows.push_back(run_f2_degree(d));
    }

    // Also critical/supercritical F2[x] maps: (x^2+1)P+1 (mask=5) and (x^2+x+1)P+1 (mask=7) for d=1..14
    std::vector<F2AltRow> f2_alt_rows;
    for (int d = 4; d <= 14; d += 2) {
        f2_alt_rows.push_back(run_f2_alt("F2_x2_plus_1", 5ULL, d));
        f2_alt_rows.push_back(run_f2_alt("F2_x2_plus_x_plus_1", 7ULL, d));
    }

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6,v7,v8,v9\n";

    // Theory slopes
    out << "THEORY,GEOM,0," << geom_s.c1 << "," << geom_s.c2 << "," << geom_s.c3 << "," << geom_s.c4 << ",0,0,0,0,0\n";
    out << "THEORY,IG,0," << ig_s.c1 << "," << ig_s.c2 << "," << ig_s.c3 << "," << ig_s.c4 << ",0,0,0,0,0\n";

    // Pillar 1: Cumulants & KS
    for (const auto& s : scales) {
        out << "CUMULANTS," << s.exp10 << "," << s.samples << ","
            << s.overflows << "," << s.mean_ln_n << ","
            << s.mean_K << "," << s.k2_K << "," << s.k3_K << "," << s.k4_K << ","
            << s.skew_K << "," << s.kurt_K << ",0\n";
        out << "KS_EDGEWORTH," << s.exp10 << "," << s.samples << ","
            << s.mean_ln_n << "," << s.ks_gauss << "," << s.ks_edge1_geom << ","
            << s.ks_edge2_geom << "," << s.ks_edge1_ig << "," << s.ks_edge1_emp << ",0,0,0\n";
        out << "QUANTILES," << s.exp10 << "," << s.samples << ","
            << s.q_emp[0] << "," << s.q_emp[1] << "," << s.q_emp[2] << ","
            << s.q_emp[3] << "," << s.q_emp[4] << "," << s.q_emp[5] << ","
            << s.q_emp[6] << ",0,0\n";
    }

    // Pillar 2: Trajectory Area & Time Above n
    for (const auto& s : scales) {
        out << "AREA," << s.exp10 << "," << s.samples << ","
            << s.mean_ln_n << "," << s.mean_ln_bulk << ","
            << s.mean_A_full << "," << s.var_A_full << "," << s.skew_A_full << ","
            << s.mean_A_bulk << "," << s.var_A_bulk << ","
            << s.mean_phi_plus << "," << s.var_phi_plus << "\n";
        if (s.exp10 == 6 || s.exp10 == 12 || s.exp10 == 24) {
            for (int b = 0; b < 60; ++b) {
                double mid = (b + 0.5) * 0.025;
                out << "AREA_HIST," << s.exp10 << "," << b << ","
                    << mid << "," << s.area_hist[b] << ","
                    << (static_cast<double>(s.area_hist[b]) / (s.samples * 0.025)) << ",0,0,0,0,0,0\n";
            }
        }
    }

    // Pillar 3: Exhaustive F2[x] vs Integer
    for (const auto& r : f2_rows) {
        out << "F2_EXACT," << r.deg << "," << r.count << ","
            << r.f2_nonterm << "," << r.f2_mean_K << "," << r.f2_var_K << ","
            << r.f2_max_K << "," << r.f2_max_poly << ","
            << r.int_mean_K << "," << r.int_var_K << ","
            << r.int_max_K << "," << r.int_max_n << "\n";
    }
    for (const auto& r : f2_alt_rows) {
        out << "F2_ALT," << r.map_name << "," << r.deg << ","
            << r.count << "," << r.hit1 << "," << r.cycles << ","
            << r.escaped_deg60 << "," << r.max_cycle_len << ",0,0,0,0\n";
    }

    std::cout << "Topic 23 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    std::cout << "Geom slopes: c1=" << geom_s.c1 << " c2=" << geom_s.c2
              << " c3=" << geom_s.c3 << " c4=" << geom_s.c4 << "\n";
    std::cout << "IG   slopes: c1=" << ig_s.c1 << " c2=" << ig_s.c2
              << " c3=" << ig_s.c3 << " c4=" << ig_s.c4 << "\n";
    return 0;
}

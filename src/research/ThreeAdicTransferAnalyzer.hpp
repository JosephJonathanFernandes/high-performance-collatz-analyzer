#pragma once

#include <cstdint>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <algorithm>
#include "DataExporter.hpp"
#include "../collatz/FastSyracuseEngine.hpp"

namespace collatz {
namespace research {

/**
 * @brief Research Module 35: Exact 3-adic Syracuse Transfer Operator & Nilpotency Verifier (Theorem 8)
 *
 * Computes the exact transition matrix P_m of the Syracuse map T(n) = (3n+1)/2^{v_2(3n+1)}
 * modulo 3^m (for m = 1, 2, 3, 4: mod 3, 9, 27, 81) under the Theorem 2 i.i.d. Geom(1/2)
 * valuation law:
 *   1. Explicitly verifies exact m-step nilpotency: P_m^m has identical rows equal to the
 *      unique non-uniform stationary distribution pi_m (all non-trivial eigenvalues == 0!).
 *   2. Measures empirical 3-adic residue distributions along real Collatz trajectories
 *      (after >= m odd steps from odd starts n <= limit) and computes exact Total Variation
 *      distance TV(empirical, pi_m) vs TV(empirical, uniform_coprime).
 */
class ThreeAdicTransferAnalyzer {
public:
    static uint64_t pow3_u64(int m) {
        uint64_t r = 1;
        for (int i = 0; i < m; ++i) r *= 3ULL;
        return r;
    }

    /**
     * @brief Modular inverse of 2 mod 3^m: inv2 = (3^m + 1) / 2.
     */
    static uint64_t inv2_mod_pow3(uint64_t mod) {
        return (mod + 1ULL) >> 1;
    }

    /**
     * @brief Build exact transition matrix P_m (size mod x mod, where mod = 3^m)
     *        under V ~ Geom(1/2) on {1, 2, 3, ...}.
     *
     * Since 2 has multiplicative order phi(3^m) = 2 * 3^(m-1) mod 3^m,
     * the infinite geometric sum over V = k + t*phi(3^m) collapses EXACTLY to:
     *   P(V = k mod phi) = 2^{-k} / (1 - 2^{-phi})   for k = 1, ..., phi.
     */
    static std::vector<std::vector<long double>> build_transfer_matrix(int m) {
        const uint64_t mod = pow3_u64(m);
        const uint64_t phi = 2ULL * (mod / 3ULL);
        const uint64_t inv2 = inv2_mod_pow3(mod);

        // Precompute exact weights w[k] = 2^{-k} / (1 - 2^{-phi}) for k = 1..phi
        // and inv2_pow[k] = 2^{-k} mod 3^m
        const long double denom = 1.0L - std::ldexp(1.0L, -static_cast<int>(phi));
        std::vector<long double> w(phi + 1, 0.0L);
        std::vector<uint64_t> inv2_pow(phi + 1, 1ULL);
        for (uint64_t k = 1; k <= phi; ++k) {
            w[k] = std::ldexp(1.0L, -static_cast<int>(k)) / denom;
            inv2_pow[k] = (inv2_pow[k - 1] * inv2) % mod;
        }

        std::vector<std::vector<long double>> P(mod, std::vector<long double>(mod, 0.0L));
        for (uint64_t x = 0; x < mod; ++x) {
            uint64_t y0 = (3ULL * x + 1ULL) % mod;
            for (uint64_t k = 1; k <= phi; ++k) {
                uint64_t dst = (y0 * inv2_pow[k]) % mod;
                P[x][dst] += w[k];
            }
        }
        return P;
    }

    static std::vector<std::vector<long double>> mat_mul(
        const std::vector<std::vector<long double>>& A,
        const std::vector<std::vector<long double>>& B)
    {
        size_t n = A.size();
        std::vector<std::vector<long double>> C(n, std::vector<long double>(n, 0.0L));
        for (size_t i = 0; i < n; ++i) {
            for (size_t k = 0; k < n; ++k) {
                long double aik = A[i][k];
                if (aik == 0.0L) continue;
                for (size_t j = 0; j < n; ++j) {
                    C[i][j] += aik * B[k][j];
                }
            }
        }
        return C;
    }

    /**
     * @brief Compute exact stationary distribution pi_m via P_m^m and verify m-step nilpotency
     *        (maximum row difference across all 3^m starting states).
     */
    static std::vector<long double> compute_exact_stationary(int m, long double& out_max_row_diff) {
        auto P = build_transfer_matrix(m);
        auto Pm = P;
        for (int step = 1; step < m; ++step) {
            Pm = mat_mul(Pm, P);
        }

        const size_t n = Pm.size();
        long double max_diff = 0.0L;
        for (size_t i = 1; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                long double d = std::fabs(Pm[i][j] - Pm[0][j]);
                if (d > max_diff) max_diff = d;
            }
        }
        out_max_row_diff = max_diff;
        return Pm[0];
    }

    static void analyze(uint64_t limit = 10000000ULL) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 35: 3-adic Transfer Operator (Theorem 8)\n";
        std::cout << "Empirical Sample Limit : " << limit << " (odd starts)\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();

        // 1. Collect empirical residues mod 81 at step j = 6 of real Syracuse trajectories
        //    (step 6 >= m=4 guarantees exact mixing if Theorem 8 holds in practice!)
        constexpr uint64_t MOD81 = 81ULL;
        std::vector<uint64_t> counts81(MOD81, 0);
        uint64_t samples = 0;

        for (uint64_t n = 3; n <= limit; n += 2) {
            uint64_t cur = n;
            bool ok = true;
            for (int step = 0; step < 6; ++step) {
                if (cur == 1) { ok = false; break; }
                uint64_t nxt = cur * 3ULL + 1ULL;
                cur = nxt >> static_cast<uint32_t>(std::countr_zero(nxt));
            }
            if (ok && cur > 1) {
                counts81[cur % MOD81]++;
                ++samples;
            }
        }

        std::cout << "  Real Syracuse step-6 iterates sampled: " << samples << "\n\n";

        std::cout << std::left << std::setw(6) << "m"
                  << std::setw(8) << "Mod"
                  << std::setw(18) << "P_m^m Row Diff"
                  << std::setw(18) << "TV(Emp, pi_m)"
                  << std::setw(18) << "TV(Emp, Unif)"
                  << "Improvement\n";
        std::cout << std::string(80, '-') << "\n";

        std::stringstream csv;
        csv << "m,modulus,residue,pi_theory,emp_prob,uniform_coprime\n";

        for (int m = 1; m <= 4; ++m) {
            uint64_t mod = pow3_u64(m);
            uint64_t phi = 2ULL * (mod / 3ULL);
            long double row_diff = 0.0L;
            auto pi = compute_exact_stationary(m, row_diff);

            // Project counts81 down to mod
            std::vector<long double> emp(mod, 0.0L);
            for (uint64_t r = 0; r < MOD81; ++r) {
                emp[r % mod] += static_cast<long double>(counts81[r]) / static_cast<long double>(samples);
            }

            long double tv_pi = 0.0L;
            long double tv_unif = 0.0L;
            for (uint64_t r = 0; r < mod; ++r) {
                long double u = (r % 3ULL == 0ULL) ? 0.0L : (1.0L / static_cast<long double>(phi));
                tv_pi += 0.5L * std::fabs(emp[r] - pi[r]);
                tv_unif += 0.5L * std::fabs(emp[r] - u);
                csv << m << "," << mod << "," << r << ","
                    << std::fixed << std::setprecision(10) << static_cast<double>(pi[r]) << ","
                    << static_cast<double>(emp[r]) << "," << static_cast<double>(u) << "\n";
            }

            std::cout << std::left << std::setw(6) << m
                      << std::setw(8) << mod
                      << std::scientific << std::setprecision(2) << std::setw(18) << static_cast<double>(row_diff)
                      << std::fixed << std::setprecision(6) << std::setw(18) << static_cast<double>(tv_pi)
                      << std::setw(18) << static_cast<double>(tv_unif)
                      << std::setprecision(1) << static_cast<double>(tv_unif / std::max<long double>(tv_pi, 1e-12L)) << "x\n";

            if (m == 2) {
                std::cout << "\n  --- Exact Non-Uniform Stationary Measure pi_2 (mod 9) vs Empirical ---\n";
                for (uint64_t r : {1ULL, 2ULL, 4ULL, 5ULL, 7ULL, 8ULL}) {
                    std::cout << "    r = " << r << " mod 9 :  pi_2 = "
                              << std::fixed << std::setprecision(6) << static_cast<double>(pi[r])
                              << "   emp = " << static_cast<double>(emp[r])
                              << "   (uniform = 0.166667)\n";
                }
                std::cout << "\n";
            }
        }

        auto t1 = std::chrono::steady_clock::now();
        std::cout << "\n  Total elapsed time: " << std::fixed << std::setprecision(2)
                  << std::chrono::duration<double>(t1 - t0).count() << " s\n";

        DataExporter::export_csv("three_adic_stationary_measure.csv", csv.str());
    }
};

} // namespace research
} // namespace collatz

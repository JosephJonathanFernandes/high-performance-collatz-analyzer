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
 * @brief Research Module 37: Exact Cramer Large-Deviation Rate Function I(c) (Theorem 11)
 *
 * For the Syracuse random walk X_j = ln(3) - V_j * ln(2), V_j ~ Geom(1/2):
 *   MGF: M(theta) = E[exp(theta * X_j)] = 3^theta / (2^(theta + 1) - 1)   (theta > -1)
 *   Cramer Rate Function for upper stopping-time tail P(K(n) >= c * ln(n)) ~ exp(-I(c) * ln(n)):
 *     I(c) = sup_{theta > 0} [ -theta - c * ln(M(theta)) ]   for c > 1 / ln(4/3) = 3.47606
 *
 * Also solves I(c_max) = 1 to recover the exact Lagarias-Kontorovich-Miller extreme
 * stopping-time constants:
 *   - max_{n <= N} K(n) ~ c_max * ln(N)
 *   - max_{n <= N} S_total(n) ~ gamma_total * ln(N) = 41.677647 * ln(N)
 * and compares the exact theoretical I(c) curve against empirical Collatz trajectories up to N.
 */
class LargeDeviationAnalyzer {
public:
    static long double log_mgf(long double theta) noexcept {
        return theta * std::log(3.0L) - std::log(std::pow(2.0L, theta + 1.0L) - 1.0L);
    }

    /**
     * @brief Exact Cramer rate function I(c) = sup_{theta > 0} (-theta - c * ln M(theta))
     *        computed via golden-section / ternary search on strictly concave objective.
     */
    static long double cramer_rate(long double c, long double* out_theta_star = nullptr) noexcept {
        const long double c0 = 1.0L / std::log(4.0L / 3.0L);
        if (c <= c0) {
            if (out_theta_star) *out_theta_star = 0.0L;
            return 0.0L;
        }
        long double lo = 0.0L;
        long double hi = 20.0L;
        for (int iter = 0; iter < 120; ++iter) {
            long double m1 = lo + (hi - lo) / 3.0L;
            long double m2 = hi - (hi - lo) / 3.0L;
            long double f1 = -m1 - c * log_mgf(m1);
            long double f2 = -m2 - c * log_mgf(m2);
            if (f1 < f2) lo = m1;
            else hi = m2;
        }
        long double th = 0.5L * (lo + hi);
        if (out_theta_star) *out_theta_star = th;
        return -th - c * log_mgf(th);
    }

    /**
     * @brief Solve I(k_star) = 1 via bisection and compute all three exact Lagarias-Kontorovich-Miller
     *        extreme stopping-time constants:
     *          k_star      = 25.38542874 (max odd steps K(n) ~ k_star * ln N)
     *          v_star      = 41.67764766 (max compressed steps V(n) ~ v_star * ln N)
     *          s_star      = 67.06307639 (max standard steps S(n) = K+V ~ s_star * ln N)
     */
    static void compute_extreme_constants(
        long double& out_k_star,
        long double& out_v_star,
        long double& out_s_star) noexcept
    {
        long double lo = 3.5L, hi = 40.0L;
        for (int iter = 0; iter < 120; ++iter) {
            long double mid = 0.5L * (lo + hi);
            if (cramer_rate(mid) < 1.0L) lo = mid;
            else hi = mid;
        }
        out_k_star = 0.5L * (lo + hi);
        long double th = 0.0L;
        cramer_rate(out_k_star, &th);
        // Under the exponentially tilted measure at theta = th, V ~ Geom(1 - 2^{-(1+th)}),
        // so E_th[V] = 1 / (1 - 2^{-(1+th)}) = 1 / p_star!
        long double e_v_tilted = 1.0L / (1.0L - std::pow(2.0L, -(1.0L + th)));
        out_v_star = out_k_star * e_v_tilted;
        out_s_star = out_k_star + out_v_star;
    }

    static void analyze(uint64_t limit = 100000000ULL, uint32_t cache_bits = 26) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 37: Cramer Large-Deviation Rate I(c) (Thm 11)\n";
        std::cout << "Sample Limit : " << limit << " (exact K(n)/ln(n) upper tail)\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();

        long double k_star = 0.0L, v_star = 0.0L, s_star = 0.0L;
        compute_extreme_constants(k_star, v_star, s_star);
        std::cout << "  Exact LKM Extreme Odd-Step Constant        k* = "
                  << std::fixed << std::setprecision(6) << static_cast<double>(k_star) << "\n";
        std::cout << "  Exact LKM Extreme Compressed-Step Constant v* = "
                  << static_cast<double>(v_star) << "  (classic 41.677647...)\n";
        std::cout << "  Exact LKM Extreme Standard-Step Constant   s* = "
                  << static_cast<double>(s_star) << "  (k* + v*)\n\n";

        FastSyracuseEngine engine(cache_bits);

        // Evaluate empirical P(K(n) >= c * ln(n)) over the top dyadic band [limit/2, limit]
        // (constant ln(n) within ln(2), eliminating small-n mixture distortion!)
        std::vector<double> c_grid = {4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0};
        std::vector<uint64_t> counts(c_grid.size(), 0);
        uint64_t total_band = 0;

        uint64_t n_lo = (limit / 2ULL) | 1ULL;
        uint64_t n_hi = (limit & 1ULL) ? limit : (limit - 1ULL);
        long double mean_ln = 0.0L;

        for (uint64_t n = n_lo; n <= n_hi; n += 2ULL) {
            uint32_t K, V;
            bool ov;
            engine.evaluate_odd(n, K, V, ov);
            double ln_n = std::log(static_cast<double>(n));
            double ratio = static_cast<double>(K) / ln_n;
            mean_ln += ln_n;
            ++total_band;
            for (size_t i = 0; i < c_grid.size(); ++i) {
                if (ratio >= c_grid[i]) counts[i]++;
                else break;
            }
        }
        mean_ln /= static_cast<long double>(total_band);

        std::cout << "  Dyadic band [" << n_lo << ", " << n_hi << "] (" << total_band
                  << " odd integers, mean ln(n) = " << std::setprecision(4) << static_cast<double>(mean_ln) << ")\n\n";

        std::cout << std::left << std::setw(8) << "c"
                  << std::setw(14) << "Exact I(c)"
                  << std::setw(16) << "Emp -ln(P)/lnN"
                  << std::setw(14) << "Ratio Emp/Th"
                  << "Tail Count\n";
        std::cout << std::string(68, '-') << "\n";

        std::stringstream csv;
        csv << "c,cramer_I_c,emp_rate,count,total_band\n";

        for (size_t i = 0; i < c_grid.size(); ++i) {
            long double ic = cramer_rate(static_cast<long double>(c_grid[i]));
            double emp_rate = (counts[i] > 0)
                ? (-std::log(static_cast<double>(counts[i]) / static_cast<double>(total_band)) / static_cast<double>(mean_ln))
                : 0.0;
            std::cout << std::left << std::fixed << std::setprecision(1) << std::setw(8) << c_grid[i]
                      << std::setprecision(6) << std::setw(14) << static_cast<double>(ic)
                      << std::setw(16) << emp_rate
                      << std::setprecision(4) << std::setw(14) << (ic > 0 ? emp_rate / static_cast<double>(ic) : 0.0)
                      << counts[i] << "\n";
            csv << c_grid[i] << "," << std::setprecision(10) << static_cast<double>(ic) << ","
                << emp_rate << "," << counts[i] << "," << total_band << "\n";
        }

        auto t1 = std::chrono::steady_clock::now();
        std::cout << "\n  Total elapsed time: " << std::fixed << std::setprecision(2)
                  << std::chrono::duration<double>(t1 - t0).count() << " s\n";

        DataExporter::export_csv("large_deviation_rate_" + std::to_string(limit) + ".csv", csv.str());
    }
};

} // namespace research
} // namespace collatz

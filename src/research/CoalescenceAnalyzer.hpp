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
 * @brief Research Module 38: Exact 2-adic Coalescence Congruence Classes (Theorem 12)
 *
 * Proves and certifies exact lower bounds on the natural density of adjacent integer pairs
 * (n, n+1) that have IDENTICAL total Collatz stopping time S(n) = S(n+1) because their
 * compressed trajectories coalesce after exactly t steps:
 *   C^(t)(2^k * q + r) == C^(t)(2^k * q + r + 1)   for ALL q >= 0!
 *
 * Algebraically, for any r in [0, 2^k - 1] with r + 1 < 2^k (or handling wraparound):
 *   C^(t)(2^k * q + r) = 3^{a1} * 2^{k-t} * q + b1
 *   C^(t)(2^k * q + r + 1) = 3^{a2} * 2^{k-t} * q + b2
 * These are IDENTICAL for all q >= 0 if and only if a1 == a2 AND b1 == b2!
 *
 * For example, at k = 3 (mod 8), r = 4:
 *   8q + 4 -> 4q + 2 -> 2q + 1 -> 3q + 2  (a1 = 1, b1 = 2)
 *   8q + 5 -> 12q + 8 -> 6q + 4 -> 3q + 2 (a2 = 1, b2 = 2)
 * proving unconditionally that >= 1/8 = 12.5% of all adjacent pairs coalesce in <= 3 steps!
 * Extending to k = 20 certifies exact rational lower bounds on P(S(n) = S(n+1)).
 */
class CoalescenceAnalyzer {
public:
    struct CoalescenceLevel {
        int k;
        uint64_t exact_coalescing_classes;
        double certified_density_pct;
    };

    /**
     * @brief Exact enumeration of all residue classes r mod 2^k where (n, n+1) coalesce
     *        identically for all q >= 0 within <= k compressed steps (exact affine identity).
     */
    static CoalescenceLevel certify_level(int k) {
        const uint64_t mod = 1ULL << k;
        uint64_t coalescing = 0;

        for (uint64_t r = 0; r < mod; ++r) {
            // Track affine form (a, b) for x = 2^k * q + r and y = 2^k * q + r + 1
            // After j compressed steps (j <= k):
            //   x_j = 3^{a1} * 2^{k-j} * q + b1
            //   y_j = 3^{a2} * 2^{k-j} * q + b2
            // Note: for r = mod - 1, r + 1 = mod = 2^k * 1 + 0, so we set initial b2 = mod
            // and the exact linear recurrence works identically for ALL r in [0, 2^k - 1]!
            uint64_t b1 = r;
            uint64_t b2 = r + 1ULL;
            int a1 = 0, a2 = 0;
            bool merged = false;

            for (int j = 1; j <= k; ++j) {
                if (b1 & 1ULL) {
                    b1 = (3ULL * b1 + 1ULL) >> 1;
                    ++a1;
                } else {
                    b1 >>= 1;
                }
                if (b2 & 1ULL) {
                    b2 = (3ULL * b2 + 1ULL) >> 1;
                    ++a2;
                } else {
                    b2 >>= 1;
                }
                if (a1 == a2 && b1 == b2) {
                    merged = true;
                    break;
                }
            }
            if (merged) ++coalescing;
        }

        double pct = 100.0 * static_cast<double>(coalescing) / static_cast<double>(mod);
        return {k, coalescing, pct};
    }

    static void analyze(uint64_t emp_limit = 50000000ULL, int max_k = 20) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 38: Exact 2-adic Coalescence Density (Thm 12)\n";
        std::cout << "Certifying unconditional lower bounds on P(S(n) = S(n+1))\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();

        std::cout << std::left << std::setw(6) << "k"
                  << std::setw(14) << "Mod 2^k"
                  << std::setw(18) << "Exact Classes"
                  << "Proved Lower Bound P(S(n)=S(n+1))\n";
        std::cout << std::string(64, '-') << "\n";

        std::stringstream csv;
        csv << "k,mod,coalescing_classes,certified_lower_bound_pct\n";

        for (int k = 3; k <= max_k; ++k) {
            auto lv = certify_level(k);
            csv << lv.k << "," << (1ULL << lv.k) << "," << lv.exact_coalescing_classes << ","
                << std::fixed << std::setprecision(8) << lv.certified_density_pct << "\n";
            if (k <= 8 || k == 10 || k == 12 || k == 14 || k == 16 || k == 18 || k == max_k) {
                std::cout << std::left << std::setw(6) << lv.k
                          << std::setw(14) << (1ULL << lv.k)
                          << std::setw(18) << lv.exact_coalescing_classes
                          << std::fixed << std::setprecision(6) << lv.certified_density_pct << "%\n";
            }
        }

        // Empirical total-stopping-time equality P(S(n) == S(n+1)) up to emp_limit using FastSyracuseEngine
        uint32_t cbits = 25; // 2^25 odd entries -> covers odd m < 67,108,864 (> 50M!)
        if (emp_limit >= (1ULL << 26)) cbits = 26;
        FastSyracuseEngine engine(cbits);

        auto get_total_steps = [&](uint64_t n) -> uint32_t {
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(n));
            uint64_t odd = n >> tz;
            if (odd == 1ULL) return tz;
            uint32_t K, V;
            bool ov;
            engine.evaluate_odd(odd, K, V, ov);
            return tz + K + V;
        };

        uint64_t eq_count = 0;
        uint32_t prev_s = get_total_steps(1);
        for (uint64_t n = 2; n <= emp_limit; ++n) {
            uint32_t cur_s = get_total_steps(n);
            if (cur_s == prev_s) ++eq_count;
            prev_s = cur_s;
        }
        double emp_pct = 100.0 * static_cast<double>(eq_count) / static_cast<double>(emp_limit - 1ULL);

        auto t1 = std::chrono::steady_clock::now();
        std::cout << "\n  Empirical P(S(n) = S(n+1)) for n <= " << emp_limit << " : "
                  << std::fixed << std::setprecision(6) << emp_pct << "% (" << eq_count << " pairs)\n";
        std::cout << "  Total elapsed time: " << std::setprecision(2)
                  << std::chrono::duration<double>(t1 - t0).count() << " s\n";

        DataExporter::export_csv("coalescence_density_k" + std::to_string(max_k) + ".csv", csv.str());
    }
};

} // namespace research
} // namespace collatz

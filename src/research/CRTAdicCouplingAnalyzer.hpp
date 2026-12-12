#pragma once

#include <cstdint>
#include <vector>
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include "DataExporter.hpp"
#include "../collatz/FastSyracuseEngine.hpp"

namespace collatz {
namespace research {

/**
 * @brief Research Module 39: Exact CRT (2^a, 3^b)-adic Asymmetric Coupling Analyzer (Theorem 13)
 *
 * Proves and empirically certifies the exact asymmetric coupling between the 2-adic valuation
 * v_2(3n+1) and 3-adic residues n mod 3, T(n) mod 3:
 *   1. Forward independence (CRT): Because gcd(2^{a+1}, 3^m) = 1, the NEXT valuation v_2(3n+1)
 *      is EXACTLY independent of n mod 3 (E[v_2 | n = 0,1,2 mod 3] == 2.000000 identically).
 *   2. Backward deterministic parity lock: Because T(n) = (3n+1)/2^{v_2} == 2^{-v_2} (mod 3),
 *      T(n) == 1 (mod 3) iff v_2 is EVEN, and T(n) == 2 (mod 3) iff v_2 is ODD!
 *      Consequently:
 *        E[v_2 | T(n) == 1 mod 3] = E[V | V even] = 8/3 = 2.666667  (drift ln(3) - 8/3*ln(2) = -0.749780)
 *        E[v_2 | T(n) == 2 mod 3] = E[V | V odd]  = 5/3 = 1.666667  (drift ln(3) - 5/3*ln(2) = -0.056633)
 *      an EXACT 1.000000-bit (ln 2) contraction gap between iterates == 1 vs 2 (mod 3)!
 */
class CRTAdicCouplingAnalyzer {
public:
    static void analyze(uint64_t limit = 100000000ULL) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 39: CRT (2^a, 3^b)-adic Coupling (Thm 13)\n";
        std::cout << "Sample Limit : " << limit << " (odd integers)\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();

        std::array<uint64_t, 3> cnt_start{};
        std::array<uint64_t, 3> sum_v2_start{};

        std::array<uint64_t, 3> cnt_dest{};
        std::array<uint64_t, 3> sum_v2_dest{};

        for (uint64_t n = 3; n <= limit; n += 2) {
            uint64_t nxt = n * 3ULL + 1ULL;
            uint32_t v2 = static_cast<uint32_t>(std::countr_zero(nxt));
            uint64_t tn = nxt >> v2;

            uint64_t r_start = n % 3ULL;
            uint64_t r_dest = tn % 3ULL;

            cnt_start[r_start]++;
            sum_v2_start[r_start] += v2;

            cnt_dest[r_dest]++;
            sum_v2_dest[r_dest] += v2;
        }

        const double LN2 = std::log(2.0);
        const double LN3 = std::log(3.0);

        std::cout << "--- 1. Forward Independence: E[v_2(3n+1) | n mod 3] (Theory: 2.000000 for all r) ---\n";
        for (int r = 0; r < 3; ++r) {
            double avg = static_cast<double>(sum_v2_start[r]) / static_cast<double>(cnt_start[r]);
            std::cout << "  n == " << r << " (mod 3) :  count = " << std::setw(10) << cnt_start[r]
                      << "   E[v_2] = " << std::fixed << std::setprecision(8) << avg
                      << "   (err = " << std::showpos << (avg - 2.0) << std::noshowpos << ")\n";
        }

        std::cout << "\n--- 2. Backward Parity Lock: E[v_2(3n+1) | T(n) mod 3] (EXACT 1.000000-bit gap!) ---\n";
        std::array<double, 3> theory_dest = {0.0, 8.0 / 3.0, 5.0 / 3.0};
        for (int r = 0; r < 3; ++r) {
            if (cnt_dest[r] == 0) {
                std::cout << "  T(n) == " << r << " (mod 3) :  count = 0          (IMPOSSIBLE: 3n+1 == 1 mod 3)\n";
            } else {
                double avg = static_cast<double>(sum_v2_dest[r]) / static_cast<double>(cnt_dest[r]);
                double drift = LN3 - avg * LN2;
                double th_drift = LN3 - theory_dest[r] * LN2;
                std::cout << "  T(n) == " << r << " (mod 3) :  count = " << std::setw(10) << cnt_dest[r]
                          << "   E[v_2] = " << std::fixed << std::setprecision(8) << avg
                          << " (theory " << theory_dest[r] << ", err " << std::showpos << (avg - theory_dest[r]) << std::noshowpos << ")"
                          << "   drift = " << std::setprecision(6) << drift << " (theory " << th_drift << ")\n";
            }
        }

        double gap = (static_cast<double>(sum_v2_dest[1]) / cnt_dest[1])
                   - (static_cast<double>(sum_v2_dest[2]) / cnt_dest[2]);
        auto t1 = std::chrono::steady_clock::now();
        std::cout << "\n  Measured 3-adic Contraction Gap  E[v_2 | T==1] - E[v_2 | T==2] = "
                  << std::fixed << std::setprecision(8) << gap << "  (exact theory: 1.00000000)\n";
        std::cout << "  Total elapsed time: " << std::setprecision(2)
                  << std::chrono::duration<double>(t1 - t0).count() << " s\n";

        std::stringstream csv;
        csv << "direction,residue_mod3,count,emp_mean_v2,theory_mean_v2\n";
        for (int r = 0; r < 3; ++r) {
            double avg = static_cast<double>(sum_v2_start[r]) / cnt_start[r];
            csv << "start," << r << "," << cnt_start[r] << "," << std::setprecision(10) << avg << ",2.0\n";
        }
        for (int r = 1; r <= 2; ++r) {
            double avg = static_cast<double>(sum_v2_dest[r]) / cnt_dest[r];
            csv << "dest," << r << "," << cnt_dest[r] << "," << std::setprecision(10) << avg << "," << theory_dest[r] << "\n";
        }
        DataExporter::export_csv("crt_2_3_adic_coupling.csv", csv.str());
    }
};

} // namespace research
} // namespace collatz

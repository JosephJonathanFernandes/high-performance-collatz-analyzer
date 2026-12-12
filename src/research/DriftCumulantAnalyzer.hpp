#pragma once

#include <cstdint>
#include <vector>
#include <cmath>
#include <thread>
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
 * @brief Research Module 34: Exact Stopping-Time Cumulants & First-Passage Variance Law (Theorem 6)
 *
 * Measures exact moments of the odd stopping time K(n) and additive perturbation eps(n)
 * across logarithmic checkpoints up to N = 10^9 using FastSyracuseEngine:
 *   - Mean excess:      Delta_K(N) = E[K] - E[ln n] / |ln(3/4)|
 *   - Scaled variance:  Var(K) / E[ln n]   (Theory: sigma^2 / |m|^3 = 2*(ln 2)^2 / (ln(4/3))^3 = 40.35916)
 *   - Scaled skewness:  Skew(K) * sqrt(E[ln n])  (Theory IG: 3 * sigma / sqrt(|m|) = 5.4793)
 *   - Exact second-order Jensen cumulant prediction of beta_1 = -sigma^2 + |m|*(c_K - eps_bar)
 */
class DriftCumulantAnalyzer {
public:
    struct CumulantRow {
        uint64_t limit;
        long double mean_ln;
        long double mean_K;
        long double delta_K;           // E[K] - E[ln n]/|m|
        long double var_K;
        long double var_K_over_ln;     // -> 2*(ln 2)^2 / |ln(3/4)|^3 = 40.35916
        long double skew_K;
        long double mean_eps_over_K;
        long double implied_eps_bar;   // E[eps/K] * E[K]
        long double exact_mu;
    };

    static void analyze(uint64_t limit = 1000000000ULL, uint32_t cache_bits = 26, int threads = 0) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 34: Exact Stopping-Time Cumulants (Thm 6)\n";
        std::cout << "Target Limit : " << limit << "\n";
        std::cout << "========================================================\n\n";

        const long double LN2 = std::log(2.0L);
        const long double ABS_M = std::log(4.0L / 3.0L);
        const long double SIGMA2 = 2.0L * LN2 * LN2;
        const long double THEORY_VAR_SLOPE = SIGMA2 / (ABS_M * ABS_M * ABS_M); // 40.35916...

        auto t0 = std::chrono::steady_clock::now();
        FastSyracuseEngine engine(cache_bits);
        if (threads <= 0) {
            threads = static_cast<int>(std::thread::hardware_concurrency());
            if (threads <= 0) threads = 2;
        }

        std::vector<uint64_t> base_cps = {
            1000000ULL, 10000000ULL, 50000000ULL, 100000000ULL, 500000000ULL, 1000000000ULL
        };
        std::vector<uint64_t> cps;
        for (uint64_t c : base_cps) if (c <= limit) cps.push_back(c);
        if (cps.empty() || cps.back() != limit) cps.push_back(limit);

        CompensatedSum c_K, c_K2, c_K3, c_ln, c_mu, c_neg_lnK;
        uint64_t cum_cnt = 0;
        uint64_t prev_end = 1;

        std::cout << "  Theoretical IG Variance Slope  sigma^2 / |m|^3 = "
                  << std::fixed << std::setprecision(6) << static_cast<double>(THEORY_VAR_SLOPE) << "\n\n";

        std::cout << std::left << std::setw(13) << "Limit N"
                  << std::setw(10) << "E[K]"
                  << std::setw(11) << "Delta_K"
                  << std::setw(12) << "Var(K)"
                  << std::setw(13) << "Var(K)/lnN"
                  << std::setw(10) << "Skew(K)"
                  << "E[eps/K]*E[K]\n";
        std::cout << std::string(85, '-') << "\n";

        std::stringstream csv;
        csv << "limit,mean_ln,mean_K,delta_K,var_K,var_K_over_ln,skew_K,mean_eps_over_K,implied_eps_bar,exact_mu\n";

        for (uint64_t cp : cps) {
            uint64_t seg_lo = (prev_end + 1ULL) | 1ULL;
            if (seg_lo < 3ULL) seg_lo = 3ULL;
            uint64_t seg_hi = (cp & 1ULL) ? cp : (cp - 1ULL);

            if (seg_lo <= seg_hi) {
                uint64_t total_odds = ((seg_hi - seg_lo) >> 1) + 1ULL;
                int active = static_cast<int>(std::min<uint64_t>(threads, total_odds));
                uint64_t chunk = total_odds / active;

                struct WAcc {
                    CompensatedSum K, K2, K3, ln_n, mu, neg_lnK;
                    uint64_t cnt = 0;
                };
                std::vector<WAcc> accs(active);
                std::vector<std::thread> ths;
                ths.reserve(active);

                for (int t = 0; t < active; ++t) {
                    uint64_t ilo = static_cast<uint64_t>(t) * chunk;
                    uint64_t ihi = (t == active - 1) ? total_odds : (ilo + chunk);
                    uint64_t nlo = seg_lo + (ilo << 1);
                    uint64_t nhi = seg_lo + ((ihi - 1ULL) << 1);

                    ths.emplace_back([&, t, nlo, nhi]() {
                        WAcc loc;
                        const double dLN2 = 0.693147180559945309417232121458;
                        const double dLN3 = 1.098612288668109691395245236923;
                        for (uint64_t n = nlo; n <= nhi; n += 2ULL) {
                            uint32_t K, V;
                            bool ov;
                            engine.evaluate_odd(n, K, V, ov);
                            double dK = static_cast<double>(K);
                            double invK = 1.0 / dK;
                            double ln_v = std::log(static_cast<double>(n));
                            double drift = dLN3 - (static_cast<double>(V) * dLN2) * invK;

                            loc.K.add(dK);
                            loc.K2.add(dK * dK);
                            loc.K3.add(dK * dK * dK);
                            loc.ln_n.add(ln_v);
                            loc.mu.add(drift);
                            loc.neg_lnK.add(-ln_v * invK);
                            ++loc.cnt;
                        }
                        accs[t] = loc;
                    });
                }
                for (auto& th : ths) th.join();
                for (const auto& a : accs) {
                    c_K.merge(a.K);
                    c_K2.merge(a.K2);
                    c_K3.merge(a.K3);
                    c_ln.merge(a.ln_n);
                    c_mu.merge(a.mu);
                    c_neg_lnK.merge(a.neg_lnK);
                    cum_cnt += a.cnt;
                }
            }
            prev_end = cp;

            long double invN = 1.0L / static_cast<long double>(cum_cnt);
            long double mK = c_K.value() * invN;
            long double mK2 = c_K2.value() * invN;
            long double mK3 = c_K3.value() * invN;
            long double mln = c_ln.value() * invN;
            long double mu = c_mu.value() * invN;
            long double neg_lnK = c_neg_lnK.value() * invN;
            long double epsK = neg_lnK - mu;

            long double varK = mK2 - mK * mK;
            long double sdK = std::sqrt(varK);
            long double central3 = mK3 - 3.0L * mK * mK2 + 2.0L * mK * mK * mK;
            long double skewK = central3 / (sdK * sdK * sdK);
            long double deltaK = mK - mln / ABS_M;
            long double var_over_ln = varK / mln;

            std::cout << std::left << std::setw(13) << cp
                      << std::fixed << std::setprecision(4) << std::setw(10) << static_cast<double>(mK)
                      << std::setw(11) << static_cast<double>(deltaK)
                      << std::setprecision(2) << std::setw(12) << static_cast<double>(varK)
                      << std::setprecision(4) << std::setw(13) << static_cast<double>(var_over_ln)
                      << std::setw(10) << static_cast<double>(skewK)
                      << std::setprecision(6) << static_cast<double>(epsK * mK) << "\n";

            csv << cp << "," << std::fixed << std::setprecision(10)
                << static_cast<double>(mln) << "," << static_cast<double>(mK) << ","
                << static_cast<double>(deltaK) << "," << static_cast<double>(varK) << ","
                << static_cast<double>(var_over_ln) << "," << static_cast<double>(skewK) << ","
                << static_cast<double>(epsK) << "," << static_cast<double>(epsK * mK) << ","
                << static_cast<double>(mu) << "\n";
        }

        auto t1 = std::chrono::steady_clock::now();
        std::cout << "\n  Total elapsed time: " << std::fixed << std::setprecision(2)
                  << std::chrono::duration<double>(t1 - t0).count() << " s\n";

        DataExporter::export_csv("drift_cumulants_" + std::to_string(limit) + ".csv", csv.str());
    }
};

} // namespace research
} // namespace collatz

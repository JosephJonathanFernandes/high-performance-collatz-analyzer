#pragma once

#include <iostream>
#include <iomanip>
#include <sstream>
#include <vector>
#include <cmath>
#include "DataExporter.hpp"
#include "../collatz/FastSyracuseEngine.hpp"

namespace collatz {
namespace research {

/**
 * @brief Research Module 31: Ultra-Fast 128-bit Exact Drift Decomposition & Blind Prediction Resolver
 *
 * Uses FastSyracuseEngine (128-bit arithmetic + 16-step 2-adic jump table + exact (K, V) cache
 * + multi-threading + Neumaier compensated summation) to compute exact drift statistics and
 * Theorem 1 decomposition:
 *     mu(n) = -(ln(n) + eps(n)) / K(n)
 * across logarithmic checkpoints up to limit (e.g., 50B or 100B).
 */
class FastDriftResearchModule {
public:
    static void analyze(uint64_t limit, uint32_t cache_bits = 26, int threads = 0) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 31: 128-bit Exact Drift Decomposition\n";
        std::cout << "Target Limit : " << limit << "\n";
        std::cout << "Cache Size   : 2^" << cache_bits << " odd entries ("
                  << ((1ULL << cache_bits) * sizeof(PackedKV) / (1024 * 1024)) << " MB, covers odd m < "
                  << (1ULL << (cache_bits + 1)) << ")\n";
        std::cout << "========================================================\n\n";

        auto t_build0 = std::chrono::steady_clock::now();
        FastSyracuseEngine engine(cache_bits);
        auto t_build1 = std::chrono::steady_clock::now();
        double build_sec = std::chrono::duration<double>(t_build1 - t_build0).count();
        std::cout << "  [Cache & 16-bit Jump Table built in " << std::fixed << std::setprecision(3)
                  << build_sec << " s]\n\n";

        // Standard research checkpoints up to limit
        std::vector<uint64_t> base_cps = {
            1000000ULL,
            10000000ULL,
            50000000ULL,
            100000000ULL,
            200000000ULL,
            500000000ULL,
            1000000000ULL,
            2000000000ULL,
            3000000000ULL,
            5000000000ULL,
            10000000000ULL,
            20000000000ULL,
            50000000000ULL,
            100000000000ULL
        };

        std::vector<uint64_t> cps;
        for (uint64_t c : base_cps) {
            if (c <= limit) cps.push_back(c);
        }
        if (cps.empty() || cps.back() != limit) {
            cps.push_back(limit);
        }

        auto stats = engine.compute_drift_checkpoints(cps, threads);

        std::cout << std::left << std::setw(14) << "Limit N"
                  << std::setw(14) << "Exact mu(N)"
                  << std::setw(14) << "E[-ln(n)/K]"
                  << std::setw(13) << "E[eps/K]"
                  << std::setw(10) << "E[K]"
                  << std::setw(10) << "MaxSteps"
                  << std::setw(10) << "u64_Ov"
                  << "Time(s)\n";
        std::cout << std::string(95, '-') << "\n";

        std::stringstream csv;
        csv << "limit,odd_count,mu,mean_neg_ln_over_K,mean_eps_over_K,mean_K,mean_V,mean_inv_K,max_steps_n,max_total_steps,u64_overflows,elapsed_sec\n";

        for (const auto& s : stats) {
            std::cout << std::left << std::setw(14) << s.limit
                      << std::fixed << std::setprecision(8) << std::setw(14) << static_cast<double>(s.mu)
                      << std::setw(14) << static_cast<double>(s.mean_neg_ln_over_K)
                      << std::setw(13) << static_cast<double>(s.mean_eps_over_K)
                      << std::setprecision(3) << std::setw(10) << static_cast<double>(s.mean_K)
                      << std::setw(10) << s.max_total_steps
                      << std::setw(10) << s.u64_overflow_count
                      << std::setprecision(2) << s.elapsed_sec << "\n";

            csv << s.limit << "," << s.odd_count << ","
                << std::fixed << std::setprecision(12) << static_cast<double>(s.mu) << ","
                << static_cast<double>(s.mean_neg_ln_over_K) << ","
                << static_cast<double>(s.mean_eps_over_K) << ","
                << std::setprecision(8) << static_cast<double>(s.mean_K) << ","
                << static_cast<double>(s.mean_V) << ","
                << std::setprecision(12) << static_cast<double>(s.mean_inv_K) << ","
                << s.max_steps_n << "," << s.max_total_steps << ","
                << s.u64_overflow_count << ","
                << std::setprecision(3) << s.elapsed_sec << "\n";
        }

        DataExporter::export_csv("exact_drift_decomposition_" + std::to_string(limit) + ".csv", csv.str());
    }

    static void analyze_segment(uint64_t start_exclusive, uint64_t end_inclusive, uint32_t cache_bits = 28, int threads = 0) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 31b: Resumable Segment 128-bit Drift\n";
        std::cout << "Segment      : (" << start_exclusive << ", " << end_inclusive << "]\n";
        std::cout << "Cache Size   : 2^" << cache_bits << " odd entries ("
                  << ((1ULL << cache_bits) * sizeof(PackedKV) / (1024 * 1024)) << " MB)\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();
        FastSyracuseEngine engine(cache_bits);
        auto t1 = std::chrono::steady_clock::now();
        std::cout << "  [Cache built in " << std::fixed << std::setprecision(3)
                  << std::chrono::duration<double>(t1 - t0).count() << " s]\n";

        auto s = engine.compute_drift_segment(start_exclusive, end_inclusive, threads);
        std::cout << "  odd_count          : " << s.odd_count << "\n";
        std::cout << "  segment mu         : " << std::fixed << std::setprecision(12) << static_cast<double>(s.mu) << "\n";
        std::cout << "  segment E[-ln(n)/K]: " << static_cast<double>(s.mean_neg_ln_over_K) << "\n";
        std::cout << "  segment E[eps/K]   : " << static_cast<double>(s.mean_eps_over_K) << "\n";
        std::cout << "  segment E[K]       : " << std::setprecision(8) << static_cast<double>(s.mean_K) << "\n";
        std::cout << "  segment E[V]       : " << static_cast<double>(s.mean_V) << "\n";
        std::cout << "  segment E[1/K]     : " << std::setprecision(12) << static_cast<double>(s.mean_inv_K) << "\n";
        std::cout << "  max_steps          : " << s.max_total_steps << " (at n = " << s.max_steps_n << ")\n";
        std::cout << "  u64_overflows      : " << s.u64_overflow_count << "\n";
        std::cout << "  elapsed_sec        : " << std::setprecision(2) << s.elapsed_sec << " s\n";

        std::stringstream csv;
        csv << "start_exclusive,end_inclusive,odd_count,mu,mean_neg_ln_over_K,mean_eps_over_K,mean_K,mean_V,mean_inv_K,max_steps_n,max_total_steps,u64_overflows,elapsed_sec\n";
        csv << start_exclusive << "," << end_inclusive << "," << s.odd_count << ","
            << std::fixed << std::setprecision(12) << static_cast<double>(s.mu) << ","
            << static_cast<double>(s.mean_neg_ln_over_K) << ","
            << static_cast<double>(s.mean_eps_over_K) << ","
            << std::setprecision(8) << static_cast<double>(s.mean_K) << ","
            << static_cast<double>(s.mean_V) << ","
            << std::setprecision(12) << static_cast<double>(s.mean_inv_K) << ","
            << s.max_steps_n << "," << s.max_total_steps << ","
            << s.u64_overflow_count << ","
            << std::setprecision(3) << s.elapsed_sec << "\n";
        DataExporter::export_csv(
            "exact_drift_segment_" + std::to_string(start_exclusive) + "_" + std::to_string(end_inclusive) + ".csv",
            csv.str());
    }
};

} // namespace research
} // namespace collatz

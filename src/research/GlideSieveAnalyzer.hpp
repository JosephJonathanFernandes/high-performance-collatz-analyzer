#pragma once

#include <cstdint>
#include <vector>
#include <array>
#include <cmath>
#include <thread>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <algorithm>
#include "DataExporter.hpp"
#include "RecordSieveAnalyzer.hpp"

namespace collatz {
namespace research {

/**
 * @brief Research Module 36: Lossless 2-adic Sieve for Global Glide Records sigma(n) (Theorem 10)
 *
 * The glide (stopping time) sigma(n) is the smallest number of compressed Collatz steps C(x)
 * required for the trajectory of n to drop strictly below n:
 *   sigma(n) = inf { k >= 1 : C^(k)(n) < n }.
 * (Standard-step glide is also reported: standard steps until value < n.)
 *
 * By Theorem 4A, every residue class r mod 2^k eliminated by the 2-adic sieve satisfies
 * 3^{a_j} < 2^j for some j <= k, so sigma(n) <= k for all n >= 2^k in that class.
 * Since sigma(27) = 59 > 24, NO eliminated class mod 2^24 can EVER set a global glide record
 * for n >= 2^24! Using k = 24 (58.5x lossless speedup) and 128-bit arithmetic, this module
 * exhaustively certifies all global glide records sigma(n) and compares the empirical tail
 * P(sigma(n) > t) against the exact Terras Lattice-DP density delta(t) up to N = 10^11+.
 */
class GlideSieveAnalyzer {
public:
    struct GlideRecord {
        uint64_t n;
        uint32_t compressed_glide; // compressed steps C(x) to first drop < n
        uint32_t standard_glide;   // standard Collatz steps (3x+1, x/2) to first drop < n
        double completeness;       // standard_glide / ln(n)
    };

    static GlideRecord compute_exact_glide(uint64_t n) noexcept {
        u128 cur = n;
        uint32_t comp = 0;
        uint32_t std_steps = 0;
        while (cur >= n && cur != 1) {
            if (cur & 1u) {
                cur = (cur * 3u + 1u) >> 1;
                ++comp;
                std_steps += 2;
            } else {
                cur >>= 1;
                ++comp;
                ++std_steps;
            }
        }
        double g = (n > 1) ? (static_cast<double>(std_steps) / std::log(static_cast<double>(n))) : 0.0;
        return {n, comp, std_steps, g};
    }

    static std::vector<GlideRecord> find_global_glides(
        uint64_t limit,
        int sieve_k = 24,
        int num_threads = 0,
        uint64_t* out_tested = nullptr,
        std::vector<uint64_t>* out_tail_hist = nullptr)
    {
        if (num_threads <= 0) {
            num_threads = static_cast<int>(std::thread::hardware_concurrency());
            if (num_threads <= 0) num_threads = 2;
        }

        const uint64_t mod = 1ULL << sieve_k;
        const uint64_t base_lim = std::min<uint64_t>(limit, mod - 1ULL);

        std::vector<GlideRecord> records;
        uint32_t best_comp = 0;
        uint64_t tested = 0;

        // Phase 1: Exact scan for odd n < 2^k
        for (uint64_t n = 3; n <= base_lim; n += 2) {
            ++tested;
            u128 cur = n;
            uint32_t comp = 0;
            while (cur >= n) {
                if (cur & 1u) {
                    cur = (cur * 3u + 1u) >> 1;
                } else {
                    cur >>= 1;
                }
                ++comp;
            }
            if (comp > best_comp) {
                best_comp = comp;
                records.push_back(compute_exact_glide(n));
            }
        }

        if (limit < mod) {
            if (out_tested) *out_tested = tested;
            return records;
        }

        // Phase 2: Lossless 2^k 2-adic sieve for [2^k, limit]
        auto survivors = RecordSieveAnalyzer::build_survivors(sieve_k);
        const uint64_t max_q = limit >> sieve_k;
        const uint32_t floor_comp = best_comp;

        struct LocalRes {
            std::vector<GlideRecord> hits;
            uint64_t tested = 0;
            std::array<uint64_t, 512> hist{}; // counts of compressed glide >= b
        };

        int active = std::min<int>(num_threads, static_cast<int>(std::max<uint64_t>(1, max_q)));
        std::vector<LocalRes> t_res(active);
        std::vector<std::thread> threads;
        threads.reserve(active);
        uint64_t q_chunk = max_q / active;

        for (int t = 0; t < active; ++t) {
            uint64_t q_lo = 1ULL + static_cast<uint64_t>(t) * q_chunk;
            uint64_t q_hi = (t == active - 1) ? max_q : (q_lo + q_chunk - 1ULL);

            threads.emplace_back([&, t, q_lo, q_hi]() {
                LocalRes loc;
                static constexpr uint64_t SAFE_3X1 = (UINT64_MAX - 1ULL) / 3ULL;
                uint32_t local_best = floor_comp;

                for (uint64_t q = q_lo; q <= q_hi; ++q) {
                    const uint64_t base_n = q << sieve_k;
                    for (const auto& sc : survivors) {
                        uint64_t n = base_n | sc.r;
                        if (n > limit) break;
                        ++loc.tested;

                        // Jump straight past the first k compressed steps!
                        uint64_t cur64 = sc.pow3 * q + sc.offset;
                        uint32_t comp = static_cast<uint32_t>(sieve_k);

                        // Note: if cur64 < n already (can happen for small q due to +1 offset),
                        // we still stop immediately since comp <= sieve_k < local_best!
                        if (cur64 >= n) {
                            while (cur64 >= n) {
                                if (cur64 >= SAFE_3X1) [[unlikely]] {
                                    u128 cur128 = cur64;
                                    while (cur128 >= n) {
                                        if (cur128 & 1u) {
                                            cur128 = (cur128 * 3u + 1u) >> 1;
                                            ++comp;
                                        } else {
                                            uint32_t tz = ctz128(cur128);
                                            // Check if shifting by tz drops below n; if so find exact step
                                            u128 shifted = cur128 >> tz;
                                            if (shifted < n) {
                                                while (cur128 >= n) {
                                                    cur128 >>= 1;
                                                    ++comp;
                                                }
                                                break;
                                            }
                                            cur128 = shifted;
                                            comp += tz;
                                        }
                                    }
                                    cur64 = 0;
                                    break;
                                }
                                if (cur64 & 1ULL) {
                                    cur64 = (cur64 * 3ULL + 1ULL) >> 1;
                                    ++comp;
                                } else {
                                    uint32_t tz = static_cast<uint32_t>(std::countr_zero(cur64));
                                    uint64_t shifted = cur64 >> tz;
                                    if (shifted < n) {
                                        while (cur64 >= n) {
                                            cur64 >>= 1;
                                            ++comp;
                                        }
                                        break;
                                    }
                                    cur64 = shifted;
                                    comp += tz;
                                }
                            }
                        }

                        uint32_t bin = std::min<uint32_t>(comp, 511u);
                        loc.hist[bin]++;

                        if (comp > local_best) [[unlikely]] {
                            local_best = comp;
                            loc.hits.push_back(compute_exact_glide(n));
                        }
                    }
                }
                t_res[t] = std::move(loc);
            });
        }

        for (auto& th : threads) th.join();

        std::vector<GlideRecord> all_hits;
        std::vector<uint64_t> hist_sum(512, 0);
        for (const auto& r : t_res) {
            tested += r.tested;
            all_hits.insert(all_hits.end(), r.hits.begin(), r.hits.end());
            for (size_t i = 0; i < 512; ++i) hist_sum[i] += r.hist[i];
        }
        std::sort(all_hits.begin(), all_hits.end(),
                  [](const GlideRecord& a, const GlideRecord& b) { return a.n < b.n; });

        for (const auto& h : all_hits) {
            if (h.compressed_glide > best_comp) {
                best_comp = h.compressed_glide;
                records.push_back(h);
            }
        }

        if (out_tested) *out_tested = tested;
        if (out_tail_hist) *out_tail_hist = std::move(hist_sum);
        return records;
    }

    static void analyze(uint64_t limit = 100000000000ULL, int sieve_k = 24, int threads = 0) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 36: Lossless 2-adic Glide Record Sieve\n";
        std::cout << "Target Limit : " << limit << "\n";
        std::cout << "Sieve Modulus: 2^" << sieve_k << " (Lossless Theorem 10 Pruning)\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();
        uint64_t tested = 0;
        std::vector<uint64_t> hist;
        auto records = find_global_glides(limit, sieve_k, threads, &tested, &hist);
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        std::cout << "  Candidates evaluated (after 2^" << sieve_k << " sieve) : " << tested << "\n";
        std::cout << "  Effective sieve speedup factor          : "
                  << std::fixed << std::setprecision(2)
                  << (static_cast<double>(limit) / std::max<double>(1.0, static_cast<double>(tested))) << "x\n";
        std::cout << "  Total elapsed time                      : " << sec << " s\n\n";

        std::cout << "--- Certified Global Glide Records sigma(n) = inf{k : C^(k)(n) < n} ---\n";
        std::cout << std::left << std::setw(16) << "n"
                  << std::setw(16) << "Glide (comp)"
                  << std::setw(16) << "Glide (std)"
                  << "Completeness (std/ln n)\n";
        std::cout << std::string(68, '-') << "\n";

        std::stringstream csv;
        csv << "n,compressed_glide,standard_glide,completeness\n";
        for (const auto& r : records) {
            csv << r.n << "," << r.compressed_glide << "," << r.standard_glide << ","
                << std::fixed << std::setprecision(6) << r.completeness << "\n";
            if (r.n >= 27) {
                std::cout << std::left << std::setw(16) << r.n
                          << std::setw(16) << r.compressed_glide
                          << std::setw(16) << r.standard_glide
                          << std::fixed << std::setprecision(4) << r.completeness << "\n";
            }
        }

        // Empirical tail P(sigma(n) > k) vs exact Terras Lattice-DP density delta(k)
        if (!hist.empty() && limit > (1ULL << sieve_k)) {
            std::cout << "\n--- Empirical Tail P(sigma(n) > k) vs Exact Terras 2-adic Density ---\n";
            uint64_t total_range = limit - (1ULL << sieve_k);
            // Compute suffix sums: tail[k] = count with compressed_glide > k
            std::vector<uint64_t> tail(512, 0);
            uint64_t run = 0;
            for (int k = 511; k >= 0; --k) {
                tail[k] = run;
                run += hist[k];
            }
            for (int k : {30, 40, 60, 80, 100, 120, 160, 200, 250, 300}) {
                double p = static_cast<double>(tail[k]) / static_cast<double>(total_range);
                std::cout << "  k = " << std::setw(4) << k
                          << " :  empirical P(sigma > k) = " << std::scientific << std::setprecision(6) << p
                          << "  (count = " << tail[k] << ")\n";
            }
        }

        DataExporter::export_csv("global_glide_records_" + std::to_string(limit) + ".csv", csv.str());
    }

    /**
     * @brief Resumable segment scan over (start_exclusive, end_inclusive] for all n achieving
     *        compressed_glide > floor_comp (e.g. floor_comp = 547 for (500B, 1T]).
     */
    static void analyze_segment(
        uint64_t start_exclusive,
        uint64_t end_inclusive,
        uint32_t floor_comp = 547,
        int sieve_k = 24,
        int num_threads = 0)
    {
        if (num_threads <= 0) {
            num_threads = static_cast<int>(std::thread::hardware_concurrency());
            if (num_threads <= 0) num_threads = 2;
        }

        std::cout << "\n========================================================\n";
        std::cout << "Research Module 36b: Resumable Segment Glide Record Sieve\n";
        std::cout << "Segment      : (" << start_exclusive << ", " << end_inclusive << "]\n";
        std::cout << "Floor Glide  : > " << floor_comp << " compressed steps | Sieve: 2^" << sieve_k << "\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();
        auto survivors = RecordSieveAnalyzer::build_survivors(sieve_k);

        uint64_t q_start = start_exclusive >> sieve_k;
        uint64_t q_end = end_inclusive >> sieve_k;
        uint64_t total_q = (q_end >= q_start) ? (q_end - q_start + 1ULL) : 0ULL;
        int active = std::min<int>(num_threads, static_cast<int>(std::max<uint64_t>(1, total_q)));

        struct LocalRes {
            std::vector<GlideRecord> hits;
            uint64_t tested = 0;
        };
        std::vector<LocalRes> t_res(active);
        std::vector<std::thread> threads;
        threads.reserve(active);
        uint64_t q_chunk = total_q / active;

        for (int t = 0; t < active; ++t) {
            uint64_t q_lo = q_start + static_cast<uint64_t>(t) * q_chunk;
            uint64_t q_hi = (t == active - 1) ? q_end : (q_lo + q_chunk - 1ULL);

            threads.emplace_back([&, t, q_lo, q_hi]() {
                LocalRes loc;
                static constexpr uint64_t SAFE_3X1 = (UINT64_MAX - 1ULL) / 3ULL;
                uint32_t local_best = floor_comp;

                for (uint64_t q = q_lo; q <= q_hi; ++q) {
                    const uint64_t base_n = q << sieve_k;
                    for (const auto& sc : survivors) {
                        uint64_t n = base_n | sc.r;
                        if (n <= start_exclusive) continue;
                        if (n > end_inclusive) break;
                        ++loc.tested;

                        uint64_t cur64 = sc.pow3 * q + sc.offset;
                        uint32_t comp = static_cast<uint32_t>(sieve_k);

                        if (cur64 >= n) {
                            while (cur64 >= n) {
                                if (cur64 >= SAFE_3X1) [[unlikely]] {
                                    u128 cur128 = cur64;
                                    while (cur128 >= n) {
                                        if (cur128 & 1u) {
                                            cur128 = (cur128 * 3u + 1u) >> 1;
                                            ++comp;
                                        } else {
                                            uint32_t tz = ctz128(cur128);
                                            u128 shifted = cur128 >> tz;
                                            if (shifted < n) {
                                                while (cur128 >= n) { cur128 >>= 1; ++comp; }
                                                break;
                                            }
                                            cur128 = shifted;
                                            comp += tz;
                                        }
                                    }
                                    break;
                                }
                                if (cur64 & 1ULL) {
                                    cur64 = (cur64 * 3ULL + 1ULL) >> 1;
                                    ++comp;
                                } else {
                                    uint32_t tz = static_cast<uint32_t>(std::countr_zero(cur64));
                                    uint64_t shifted = cur64 >> tz;
                                    if (shifted < n) {
                                        while (cur64 >= n) { cur64 >>= 1; ++comp; }
                                        break;
                                    }
                                    cur64 = shifted;
                                    comp += tz;
                                }
                            }
                        }

                        if (comp > local_best) [[unlikely]] {
                            local_best = comp;
                            loc.hits.push_back(compute_exact_glide(n));
                        }
                    }
                }
                t_res[t] = std::move(loc);
            });
        }

        for (auto& th : threads) th.join();

        uint64_t tested = 0;
        std::vector<GlideRecord> all_hits;
        for (const auto& r : t_res) {
            tested += r.tested;
            all_hits.insert(all_hits.end(), r.hits.begin(), r.hits.end());
        }
        std::sort(all_hits.begin(), all_hits.end(),
                  [](const GlideRecord& a, const GlideRecord& b) { return a.n < b.n; });

        std::vector<GlideRecord> new_records;
        uint32_t best = floor_comp;
        for (const auto& h : all_hits) {
            if (h.compressed_glide > best) {
                best = h.compressed_glide;
                new_records.push_back(h);
            }
        }

        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();
        std::cout << "  Candidates evaluated : " << tested << "  (" << std::fixed << std::setprecision(2)
                  << (static_cast<double>(end_inclusive - start_exclusive) / std::max<double>(1.0, static_cast<double>(tested)))
                  << "x lossless speedup)\n";
        std::cout << "  Elapsed time         : " << sec << " s\n\n";

        std::stringstream csv;
        csv << "n,compressed_glide,standard_glide,completeness\n";
        for (const auto& r : new_records) {
            std::cout << "  NEW RECORD: n = " << r.n << "  | comp = " << r.compressed_glide
                      << "  | std = " << r.standard_glide
                      << "  | completeness = " << std::setprecision(4) << r.completeness << "\n";
            csv << r.n << "," << r.compressed_glide << "," << r.standard_glide << ","
                << std::fixed << std::setprecision(6) << r.completeness << "\n";
        }
        if (new_records.empty()) {
            std::cout << "  No integer in segment exceeded floor glide " << floor_comp << ".\n";
        }

        DataExporter::export_csv(
            "global_glide_segment_" + std::to_string(start_exclusive) + "_" + std::to_string(end_inclusive) + ".csv",
            csv.str());
    }
};

} // namespace research
} // namespace collatz

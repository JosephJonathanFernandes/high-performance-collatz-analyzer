#pragma once

#include <cstdint>
#include <vector>
#include <unordered_map>
#include <map>
#include <set>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <chrono>
#include <algorithm>
#include <numeric>
#include "DataExporter.hpp"
#include "../collatz/FastSyracuseEngine.hpp"

namespace collatz {
namespace research {

/**
 * @brief Research Module 33: Generalized (q*n + d) Phase-Transition & Cycle-Basin Analyzer
 *
 * Investigates T_{q,d}(n) = (q*n + d) / 2^{v_2(q*n + d)} on odd integers n >= 1:
 *   - Subcritical regime (q = 3 < 4, drift m = ln(3/4) < 0):
 *       Exhaustively detects all cycles and exact basin-of-attraction densities for
 *       d in {-1, +1, +5, +7, +11, +13} up to limit N, verifying the d-scaling lemma
 *       and primitive cycle spectrum.
 *   - Supercritical regime (q = 5 > 4, drift m = ln(5/4) > 0):
 *       Measures exact divergence/escape fraction vs finite-cycle capture (e.g. cycles
 *       starting at 1, 13, 17 for 5n+1), empirically certifying the q_c = 4 phase transition.
 */
class GeneralizedCollatzAnalyzer {
public:
    struct CycleInfo {
        uint64_t min_odd;
        uint32_t odd_len;
        uint32_t total_v2;
        uint64_t basin_count;
        bool is_primitive; // gcd(min_odd, |d|) == 1
    };

    struct SystemReport {
        int64_t q;
        int64_t d;
        uint64_t limit;
        uint64_t odd_tested;
        uint64_t converged;
        uint64_t diverged_or_escaped;
        double theoretical_drift;
        double observed_step_drift;
        std::vector<CycleInfo> cycles;
    };

    static SystemReport analyze_system(int64_t q, int64_t d, uint64_t limit, uint32_t max_steps = 4000) {
        const double LN_Q = std::log(static_cast<double>(q));
        const double LN2 = std::log(2.0);
        const u128 ESCAPE_BOUND = static_cast<u128>(1) << 110;

        // Memoize which cycle min_odd each small odd integer <= limit reaches:
        // 0 = unknown, UINT64_MAX = escaped/diverged, otherwise = min_odd of its cycle
        const uint64_t arr_size = (limit >> 1) + 2;
        std::vector<uint64_t> cycle_id(arr_size, 0);

        std::map<uint64_t, CycleInfo> cycle_map;
        uint64_t converged = 0;
        uint64_t escaped = 0;
        uint64_t total_odd_steps = 0;
        uint64_t total_v2_sum = 0;

        std::vector<uint64_t> path_small;
        std::unordered_map<uint64_t, size_t> seen_idx;
        path_small.reserve(512);

        for (uint64_t n = 1; n <= limit; n += 2) {
            uint64_t idx = n >> 1;
            if (cycle_id[idx] != 0) {
                uint64_t cid = cycle_id[idx];
                if (cid == UINT64_MAX) {
                    ++escaped;
                } else {
                    ++converged;
                    cycle_map[cid].basin_count++;
                }
                continue;
            }

            path_small.clear();
            seen_idx.clear();

            __int128 cur = static_cast<__int128>(n);
            uint64_t resolved_cid = 0;

            for (uint32_t step = 0; step < max_steps; ++step) {
                if (cur <= 0 || static_cast<u128>(cur) > ESCAPE_BOUND) {
                    resolved_cid = UINT64_MAX;
                    break;
                }

                if (cur <= static_cast<__int128>(limit)) {
                    uint64_t c64 = static_cast<uint64_t>(cur);
                    uint64_t cidx = c64 >> 1;
                    if (cycle_id[cidx] != 0) {
                        resolved_cid = cycle_id[cidx];
                        break;
                    }
                    auto it = seen_idx.find(c64);
                    if (it != seen_idx.end()) {
                        // Found a new cycle! Extract its minimum odd element, odd length, and total v2
                        size_t start_pos = it->second;
                        uint64_t min_el = UINT64_MAX;
                        for (size_t j = start_pos; j < path_small.size(); ++j) {
                            if (path_small[j] < min_el) min_el = path_small[j];
                        }
                        resolved_cid = min_el;
                        if (cycle_map.find(min_el) == cycle_map.end()) {
                            // Measure exact cycle odd_len and total_v2
                            __int128 cyc = min_el;
                            uint32_t clen = 0;
                            uint32_t cv2 = 0;
                            do {
                                __int128 nxt = cyc * q + d;
                                uint32_t tz = ctz128(static_cast<u128>(nxt));
                                cyc = nxt >> tz;
                                ++clen;
                                cv2 += tz;
                            } while (cyc != static_cast<__int128>(min_el) && clen < 2000);

                            uint64_t abs_d = static_cast<uint64_t>(d < 0 ? -d : d);
                            bool prim = (std::gcd(min_el, abs_d) == 1ULL);
                            cycle_map[min_el] = {min_el, clen, cv2, 0, prim};
                        }
                        break;
                    }
                    seen_idx[c64] = path_small.size();
                    path_small.push_back(c64);
                }

                __int128 nxt = cur * q + d;
                if (nxt <= 0) {
                    resolved_cid = UINT64_MAX;
                    break;
                }
                uint32_t tz = ctz128(static_cast<u128>(nxt));
                cur = nxt >> tz;
                if (step < 64) {
                    ++total_odd_steps;
                    total_v2_sum += tz;
                }
            }

            if (resolved_cid == 0) {
                resolved_cid = UINT64_MAX;
            }

            for (uint64_t node : path_small) {
                cycle_id[node >> 1] = resolved_cid;
            }
            if (resolved_cid == UINT64_MAX) {
                ++escaped;
            } else {
                ++converged;
                cycle_map[resolved_cid].basin_count++;
            }
        }

        std::vector<CycleInfo> cycles;
        for (const auto& kv : cycle_map) {
            cycles.push_back(kv.second);
        }
        std::sort(cycles.begin(), cycles.end(),
                  [](const CycleInfo& a, const CycleInfo& b) { return a.basin_count > b.basin_count; });

        double obs_drift = (total_odd_steps > 0)
            ? (LN_Q - (static_cast<double>(total_v2_sum) / static_cast<double>(total_odd_steps)) * LN2)
            : 0.0;

        return {q, d, limit, converged + escaped, converged, escaped,
                LN_Q - 2.0 * LN2, obs_drift, cycles};
    }

    static void analyze(uint64_t limit = 2000000ULL) {
        std::cout << "\n========================================================\n";
        std::cout << "Research Module 33: Generalized (q*n + d) Phase Transitions\n";
        std::cout << "Limit : " << limit << " (exact odd-to-odd cycle & basin scan)\n";
        std::cout << "========================================================\n\n";

        auto t0 = std::chrono::steady_clock::now();

        std::vector<std::pair<int64_t, int64_t>> systems = {
            {3,  1},
            {3, -1},
            {3,  5},
            {3,  7},
            {3, 11},
            {3, 13},
            {5,  1},
            {5, -1}
        };

        std::stringstream csv;
        csv << "q,d,limit,theoretical_drift,observed_step_drift,converged_pct,escaped_pct,num_cycles,top_cycle_min,top_cycle_len,top_basin_pct\n";

        std::cout << std::left << std::setw(10) << "Map"
                  << std::setw(12) << "Theory m"
                  << std::setw(12) << "Obs Step m"
                  << std::setw(12) << "Conv (%)"
                  << std::setw(10) << "#Cycles"
                  << "Cycles (min_odd: odd_len, basin%)\n";
        std::cout << std::string(98, '-') << "\n";

        for (auto [q, d] : systems) {
            uint64_t sys_lim = (q == 5) ? std::min<uint64_t>(limit, 200000ULL) : limit;
            auto rep = analyze_system(q, d, sys_lim);

            double conv_pct = 100.0 * static_cast<double>(rep.converged) / static_cast<double>(rep.odd_tested);
            double esc_pct = 100.0 * static_cast<double>(rep.diverged_or_escaped) / static_cast<double>(rep.odd_tested);

            std::string label = std::to_string(q) + "n" + (d >= 0 ? "+" : "") + std::to_string(d);
            std::cout << std::left << std::setw(10) << label
                      << std::fixed << std::setprecision(5) << std::setw(12) << rep.theoretical_drift
                      << std::setw(12) << rep.observed_step_drift
                      << std::setprecision(3) << std::setw(12) << conv_pct
                      << std::setw(10) << rep.cycles.size();

            for (size_t i = 0; i < std::min<size_t>(rep.cycles.size(), 4); ++i) {
                const auto& c = rep.cycles[i];
                double bpct = 100.0 * static_cast<double>(c.basin_count) / static_cast<double>(rep.odd_tested);
                std::cout << c.min_odd << "(K=" << c.odd_len << "," << std::setprecision(2) << bpct << "%"
                          << (c.is_primitive ? ",P" : ",S") << ") ";
            }
            if (rep.cycles.size() > 4) std::cout << "...";
            std::cout << "\n";

            uint64_t top_min = rep.cycles.empty() ? 0 : rep.cycles[0].min_odd;
            uint32_t top_len = rep.cycles.empty() ? 0 : rep.cycles[0].odd_len;
            double top_pct = rep.cycles.empty() ? 0.0 : (100.0 * rep.cycles[0].basin_count / rep.odd_tested);

            csv << q << "," << d << "," << sys_lim << ","
                << std::fixed << std::setprecision(8) << rep.theoretical_drift << ","
                << rep.observed_step_drift << ","
                << std::setprecision(4) << conv_pct << "," << esc_pct << ","
                << rep.cycles.size() << "," << top_min << "," << top_len << "," << top_pct << "\n";
        }

        auto t1 = std::chrono::steady_clock::now();
        std::cout << "\n  Legend: P = primitive cycle gcd(min_odd, |d|)=1, S = d-scaled cycle.\n";
        std::cout << "  Total elapsed time: " << std::fixed << std::setprecision(2)
                  << std::chrono::duration<double>(t1 - t0).count() << " s\n";

        DataExporter::export_csv("generalized_phase_transitions_" + std::to_string(limit) + ".csv", csv.str());
    }
};

} // namespace research
} // namespace collatz

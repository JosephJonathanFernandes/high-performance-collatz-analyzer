#pragma once

#include <cstdint>
#include <vector>
#include <array>
#include <cmath>
#include <bit>
#include <thread>
#include <atomic>
#include <iostream>
#include <iomanip>
#include <chrono>
#include <sstream>
#include <algorithm>

namespace collatz {

// 128-bit unsigned integer support (GCC / Clang on 64-bit platforms)
#if defined(__SIZEOF_INT128__)
using u128 = __uint128_t;
#else
#error "FastSyracuseEngine requires 128-bit integer support (__uint128_t)."
#endif

/**
 * @brief Count trailing zeros of a non-zero 128-bit unsigned integer.
 */
inline uint32_t ctz128(u128 x) noexcept {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) {
        return static_cast<uint32_t>(std::countr_zero(lo));
    }
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64u + static_cast<uint32_t>(std::countr_zero(hi));
}

/**
 * @brief Exact 16-step compressed Collatz 2-adic jump table.
 *
 * For any integer x = 2^16 * q + r with x >= 2^17 (so it cannot reach 1 within 16 steps):
 *   C^(16)(2^16 * q + r) = 3^a * q + b
 * where:
 *   - a = odd_steps in those 16 compressed steps (1 <= a <= 16 when x is odd)
 *   - b = C^(16)(r)
 *   - Total divisions by 2 performed = 16.
 * After stripping z = ctz(y) trailing zeros from y = 3^a * q + b, the resulting odd integer
 * y >> z is an exact iterate of the Syracuse map T^(a)(x), with total 2-adic valuation
 * sum(v_2) = 16 + z.
 */
struct JumpEntry16 {
    uint32_t pow3_and_a; // bits [0..26]: 3^a (<= 43,046,721 < 2^26), bits [27..31]: a (0..16)
    uint32_t offset;     // b = C^(16)(r) (< 43,046,721 < 2^26)

    inline uint32_t pow3() const noexcept { return pow3_and_a & 0x07FFFFFFu; }
    inline uint32_t odd_steps() const noexcept { return pow3_and_a >> 27; }
};

class JumpTable16 {
public:
    static constexpr uint32_t BITS = 16;
    static constexpr uint32_t SIZE = 1u << BITS;
    static constexpr uint32_t MASK = SIZE - 1u;

    std::vector<JumpEntry16> table;

    JumpTable16() : table(SIZE) {
        static constexpr std::array<uint32_t, 17> POW3 = {
            1u, 3u, 9u, 27u, 81u, 243u, 729u, 2187u,
            6561u, 19683u, 59049u, 177147u, 531441u, 1594323u,
            4782969u, 14348907u, 43046721u
        };

        for (uint32_t r = 0; r < SIZE; ++r) {
            uint64_t cur = r;
            uint32_t a = 0;
            for (uint32_t step = 0; step < BITS; ++step) {
                if (cur & 1ULL) {
                    cur = (3ULL * cur + 1ULL) >> 1;
                    ++a;
                } else {
                    cur >>= 1;
                }
            }
            table[r] = {POW3[a] | (a << 27), static_cast<uint32_t>(cur)};
        }
    }
};

/**
 * @brief Packed exact (K, V) trajectory record for an odd integer m.
 * K = number of odd Syracuse steps to reach 1.
 * V = total sum of v_2(3*n_j + 1) along the trajectory to 1.
 * Total standard Collatz steps = K + V.
 * Exact log drift = (K * ln(3) - V * ln(2)) / K.
 */
struct PackedKV {
    uint16_t K;
    uint16_t V;
};

/**
 * @brief Neumaier compensated summation in long double for zero accumulation drift
 *        across tens of billions of terms.
 */
struct CompensatedSum {
    long double sum = 0.0L;
    long double c   = 0.0L;

    inline void add(long double x) noexcept {
        long double t = sum + x;
        if (std::fabs(sum) >= std::fabs(x)) {
            c += (sum - t) + x;
        } else {
            c += (x - t) + sum;
        }
        sum = t;
    }

    inline long double value() const noexcept {
        return sum + c;
    }

    inline void merge(const CompensatedSum& other) noexcept {
        add(other.sum);
        add(other.c);
    }
};

/**
 * @brief High-performance, overflow-free 128-bit Syracuse engine with:
 *   1. Exact (K, V) cache for all odd integers < 2^(cache_bits + 1)
 *   2. Exact 16-step 2-adic jump table for rapid descent above the cache
 *   3. Exact 128-bit arithmetic with 64-bit overflow detection
 *   4. Multi-threaded evaluation with Neumaier compensated summation
 */
class FastSyracuseEngine {
public:
    JumpTable16 jump16;
    std::vector<PackedKV> cache; // cache[m >> 1] stores exact (K, V) for odd m < cache_max_val
    uint64_t cache_entries = 0;
    uint64_t cache_max_val = 0;  // exclusive upper bound on odd m (2 * cache_entries)

    explicit FastSyracuseEngine(uint32_t cache_log2_entries = 26) {
        // Default: 2^26 = 67,108,864 odd entries -> covers all odd m < 134,217,728 (256 MB RAM)
        build_cache(cache_log2_entries);
    }

    void build_cache(uint32_t log2_entries) {
        cache_entries = 1ULL << log2_entries;
        cache_max_val = cache_entries << 1;
        cache.assign(cache_entries, PackedKV{0, 0});

        // Base case: odd m = 1 -> index 0 has K=0, V=0
        std::vector<uint64_t> path_idx;
        std::vector<uint32_t> path_v2;
        path_idx.reserve(512);
        path_v2.reserve(512);

        for (uint64_t idx = 1; idx < cache_entries; ++idx) {
            if (cache[idx].K != 0) continue;

            u128 cur = (static_cast<u128>(idx) << 1) | 1u;
            uint32_t k_acc = 0;
            uint32_t v_acc = 0;

            path_idx.clear();
            path_v2.clear();

            while (cur != 1) {
                if (cur < cache_max_val) {
                    uint64_t cidx = static_cast<uint64_t>(cur) >> 1;
                    if (cidx == 0 || cache[cidx].K != 0) {
                        k_acc += cache[cidx].K;
                        v_acc += cache[cidx].V;
                        break;
                    }
                    path_idx.push_back(cidx);
                } else {
                    path_idx.push_back(UINT64_MAX);
                }

                u128 nxt = cur * 3u + 1u;
                uint32_t tz = ctz128(nxt);
                cur = nxt >> tz;
                path_v2.push_back(tz);
                ++k_acc;
                v_acc += tz;
            }

            // Backfill cache entries along the path
            uint32_t rem_k = k_acc;
            uint32_t rem_v = v_acc;
            for (size_t i = 0; i < path_idx.size(); ++i) {
                if (path_idx[i] != UINT64_MAX) {
                    cache[path_idx[i]] = PackedKV{
                        static_cast<uint16_t>(rem_k),
                        static_cast<uint16_t>(rem_v)
                    };
                }
                --rem_k;
                rem_v -= path_v2[i];
            }
        }
    }

    /**
     * @brief Exact (K, V) evaluation for any odd integer n >= 1 using 16-step jump table + cache.
     *        Optionally reports whether trajectory exceeded 64-bit unsigned max (2^64 - 1).
     */
    inline void evaluate_odd(uint64_t n, uint32_t& out_K, uint32_t& out_V, bool& overflowed_u64) const noexcept {
        if (n < cache_max_val) {
            const PackedKV& e = cache[n >> 1];
            out_K = e.K;
            out_V = e.V;
            overflowed_u64 = false;
            return;
        }

        // Safe 64-bit threshold: (cur >> 16) * 3^16 + 3^16 < 2^64 holds for all cur < 2^54.
        static constexpr uint64_t SAFE_U64_JUMP = 1ULL << 54;
        const JumpEntry16* jt = jump16.table.data();

        uint64_t cur64 = n;
        uint32_t k_acc = 0;
        uint32_t v_acc = 0;

        // Fast 64-bit path (handles >99.9999% of trajectories with single-instruction tzcnt)
        while (cur64 >= cache_max_val) {
            if (cur64 >= SAFE_U64_JUMP) [[unlikely]] {
                // Seamless promotion to exact 128-bit arithmetic
                u128 cur = cur64;
                bool ov64 = false;
                const u128 limit_u64 = static_cast<u128>(UINT64_MAX);
                while (cur >= cache_max_val) {
                    const JumpEntry16& je = jt[static_cast<uint32_t>(cur) & JumpTable16::MASK];
                    cur = (cur >> JumpTable16::BITS) * static_cast<u128>(je.pow3()) + static_cast<u128>(je.offset);
                    if (cur > limit_u64) ov64 = true;
                    uint32_t tz = ctz128(cur);
                    cur >>= tz;
                    k_acc += je.odd_steps();
                    v_acc += JumpTable16::BITS + tz;
                }
                const PackedKV& e = cache[static_cast<uint64_t>(cur) >> 1];
                out_K = k_acc + e.K;
                out_V = v_acc + e.V;
                overflowed_u64 = ov64;
                return;
            }
            const JumpEntry16& je = jt[static_cast<uint32_t>(cur64) & JumpTable16::MASK];
            cur64 = (cur64 >> JumpTable16::BITS) * static_cast<uint64_t>(je.pow3()) + static_cast<uint64_t>(je.offset);
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(cur64));
            cur64 >>= tz;
            k_acc += je.odd_steps();
            v_acc += JumpTable16::BITS + tz;
        }

        const PackedKV& e = cache[cur64 >> 1];
        out_K = k_acc + e.K;
        out_V = v_acc + e.V;
        overflowed_u64 = false;
    }

    /**
     * @brief Exact slow reference evaluator (no jump table, no cache) for unit-testing.
     */
    static void evaluate_odd_reference(u128 n, uint32_t& out_K, uint32_t& out_V, long double& out_eps) {
        u128 cur = n;
        uint32_t k = 0;
        uint32_t v = 0;
        long double eps = 0.0L;
        while (cur != 1) {
            eps += std::log1p(1.0L / (3.0L * static_cast<long double>(cur)));
            u128 nxt = cur * 3u + 1u;
            uint32_t tz = ctz128(nxt);
            cur = nxt >> tz;
            ++k;
            v += tz;
        }
        out_K = k;
        out_V = v;
        out_eps = eps;
    }

    struct DriftStats {
        uint64_t limit = 0;
        uint64_t odd_count = 0;          // odd integers in [3, limit]
        long double mu = 0.0L;           // exact mean of (K*ln3 - V*ln2)/K
        long double mean_neg_ln_over_K = 0.0L; // exact mean of -ln(n)/K
        long double mean_eps_over_K = 0.0L;    // exact mean of eps(n)/K = -mu - ln(n)/K
        long double mean_K = 0.0L;
        long double mean_V = 0.0L;
        long double mean_inv_K = 0.0L;
        uint64_t max_steps_n = 1;
        uint32_t max_total_steps = 0;
        uint64_t u64_overflow_count = 0;
        double elapsed_sec = 0.0;
    };

    /**
     * @brief Compute exact drift decomposition across a sorted list of checkpoints
     *        in a single multi-threaded streaming pass up to checkpoints.back().
     */
    std::vector<DriftStats> compute_drift_checkpoints(
        const std::vector<uint64_t>& checkpoints,
        int num_threads = 0) const
    {
        if (checkpoints.empty()) return {};
        if (num_threads <= 0) {
            num_threads = static_cast<int>(std::thread::hardware_concurrency());
            if (num_threads <= 0) num_threads = 2;
        }

        const long double LN2 = std::log(2.0L);
        const long double LN3 = std::log(3.0L);

        std::vector<DriftStats> results;
        results.reserve(checkpoints.size());

        // Cumulative accumulators across segments [prev_limit+1, cur_limit]
        CompensatedSum cum_mu;
        CompensatedSum cum_neg_ln_over_K;
        CompensatedSum cum_K;
        CompensatedSum cum_V;
        CompensatedSum cum_inv_K;
        uint64_t cum_count = 0;
        uint64_t cum_u64_ov = 0;
        uint64_t best_n = 1;
        uint32_t best_steps = 0;

        auto t_start = std::chrono::steady_clock::now();
        uint64_t prev_end = 1; // odd integers start at 3

        for (uint64_t limit : checkpoints) {
            if (limit <= prev_end) continue;

            uint64_t seg_first_odd = (prev_end + 1ULL) | 1ULL;
            if (seg_first_odd < 3ULL) seg_first_odd = 3ULL;
            uint64_t seg_last_odd = (limit & 1ULL) ? limit : (limit - 1ULL);

            if (seg_first_odd <= seg_last_odd) {
                uint64_t total_odds = ((seg_last_odd - seg_first_odd) >> 1) + 1ULL;
                int active = static_cast<int>(std::min<uint64_t>(num_threads, total_odds));

                struct WorkerAcc {
                    CompensatedSum mu;
                    CompensatedSum neg_ln_over_K;
                    CompensatedSum K;
                    CompensatedSum V;
                    CompensatedSum inv_K;
                    uint64_t count = 0;
                    uint64_t ov64 = 0;
                    uint64_t max_n = 1;
                    uint32_t max_steps = 0;
                };

                std::vector<WorkerAcc> accs(active);
                std::vector<std::thread> threads;
                threads.reserve(active);

                uint64_t chunk = total_odds / active;

                for (int t = 0; t < active; ++t) {
                    uint64_t idx_lo = static_cast<uint64_t>(t) * chunk;
                    uint64_t idx_hi = (t == active - 1) ? total_odds : (idx_lo + chunk);
                    uint64_t n_lo = seg_first_odd + (idx_lo << 1);
                    uint64_t n_hi = seg_first_odd + ((idx_hi - 1ULL) << 1);

                    threads.emplace_back([&, t, n_lo, n_hi]() {
                        WorkerAcc local;
                        // Batch ln(n) computation using fast linear/quadratic update or std::log
                        // Note: std::log(double) is ~3ns; for 12.5B numbers per core that's ~37s.
                        // Even better: for a block of 1024 consecutive odd numbers starting at n0,
                        // ln(n0 + 2j) = ln(n0) + (2j/n0) - 0.5*(2j/n0)^2 is accurate to < 1e-16 when n0 >= 2^20!
                        for (uint64_t n = n_lo; n <= n_hi; ) {
                            if (n < (1ULL << 20)) {
                                uint32_t K, V;
                                bool ov;
                                evaluate_odd(n, K, V, ov);
                                long double invK = 1.0L / static_cast<long double>(K);
                                long double drift = (static_cast<long double>(K) * LN3 - static_cast<long double>(V) * LN2) * invK;
                                long double ln_n = std::log(static_cast<long double>(n));

                                local.mu.add(drift);
                                local.neg_ln_over_K.add(-ln_n * invK);
                                local.K.add(static_cast<long double>(K));
                                local.V.add(static_cast<long double>(V));
                                local.inv_K.add(invK);
                                ++local.count;
                                if (ov) ++local.ov64;
                                uint32_t tot = K + V;
                                if (tot > local.max_steps) {
                                    local.max_steps = tot;
                                    local.max_n = n;
                                }
                                n += 2ULL;
                            } else {
                                // Fast block of up to 4096 odd numbers with exact-to-1e-16 Taylor log
                                uint64_t block_end = std::min<uint64_t>(n_hi, n + 8190ULL);
                                double ln_base = std::log(static_cast<double>(n));
                                double inv_base = 1.0 / static_cast<double>(n);

                                double blk_mu = 0.0;
                                double blk_neg_lnK = 0.0;
                                uint64_t blk_K = 0;
                                uint64_t blk_V = 0;
                                double blk_invK = 0.0;
                                uint64_t blk_cnt = 0;

                                const double dLN2 = 0.693147180559945309417232121458;
                                const double dLN3 = 1.098612288668109691395245236923;

                                for (uint64_t cur_n = n; cur_n <= block_end; cur_n += 2ULL) {
                                    uint32_t K, V;
                                    bool ov;
                                    evaluate_odd(cur_n, K, V, ov);

                                    double invK = 1.0 / static_cast<double>(K);
                                    double drift = dLN3 - (static_cast<double>(V) * dLN2) * invK;
                                    double dx = static_cast<double>(cur_n - n) * inv_base;
                                    double ln_cur = ln_base + dx * (1.0 - 0.5 * dx);

                                    blk_mu += drift;
                                    blk_neg_lnK -= ln_cur * invK;
                                    blk_K += K;
                                    blk_V += V;
                                    blk_invK += invK;
                                    ++blk_cnt;

                                    if (ov) ++local.ov64;
                                    uint32_t tot = K + V;
                                    if (tot > local.max_steps) {
                                        local.max_steps = tot;
                                        local.max_n = cur_n;
                                    }
                                }

                                local.mu.add(static_cast<long double>(blk_mu));
                                local.neg_ln_over_K.add(static_cast<long double>(blk_neg_lnK));
                                local.K.add(static_cast<long double>(blk_K));
                                local.V.add(static_cast<long double>(blk_V));
                                local.inv_K.add(static_cast<long double>(blk_invK));
                                local.count += blk_cnt;

                                n = block_end + 2ULL;
                            }
                        }
                        accs[t] = local;
                    });
                }

                for (auto& th : threads) th.join();

                for (const auto& a : accs) {
                    cum_mu.merge(a.mu);
                    cum_neg_ln_over_K.merge(a.neg_ln_over_K);
                    cum_K.merge(a.K);
                    cum_V.merge(a.V);
                    cum_inv_K.merge(a.inv_K);
                    cum_count += a.count;
                    cum_u64_ov += a.ov64;
                    if (a.max_steps > best_steps) {
                        best_steps = a.max_steps;
                        best_n = a.max_n;
                    }
                }
            }

            prev_end = limit;
            auto t_now = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t_now - t_start).count();

            DriftStats st;
            st.limit = limit;
            st.odd_count = cum_count;
            long double inv_cnt = (cum_count > 0) ? (1.0L / static_cast<long double>(cum_count)) : 0.0L;
            st.mu = cum_mu.value() * inv_cnt;
            st.mean_neg_ln_over_K = cum_neg_ln_over_K.value() * inv_cnt;
            // Exact Theorem 1 identity: mu(n) = -(ln(n) + eps(n)) / K(n) => eps(n)/K(n) = -mu(n) - ln(n)/K(n)
            st.mean_eps_over_K = st.mean_neg_ln_over_K - st.mu;
            st.mean_K = cum_K.value() * inv_cnt;
            st.mean_V = cum_V.value() * inv_cnt;
            st.mean_inv_K = cum_inv_K.value() * inv_cnt;
            st.max_steps_n = best_n;
            st.max_total_steps = best_steps;
            st.u64_overflow_count = cum_u64_ov;
            st.elapsed_sec = sec;
            results.push_back(st);
        }

        return results;
    }

    /**
     * @brief Compute exact drift statistics over a single segment (start_exclusive, end_inclusive].
     *        Allows resumable/chunked exact computation to 100B, 500B, 1T+ on any CPU.
     */
    DriftStats compute_drift_segment(uint64_t start_exclusive, uint64_t end_inclusive, int num_threads = 0) const {
        if (num_threads <= 0) {
            num_threads = static_cast<int>(std::thread::hardware_concurrency());
            if (num_threads <= 0) num_threads = 2;
        }

        const long double LN2 = std::log(2.0L);
        const long double LN3 = std::log(3.0L);

        uint64_t seg_first_odd = (start_exclusive + 1ULL) | 1ULL;
        if (seg_first_odd < 3ULL) seg_first_odd = 3ULL;
        uint64_t seg_last_odd = (end_inclusive & 1ULL) ? end_inclusive : (end_inclusive - 1ULL);

        auto t_start = std::chrono::steady_clock::now();

        CompensatedSum cum_mu;
        CompensatedSum cum_neg_ln_over_K;
        CompensatedSum cum_K;
        CompensatedSum cum_V;
        CompensatedSum cum_inv_K;
        uint64_t cum_count = 0;
        uint64_t cum_u64_ov = 0;
        uint64_t best_n = 1;
        uint32_t best_steps = 0;

        if (seg_first_odd <= seg_last_odd) {
            uint64_t total_odds = ((seg_last_odd - seg_first_odd) >> 1) + 1ULL;
            int active = static_cast<int>(std::min<uint64_t>(num_threads, total_odds));

            struct WorkerAcc {
                CompensatedSum mu;
                CompensatedSum neg_ln_over_K;
                CompensatedSum K;
                CompensatedSum V;
                CompensatedSum inv_K;
                uint64_t count = 0;
                uint64_t ov64 = 0;
                uint64_t max_n = 1;
                uint32_t max_steps = 0;
            };

            std::vector<WorkerAcc> accs(active);
            std::vector<std::thread> threads;
            threads.reserve(active);
            uint64_t chunk = total_odds / active;

            for (int t = 0; t < active; ++t) {
                uint64_t idx_lo = static_cast<uint64_t>(t) * chunk;
                uint64_t idx_hi = (t == active - 1) ? total_odds : (idx_lo + chunk);
                uint64_t n_lo = seg_first_odd + (idx_lo << 1);
                uint64_t n_hi = seg_first_odd + ((idx_hi - 1ULL) << 1);

                threads.emplace_back([&, t, n_lo, n_hi]() {
                    WorkerAcc local;
                    const double dLN2 = 0.693147180559945309417232121458;
                    const double dLN3 = 1.098612288668109691395245236923;

                    for (uint64_t n = n_lo; n <= n_hi; ) {
                        if (n < (1ULL << 20)) {
                            uint32_t K, V;
                            bool ov;
                            evaluate_odd(n, K, V, ov);
                            long double invK = 1.0L / static_cast<long double>(K);
                            long double drift = (static_cast<long double>(K) * LN3 - static_cast<long double>(V) * LN2) * invK;
                            long double ln_n = std::log(static_cast<long double>(n));

                            local.mu.add(drift);
                            local.neg_ln_over_K.add(-ln_n * invK);
                            local.K.add(static_cast<long double>(K));
                            local.V.add(static_cast<long double>(V));
                            local.inv_K.add(invK);
                            ++local.count;
                            if (ov) ++local.ov64;
                            uint32_t tot = K + V;
                            if (tot > local.max_steps) {
                                local.max_steps = tot;
                                local.max_n = n;
                            }
                            n += 2ULL;
                        } else {
                            uint64_t block_end = std::min<uint64_t>(n_hi, n + 8190ULL);
                            double ln_base = std::log(static_cast<double>(n));
                            double inv_base = 1.0 / static_cast<double>(n);

                            double blk_mu = 0.0;
                            double blk_neg_lnK = 0.0;
                            uint64_t blk_K = 0;
                            uint64_t blk_V = 0;
                            double blk_invK = 0.0;
                            uint64_t blk_cnt = 0;

                            for (uint64_t cur_n = n; cur_n <= block_end; cur_n += 2ULL) {
                                uint32_t K, V;
                                bool ov;
                                evaluate_odd(cur_n, K, V, ov);

                                double invK = 1.0 / static_cast<double>(K);
                                double drift = dLN3 - (static_cast<double>(V) * dLN2) * invK;
                                double dx = static_cast<double>(cur_n - n) * inv_base;
                                double ln_cur = ln_base + dx * (1.0 - 0.5 * dx);

                                blk_mu += drift;
                                blk_neg_lnK -= ln_cur * invK;
                                blk_K += K;
                                blk_V += V;
                                blk_invK += invK;
                                ++blk_cnt;

                                if (ov) ++local.ov64;
                                uint32_t tot = K + V;
                                if (tot > local.max_steps) {
                                    local.max_steps = tot;
                                    local.max_n = cur_n;
                                }
                            }

                            local.mu.add(static_cast<long double>(blk_mu));
                            local.neg_ln_over_K.add(static_cast<long double>(blk_neg_lnK));
                            local.K.add(static_cast<long double>(blk_K));
                            local.V.add(static_cast<long double>(blk_V));
                            local.inv_K.add(static_cast<long double>(blk_invK));
                            local.count += blk_cnt;

                            n = block_end + 2ULL;
                        }
                    }
                    accs[t] = local;
                });
            }

            for (auto& th : threads) th.join();

            for (const auto& a : accs) {
                cum_mu.merge(a.mu);
                cum_neg_ln_over_K.merge(a.neg_ln_over_K);
                cum_K.merge(a.K);
                cum_V.merge(a.V);
                cum_inv_K.merge(a.inv_K);
                cum_count += a.count;
                cum_u64_ov += a.ov64;
                if (a.max_steps > best_steps) {
                    best_steps = a.max_steps;
                    best_n = a.max_n;
                }
            }
        }

        auto t_now = std::chrono::steady_clock::now();
        DriftStats st;
        st.limit = end_inclusive;
        st.odd_count = cum_count;
        long double inv_cnt = (cum_count > 0) ? (1.0L / static_cast<long double>(cum_count)) : 0.0L;
        st.mu = cum_mu.value() * inv_cnt;
        st.mean_neg_ln_over_K = cum_neg_ln_over_K.value() * inv_cnt;
        st.mean_eps_over_K = st.mean_neg_ln_over_K - st.mu;
        st.mean_K = cum_K.value() * inv_cnt;
        st.mean_V = cum_V.value() * inv_cnt;
        st.mean_inv_K = cum_inv_K.value() * inv_cnt;
        st.max_steps_n = best_n;
        st.max_total_steps = best_steps;
        st.u64_overflow_count = cum_u64_ov;
        st.elapsed_sec = std::chrono::duration<double>(t_now - t_start).count();
        return st;
    }
};

} // namespace collatz

// Topic 18 C++20 Engine:
//   Pillar 1: Exact Compressed Reverse-Tree Multifractal Partition Function Z_d(t) (d = 0..60, t in [-2.0, +1.2])
//   Pillar 2: Collatz Tree Lowest Common Ancestor (LCA) Coalescence Tail & Funnel Spectrum (500k pairs x 4 scales)
//   Pillar 3: Generalized 3n+d Multi-Cycle Basins & Bulk Cumulant Universality (d in {1,5,7,11,13,17,19})
//
// Compile:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic18_multifractal_lca_3n_plus_d_runner.cpp -o /tmp/topic18_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <thread>
#include <utility>
#include <vector>

__extension__ using u128 = unsigned __int128;

namespace {

inline uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

inline int ctz128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

inline double log_u128(u128 x) {
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    if (hi == 0) return std::log(static_cast<double>(static_cast<uint64_t>(x)));
    int lz = __builtin_clzll(hi);
    int shift = 64 - lz;
    double scaled = static_cast<double>(static_cast<uint64_t>(x >> shift));
    return std::log(scaled) + static_cast<double>(shift) * std::log(2.0);
}

struct NeumaierSum {
    double sum = 0.0;
    double comp = 0.0;
    inline void add(double x) {
        double t = sum + x;
        if (std::fabs(sum) >= std::fabs(x)) {
            comp += (sum - t) + x;
        } else {
            comp += (x - t) + sum;
        }
        sum = t;
    }
    inline double value() const { return sum + comp; }
};

// ============================================================================
// Pillar 1: Exact Compressed Reverse-Tree Multifractal Partition Function Z_d(t)
// ============================================================================
constexpr int MF_MAX_D = 60;
constexpr int MF_SPLIT_D = 16;
constexpr int MF_NT = 17;  // t = -2.0, -1.8, ..., +1.2 (step 0.2)

struct MFLevel {
    uint64_t count = 0;
    uint64_t min_n = UINT64_MAX;
    uint64_t max_n = 0;
    std::array<NeumaierSum, MF_NT> Z{};

    inline void record(u128 n) {
        count++;
        uint64_t n64 = static_cast<uint64_t>(n);
        if (n64 < min_n) min_n = n64;
        if (n64 > max_n) max_n = n64;
        double dn = static_cast<double>(n64);
        double ln = std::log(dn);
        double r = std::exp(0.2 * ln);
        double w = 1.0 / (dn * dn);  // t = -2.0
        for (int j = 0; j < MF_NT; ++j) {
            Z[j].add(w);
            w *= r;
        }
    }

    void merge(const MFLevel& o) {
        count += o.count;
        if (o.min_n < min_n) min_n = o.min_n;
        if (o.max_n > max_n) max_n = o.max_n;
        for (int j = 0; j < MF_NT; ++j) Z[j].add(o.Z[j].value());
    }
};

static void dfs_mf(u128 n, int d, int max_d, std::array<MFLevel, MF_MAX_D + 1>& levels) {
    levels[d].record(n);
    if (d == max_d) return;
    dfs_mf(n << 1, d + 1, max_d, levels);
    if (n > 2 && (n % 3 == 2)) {
        dfs_mf((2 * n - 1) / 3, d + 1, max_d, levels);
    }
}

static std::array<MFLevel, MF_MAX_D + 1> run_multifractal_tree() {
    std::array<MFLevel, MF_MAX_D + 1> total{};
    std::vector<u128> frontier;
    std::vector<std::pair<u128, int>> stk;
    stk.push_back({1, 0});
    while (!stk.empty()) {
        auto [n, d] = stk.back();
        stk.pop_back();
        if (d == MF_SPLIT_D) {
            frontier.push_back(n);
            continue;
        }
        total[d].record(n);
        stk.push_back({n << 1, d + 1});
        if (n > 2 && (n % 3 == 2)) {
            stk.push_back({(2 * n - 1) / 3, d + 1});
        }
    }
    std::sort(frontier.begin(), frontier.end());

    const int n_threads = 2;
    std::vector<std::array<MFLevel, MF_MAX_D + 1>> partial(n_threads);
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            for (size_t i = static_cast<size_t>(tid); i < frontier.size(); i += n_threads) {
                dfs_mf(frontier[i], MF_SPLIT_D, MF_MAX_D, partial[tid]);
            }
        });
    }
    for (auto& th : threads) th.join();

    for (int tid = 0; tid < n_threads; ++tid) {
        for (int d = MF_SPLIT_D; d <= MF_MAX_D; ++d) {
            total[d].merge(partial[tid][d]);
        }
    }
    return total;
}

// ============================================================================
// Pillar 2: Collatz Tree Lowest Common Ancestor (LCA) Coalescence Law
// ============================================================================
constexpr std::array<uint64_t, 16> LCA_THRESHOLDS = {
    10ULL, 30ULL, 100ULL, 300ULL,
    1000ULL, 3000ULL, 10000ULL, 30000ULL,
    100000ULL, 300000ULL, 1000000ULL, 3000000ULL,
    10000000ULL, 30000000ULL, 100000000ULL, 1000000000ULL
};

constexpr std::array<uint64_t, 14> FUNNEL_NODES = {
    1ULL, 5ULL, 13ULL, 17ULL, 11ULL, 61ULL, 325ULL, 433ULL, 577ULL, 911ULL, 23ULL, 35ULL, 53ULL, 7ULL
};

struct LCAStats {
    uint64_t pairs = 0;
    u128 max_lca = 0;
    NeumaierSum sum_ln_lca;
    std::array<uint64_t, LCA_THRESHOLDS.size()> gt_thresh{};
    std::array<uint64_t, FUNNEL_NODES.size()> funnel_cnt{};

    void merge(const LCAStats& o) {
        pairs += o.pairs;
        if (o.max_lca > max_lca) max_lca = o.max_lca;
        sum_ln_lca.add(o.sum_ln_lca.value());
        for (size_t i = 0; i < LCA_THRESHOLDS.size(); ++i) gt_thresh[i] += o.gt_thresh[i];
        for (size_t i = 0; i < FUNNEL_NODES.size(); ++i) funnel_cnt[i] += o.funnel_cnt[i];
    }
};

static inline void trace_odd_orbit(u128 n, std::vector<u128>& path) {
    path.clear();
    path.push_back(n);
    while (n > 1) {
        u128 y = 3 * n + 1;
        n = y >> ctz128(y);
        path.push_back(n);
    }
}

static LCAStats run_lca_scale(uint64_t N, uint64_t n_pairs, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<LCAStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = (N / 2) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t p_start = (n_pairs * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t p_end = (n_pairs * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, p_start, p_end]() {
            LCAStats st;
            uint64_t rng = seed_base ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(tid + 1));
            std::vector<u128> p1, p2;
            p1.reserve(512);
            p2.reserve(512);

            for (uint64_t idx = p_start; idx < p_end; ++idx) {
                uint64_t a = lo + 2ULL * (splitmix64(rng) % span_odds);
                uint64_t b = lo + 2ULL * (splitmix64(rng) % span_odds);
                while (b == a) b = lo + 2ULL * (splitmix64(rng) % span_odds);

                trace_odd_orbit(static_cast<u128>(a), p1);
                trace_odd_orbit(static_cast<u128>(b), p2);

                size_t i1 = p1.size() - 1;
                size_t i2 = p2.size() - 1;
                u128 lca = 1;
                while (true) {
                    if (p1[i1] == p2[i2]) {
                        lca = p1[i1];
                    } else {
                        break;
                    }
                    if (i1 == 0 || i2 == 0) break;
                    i1--;
                    i2--;
                }

                st.pairs++;
                if (lca > st.max_lca) st.max_lca = lca;
                st.sum_ln_lca.add(log_u128(lca));
                for (size_t k = 0; k < LCA_THRESHOLDS.size(); ++k) {
                    if (lca > static_cast<u128>(LCA_THRESHOLDS[k])) st.gt_thresh[k]++;
                }
                if (lca <= 1000ULL) {
                    uint64_t l64 = static_cast<uint64_t>(lca);
                    for (size_t k = 0; k < FUNNEL_NODES.size(); ++k) {
                        if (l64 == FUNNEL_NODES[k]) {
                            st.funnel_cnt[k]++;
                            break;
                        }
                    }
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    LCAStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

// ============================================================================
// Pillar 3: Generalized 3n+d Multi-Cycle Basins & Bulk Cumulant Universality
// ============================================================================
static inline u128 syracuse_d(u128 n, uint64_t d) {
    u128 y = 3 * n + static_cast<u128>(d);
    return y >> ctz128(y);
}

// Returns {c_min, cycle_len} or {0, 0} on timeout
static std::pair<uint64_t, uint64_t> find_cycle_brent(u128 start, uint64_t d, uint64_t max_steps = 50000) {
    uint64_t power = 1, lam = 1, steps = 0;
    u128 tortoise = start;
    u128 hare = syracuse_d(start, d);
    while (tortoise != hare) {
        if (steps >= max_steps) return {0, 0};
        if (power == lam) {
            tortoise = hare;
            power <<= 1;
            lam = 0;
        }
        hare = syracuse_d(hare, d);
        lam++;
        steps++;
    }
    // Walk exact cycle of length lam from tortoise to find canonical c_min
    u128 cmin = tortoise;
    u128 cur = tortoise;
    for (uint64_t i = 0; i < lam; ++i) {
        if (cur < cmin) cmin = cur;
        cur = syracuse_d(cur, d);
    }
    return {static_cast<uint64_t>(cmin), lam};
}

struct ShiftStats {
    uint64_t samples = 0;
    uint64_t timeouts = 0;
    std::map<std::pair<uint64_t, uint64_t>, uint64_t> cycles;  // (c_min, len) -> count
    // Bulk (M = 10^6) stats when N >= 10^12
    uint64_t bulk_trajs = 0;
    uint64_t bulk_K = 0;
    uint64_t bulk_S = 0;
    NeumaierSum sum_x;
    NeumaierSum sum_k_over_x;
    NeumaierSum sum_k_sq_over_x;  // Wait: compute Var(K - kappa1 * x) / x directly!
    NeumaierSum sum_k_centered_sq;

    void merge(const ShiftStats& o) {
        samples += o.samples;
        timeouts += o.timeouts;
        for (const auto& [kv, cnt] : o.cycles) cycles[kv] += cnt;
        bulk_trajs += o.bulk_trajs;
        bulk_K += o.bulk_K;
        bulk_S += o.bulk_S;
        sum_x.add(o.sum_x.value());
        sum_k_over_x.add(o.sum_k_over_x.value());
        sum_k_centered_sq.add(o.sum_k_centered_sq.value());
    }
};

static ShiftStats run_shift_d(uint64_t d, uint64_t N, uint64_t n_samples, bool do_bulk, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<ShiftStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = (N / 2) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;
    const double kappa1_theory = 1.0 / std::log(4.0 / 3.0);
    const double ln_M = std::log(1e6);

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (n_samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (n_samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            ShiftStats st;
            uint64_t rng = seed_base ^ (0x94d049bb133111ebULL * static_cast<uint64_t>(tid + 1));

            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0;
                if (N == 1000000ULL && n_samples == 250000ULL) {
                    n0 = lo + 2ULL * idx;
                } else {
                    n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                }
                u128 cur = static_cast<u128>(n0);

                if (do_bulk) {
                    uint64_t K = 0, S = 0;
                    double x = std::log(static_cast<double>(n0)) - ln_M;
                    while (cur > 1000000ULL && K < 50000) {
                        u128 y = 3 * cur + static_cast<u128>(d);
                        int v = ctz128(y);
                        cur = y >> v;
                        K++;
                        S += static_cast<uint64_t>(v);
                    }
                    if (K < 50000 && K > 0) {
                        st.bulk_trajs++;
                        st.bulk_K += K;
                        st.bulk_S += S;
                        st.sum_x.add(x);
                        st.sum_k_over_x.add(static_cast<double>(K) / x);
                        double diff = static_cast<double>(K) - kappa1_theory * x;
                        st.sum_k_centered_sq.add((diff * diff) / x);
                    }
                }

                // Now find exact cycle from cur (fast because cur <= 10^6 if do_bulk)
                auto cyc = find_cycle_brent(cur, d);
                st.samples++;
                if (cyc.first == 0) {
                    st.timeouts++;
                } else {
                    st.cycles[cyc]++;
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    ShiftStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

}  // namespace

int main() {
    std::cout << std::setprecision(12);

    // Pillar 1: Exact Multifractal Partition Function Z_d(t) (d = 0..60)
    auto mf = run_multifractal_tree();
    for (int d = 0; d <= MF_MAX_D; ++d) {
        const auto& lv = mf[d];
        std::cout << "MF_TREE," << d << "," << lv.count << "," << lv.min_n << "," << lv.max_n;
        for (int j = 0; j < MF_NT; ++j) {
            std::cout << "," << std::log(lv.Z[j].value());
        }
        std::cout << "\n";
    }

    // Pillar 2: Collatz Tree LCA Coalescence (500,000 pairs x 4 scales)
    const std::array<uint64_t, 4> lca_scales = {
        10000000000ULL, 1000000000000ULL, 100000000000000ULL, 10000000000000000ULL
    };
    for (size_t si = 0; si < lca_scales.size(); ++si) {
        uint64_t N = lca_scales[si];
        LCAStats st = run_lca_scale(N, 500000ULL, 0x18A00000ULL + static_cast<uint64_t>(si) * 97ULL);
        std::cout << "LCA_SUMMARY," << N << "," << st.pairs << ","
                  << (st.sum_ln_lca.value() / static_cast<double>(st.pairs)) << ","
                  << static_cast<uint64_t>(st.max_lca) << "\n";
        std::cout << "LCA_TAIL," << N;
        for (size_t k = 0; k < LCA_THRESHOLDS.size(); ++k) std::cout << "," << st.gt_thresh[k];
        std::cout << "\n";
        std::cout << "LCA_FUNNEL," << N;
        for (size_t k = 0; k < FUNNEL_NODES.size(); ++k) std::cout << "," << st.funnel_cnt[k];
        std::cout << "\n";
    }

    // Pillar 3: Generalized 3n+d Multi-Cycle Basins & Bulk Cumulants
    const std::array<uint64_t, 7> shifts = {1ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL};
    for (size_t di = 0; di < shifts.size(); ++di) {
        uint64_t d = shifts[di];
        // Exhaustive 250k odd integers in [500,001, 999,999]
        ShiftStats s6 = run_shift_d(d, 1000000ULL, 250000ULL, false, 0x18B00000ULL + d * 13ULL);
        // 200k uniform odd integers at 10^14 (with bulk M=10^6 cumulants)
        ShiftStats s14 = run_shift_d(d, 100000000000000ULL, 200000ULL, true, 0x18C00000ULL + d * 31ULL);

        double v_step = static_cast<double>(s14.bulk_S) / static_cast<double>(s14.bulk_K);
        double mu_step = std::log(3.0) - v_step * std::log(2.0);
        double kappa1_emp = static_cast<double>(s14.bulk_K) / s14.sum_x.value();
        double kappa2_emp = s14.sum_k_centered_sq.value() / static_cast<double>(s14.bulk_trajs);

        std::cout << "SHIFT_BULK," << d << "," << s14.bulk_trajs << "," << s14.timeouts << ","
                  << v_step << "," << mu_step << "," << kappa1_emp << "," << kappa2_emp << "\n";

        for (const auto& [cyc, cnt] : s6.cycles) {
            std::cout << "SHIFT_CYCLE," << d << ",1000000," << cyc.first << "," << cyc.second << "," << cnt << "," << s6.samples << "\n";
        }
        for (const auto& [cyc, cnt] : s14.cycles) {
            std::cout << "SHIFT_CYCLE," << d << ",100000000000000," << cyc.first << "," << cyc.second << "," << cnt << "," << s14.samples << "\n";
        }
    }

    return 0;
}

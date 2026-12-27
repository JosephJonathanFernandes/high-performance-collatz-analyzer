// Topic 17 C++20 Engine:
//   Pillar 1: Information-Theoretic AEP Surprisal & k-gram / Binary-Parity Block Entropy (1e6..1e16, FULL & BULK)
//   Pillar 2: Real 10^16 Collatz Glide Comb (4,000,000 uniform odds, K = 1..700) for Diophantine Resonance Analysis
//   Pillar 3: Exact Zero-Sampling Compressed Reverse-Tree Enumeration (d = 0..60) & Branching Random Walk Moments
//
// Compile:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic17_entropy_diophantine_tree_runner.cpp -o /tmp/topic17_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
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
// Pillar 1: Information-Theoretic AEP Surprisal, Valuation k-grams & Parity Block Entropy
// ============================================================================
constexpr int V_BINS = 16;          // v = 1..15, bin 15 = v >= 16
constexpr int PARITY_L = 10;        // 10-bit sliding window over compressed Collatz parity stream
constexpr int PARITY_BINS = 1 << PARITY_L;

struct EntropyStats {
    uint64_t n_trajs = 0;
    uint64_t total_K = 0;
    uint64_t total_S = 0;
    uint64_t total_pairs = 0;
    uint64_t total_parity_windows = 0;
    NeumaierSum sum_v_traj;
    NeumaierSum sum_v_traj_sq;
    std::array<uint64_t, V_BINS> v_hist{};
    std::array<uint64_t, V_BINS * V_BINS> v_bigram{};
    std::array<uint64_t, PARITY_BINS> parity_hist{};

    void merge(const EntropyStats& o) {
        n_trajs += o.n_trajs;
        total_K += o.total_K;
        total_S += o.total_S;
        total_pairs += o.total_pairs;
        total_parity_windows += o.total_parity_windows;
        sum_v_traj.add(o.sum_v_traj.value());
        sum_v_traj_sq.add(o.sum_v_traj_sq.value());
        for (int i = 0; i < V_BINS; ++i) v_hist[i] += o.v_hist[i];
        for (int i = 0; i < V_BINS * V_BINS; ++i) v_bigram[i] += o.v_bigram[i];
        for (int i = 0; i < PARITY_BINS; ++i) parity_hist[i] += o.parity_hist[i];
    }
};

static EntropyStats run_entropy_scale(uint64_t N, uint64_t samples, uint64_t stop_M, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<EntropyStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = (N / 2) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            EntropyStats st;
            uint64_t rng = seed_base ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(tid + 1));
            const uint32_t mask = PARITY_BINS - 1;

            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0;
                if (N == 1000000ULL && samples == 250000ULL) {
                    n0 = lo + 2ULL * idx;
                } else {
                    n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                }

                u128 cur = static_cast<u128>(n0);
                uint64_t K = 0;
                uint64_t S = 0;
                int prev_bin = -1;

                uint32_t pwin = 0;
                uint64_t pbits = 0;

                while (cur > static_cast<u128>(stop_M)) {
                    u128 y = 3 * cur + 1;
                    int v = ctz128(y);
                    cur = y >> v;

                    int bin = (v <= V_BINS) ? (v - 1) : (V_BINS - 1);
                    st.v_hist[bin]++;
                    if (prev_bin >= 0) {
                        st.v_bigram[prev_bin * V_BINS + bin]++;
                        st.total_pairs++;
                    }
                    prev_bin = bin;

                    // Compressed Collatz parity stream:
                    // Odd step (3n+1)/2 emits bit '1', followed by (v - 1) even halvings emitting bit '0'
                    pwin = ((pwin << 1) | 1U) & mask;
                    pbits++;
                    if (pbits >= PARITY_L) {
                        st.parity_hist[pwin]++;
                        st.total_parity_windows++;
                    }
                    for (int e = 1; e < v; ++e) {
                        pwin = (pwin << 1) & mask;
                        pbits++;
                        if (pbits >= PARITY_L) {
                            st.parity_hist[pwin]++;
                            st.total_parity_windows++;
                        }
                    }

                    K++;
                    S += static_cast<uint64_t>(v);
                }

                if (K > 0) {
                    st.n_trajs++;
                    st.total_K += K;
                    st.total_S += S;
                    double vt = static_cast<double>(S) / static_cast<double>(K);
                    st.sum_v_traj.add(vt);
                    st.sum_v_traj_sq.add(vt * vt);
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    EntropyStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

// ============================================================================
// Pillar 2: Real 10^16 Collatz Glide Comb (K = 1..700)
// ============================================================================
constexpr int GLIDE_MAX_K = 700;

struct GlideStats {
    uint64_t total_samples = 0;
    uint64_t gt_max_k = 0;
    std::array<uint64_t, GLIDE_MAX_K + 1> count_k{};
};

static GlideStats run_glide_comb(uint64_t N, uint64_t samples, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<GlideStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = (N / 2) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            GlideStats gs;
            uint64_t rng = seed_base ^ (0x94d049bb133111ebULL * static_cast<uint64_t>(tid + 1));
            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                u128 cur = static_cast<u128>(n0);
                u128 target = cur;
                int k = 0;
                bool hit = false;
                while (k < GLIDE_MAX_K) {
                    u128 y = 3 * cur + 1;
                    int v = ctz128(y);
                    cur = y >> v;
                    k++;
                    if (cur < target) {
                        gs.count_k[k]++;
                        hit = true;
                        break;
                    }
                }
                if (!hit) gs.gt_max_k++;
                gs.total_samples++;
            }
            partial[tid] = gs;
        });
    }
    for (auto& th : threads) th.join();

    GlideStats total;
    for (const auto& p : partial) {
        total.total_samples += p.total_samples;
        total.gt_max_k += p.gt_max_k;
        for (int k = 1; k <= GLIDE_MAX_K; ++k) total.count_k[k] += p.count_k[k];
    }
    return total;
}

// ============================================================================
// Pillar 3: Exact Zero-Sampling Compressed Reverse-Tree Enumeration (d = 0..62)
// ============================================================================
constexpr int TREE_MAX_D = 62;
constexpr int SPLIT_D = 18;

struct LevelStats {
    uint64_t total = 0;
    uint64_t mod3_0 = 0;
    uint64_t mod3_1 = 0;
    uint64_t mod3_2 = 0;
    uint64_t odd_cnt = 0;
    uint64_t min_n = UINT64_MAX;
    uint64_t max_n = 0;
    NeumaierSum sum_ln;
    NeumaierSum sum_ln2;

    inline void record(u128 n) {
        total++;
        uint64_t r3 = static_cast<uint64_t>(n % 3);
        if (r3 == 0) mod3_0++;
        else if (r3 == 1) mod3_1++;
        else mod3_2++;
        if ((n & 1U) != 0) odd_cnt++;
        uint64_t n64 = static_cast<uint64_t>(n);
        if (n64 < min_n) min_n = n64;
        if (n64 > max_n) max_n = n64;
        double ln = log_u128(n);
        sum_ln.add(ln);
        sum_ln2.add(ln * ln);
    }

    void merge(const LevelStats& o) {
        total += o.total;
        mod3_0 += o.mod3_0;
        mod3_1 += o.mod3_1;
        mod3_2 += o.mod3_2;
        odd_cnt += o.odd_cnt;
        if (o.min_n < min_n) min_n = o.min_n;
        if (o.max_n > max_n) max_n = o.max_n;
        sum_ln.add(o.sum_ln.value());
        sum_ln2.add(o.sum_ln2.value());
    }
};

static void dfs_tree(u128 n, int d, int max_d, std::array<LevelStats, TREE_MAX_D + 1>& stats) {
    stats[d].record(n);
    if (d == max_d) return;
    dfs_tree(n << 1, d + 1, max_d, stats);
    if (n > 2 && (n % 3 == 2)) {
        dfs_tree((2 * n - 1) / 3, d + 1, max_d, stats);
    }
}

static std::array<LevelStats, TREE_MAX_D + 1> run_exact_reverse_tree() {
    std::array<LevelStats, TREE_MAX_D + 1> total{};
    // Collect frontier at SPLIT_D and record depths 0..SPLIT_D-1
    std::vector<u128> frontier;
    std::vector<std::pair<u128, int>> stk;
    stk.push_back({1, 0});
    while (!stk.empty()) {
        auto [n, d] = stk.back();
        stk.pop_back();
        if (d == SPLIT_D) {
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
    std::vector<std::array<LevelStats, TREE_MAX_D + 1>> partial(n_threads);
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            for (size_t i = static_cast<size_t>(tid); i < frontier.size(); i += n_threads) {
                dfs_tree(frontier[i], SPLIT_D, TREE_MAX_D, partial[tid]);
            }
        });
    }
    for (auto& th : threads) th.join();

    for (int tid = 0; tid < n_threads; ++tid) {
        for (int d = SPLIT_D; d <= TREE_MAX_D; ++d) {
            total[d].merge(partial[tid][d]);
        }
    }
    return total;
}

}  // namespace

int main() {
    std::cout << std::setprecision(12);

    // ------------------------------------------------------------------------
    // Emit Pillar 1: ENTROPY_SUMMARY, ENTROPY_VHIST, ENTROPY_BIGRAM, ENTROPY_PARITY
    // ------------------------------------------------------------------------
    struct ScaleCfg {
        uint64_t N;
        uint64_t samples;
        bool do_bulk;
    };
    const std::vector<ScaleCfg> scales = {
        {1000000ULL,             250000ULL, false},
        {100000000ULL,           300000ULL, true},
        {10000000000ULL,         300000ULL, true},
        {1000000000000ULL,       300000ULL, true},
        {100000000000000ULL,     300000ULL, true},
        {10000000000000000ULL,   300000ULL, true},
    };

    for (size_t si = 0; si < scales.size(); ++si) {
        const auto& sc = scales[si];
        for (int mode = 0; mode < 2; ++mode) {
            if (mode == 1 && !sc.do_bulk) continue;
            uint64_t stop_M = (mode == 0) ? 1ULL : 1000000ULL;
            std::string mname = (mode == 0) ? "FULL" : "BULK";
            uint64_t seed = 0x17A00000ULL + static_cast<uint64_t>(si) * 1000ULL + static_cast<uint64_t>(mode) * 17ULL;
            EntropyStats st = run_entropy_scale(sc.N, sc.samples, stop_M, seed);

            double v_step = static_cast<double>(st.total_S) / static_cast<double>(st.total_K);
            double v_traj = st.sum_v_traj.value() / static_cast<double>(st.n_trajs);
            double v_traj_var = st.sum_v_traj_sq.value() / static_cast<double>(st.n_trajs) - v_traj * v_traj;
            double v_traj_se = std::sqrt(std::max(0.0, v_traj_var) / static_cast<double>(st.n_trajs));

            std::cout << "ENTROPY_SUMMARY," << sc.N << "," << mname << "," << stop_M << ","
                      << st.n_trajs << "," << st.total_K << "," << st.total_S << ","
                      << st.total_pairs << "," << st.total_parity_windows << ","
                      << v_step << "," << v_traj << "," << v_traj_se << "\n";

            // Emit unigram, bigram, and parity histograms for every scale/mode
            std::cout << "ENTROPY_VHIST," << sc.N << "," << mname;
            for (int i = 0; i < V_BINS; ++i) std::cout << "," << st.v_hist[i];
            std::cout << "\n";

            std::cout << "ENTROPY_BIGRAM," << sc.N << "," << mname;
            for (int i = 0; i < V_BINS * V_BINS; ++i) std::cout << "," << st.v_bigram[i];
            std::cout << "\n";

            std::cout << "ENTROPY_PARITY," << sc.N << "," << mname;
            for (int i = 0; i < PARITY_BINS; ++i) std::cout << "," << st.parity_hist[i];
            std::cout << "\n";
        }
    }

    // ------------------------------------------------------------------------
    // Emit Pillar 2: GLIDE_COMB at 10^16 (10,000,000 uniform odds)
    // ------------------------------------------------------------------------
    GlideStats gs = run_glide_comb(10000000000000000ULL, 10000000ULL, 0x17B00001ULL);
    std::cout << "GLIDE_META,10000000000000000," << gs.total_samples << "," << gs.gt_max_k << "\n";
    for (int k = 1; k <= GLIDE_MAX_K; ++k) {
        std::cout << "GLIDE_COMB," << k << "," << gs.count_k[k] << "\n";
    }

    // ------------------------------------------------------------------------
    // Emit Pillar 3: EXACT_REVERSE_TREE (d = 0..58)
    // ------------------------------------------------------------------------
    auto tree = run_exact_reverse_tree();
    for (int d = 0; d <= TREE_MAX_D; ++d) {
        const auto& lv = tree[d];
        double mean_ln = lv.sum_ln.value() / static_cast<double>(lv.total);
        double var_ln = std::max(0.0, lv.sum_ln2.value() / static_cast<double>(lv.total) - mean_ln * mean_ln);
        std::cout << "REVERSE_TREE," << d << "," << lv.total << ","
                  << lv.mod3_0 << "," << lv.mod3_1 << "," << lv.mod3_2 << ","
                  << lv.odd_cnt << "," << lv.min_n << "," << lv.max_n << ","
                  << mean_ln << "," << var_ln << "\n";
    }

    return 0;
}

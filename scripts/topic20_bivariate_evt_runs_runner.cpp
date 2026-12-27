// Topic 20 C++20 Engine:
//   Pillar 1: Exact Bivariate (K, S) Covariance, Residual R = S*ln2 - K*ln3 - x, & 1/x Correlation-Deficit Law (1e8..1e16)
//   Pillar 2: Dual Fisher-Tippett-Gnedenko EVT Block Maxima (5,000 blocks x 200 = 1,000,000 tight-shell 10^16 orbits)
//   Pillar 3: Erdos-Renyi Valuation Runs (L_rise, L_fall) & V_max vs V_max_interior First-Passage Overshoot Asymmetry
//
// Compile:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic20_bivariate_evt_runs_runner.cpp -o /tmp/topic20_runner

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
// Pillars 1 & 3: Tight-Shell Bivariate (K, S, R) & Valuation Runs (1e8..1e16)
// ============================================================================
struct BivRunStats {
    uint64_t n = 0;
    NeumaierSum sum_x;
    NeumaierSum sum_K, sum_K2;
    NeumaierSum sum_S, sum_S2;
    NeumaierSum sum_KS;
    NeumaierSum sum_R, sum_R2, sum_KR;
    NeumaierSum sum_log2K;
    NeumaierSum sum_vmax, sum_vmax_int;
    NeumaierSum sum_lrise, sum_lfall;

    void merge(const BivRunStats& o) {
        n += o.n;
        sum_x.add(o.sum_x.value());
        sum_K.add(o.sum_K.value());
        sum_K2.add(o.sum_K2.value());
        sum_S.add(o.sum_S.value());
        sum_S2.add(o.sum_S2.value());
        sum_KS.add(o.sum_KS.value());
        sum_R.add(o.sum_R.value());
        sum_R2.add(o.sum_R2.value());
        sum_KR.add(o.sum_KR.value());
        sum_log2K.add(o.sum_log2K.value());
        sum_vmax.add(o.sum_vmax.value());
        sum_vmax_int.add(o.sum_vmax_int.value());
        sum_lrise.add(o.sum_lrise.value());
        sum_lfall.add(o.sum_lfall.value());
    }
};

static BivRunStats run_biv_and_runs(uint64_t N, uint64_t samples, uint64_t stop_M, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<BivRunStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = ((N / 100ULL) * 99ULL) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;
    const double ln2 = std::log(2.0);
    const double ln3 = std::log(3.0);
    const double ln_M = std::log(static_cast<double>(stop_M));

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            BivRunStats st;
            uint64_t rng = seed_base ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(tid + 1));

            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                u128 cur = static_cast<u128>(n0);
                double x = std::log(static_cast<double>(n0)) - ln_M;

                uint64_t K = 0;
                uint64_t S = 0;
                int vmax = 0;
                int vmax_prev = 0;
                int cur_rise = 0, max_rise = 0;
                int cur_fall = 0, max_fall = 0;

                while (cur > static_cast<u128>(stop_M)) {
                    u128 y = 3 * cur + 1;
                    int v = ctz128(y);
                    cur = y >> v;
                    K++;
                    S += static_cast<uint64_t>(v);

                    vmax_prev = vmax;
                    if (v > vmax) vmax = v;
                    if (v == 1) {
                        cur_rise++;
                        cur_fall = 0;
                        if (cur_rise > max_rise) max_rise = cur_rise;
                    } else {
                        cur_fall++;
                        cur_rise = 0;
                        if (cur_fall > max_fall) max_fall = cur_fall;
                    }
                }

                if (K > 0) {
                    double dK = static_cast<double>(K);
                    double dS = static_cast<double>(S);
                    double R = dS * ln2 - dK * ln3 - x;  // = Y_over (BULK) or eps_sum (FULL)

                    st.n++;
                    st.sum_x.add(x);
                    st.sum_K.add(dK);
                    st.sum_K2.add(dK * dK);
                    st.sum_S.add(dS);
                    st.sum_S2.add(dS * dS);
                    st.sum_KS.add(dK * dS);
                    st.sum_R.add(R);
                    st.sum_R2.add(R * R);
                    st.sum_KR.add(dK * R);
                    st.sum_log2K.add(std::log2(dK));
                    st.sum_vmax.add(static_cast<double>(vmax));
                    st.sum_vmax_int.add(static_cast<double>(vmax_prev));
                    st.sum_lrise.add(static_cast<double>(max_rise));
                    st.sum_lfall.add(static_cast<double>(max_fall));
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    BivRunStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

// ============================================================================
// Pillar 2: Dual EVT Block Maxima (5,000 blocks x 200 = 1,000,000 odds at 10^16)
// ============================================================================
struct BlockMax {
    uint32_t max_K = 0;
    double ln_max_R = 0.0;
};

static std::vector<BlockMax> run_evt_blocks(uint64_t N, uint32_t n_blocks, uint32_t block_size, uint64_t stop_M, uint64_t seed_base) {
    std::vector<BlockMax> out(n_blocks);
    const int n_threads = 2;
    std::vector<std::thread> threads;

    uint64_t lo = ((N / 100ULL) * 99ULL) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint32_t b_start = (n_blocks * static_cast<uint32_t>(tid)) / n_threads;
        uint32_t b_end = (n_blocks * static_cast<uint32_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, b_start, b_end]() {
            uint64_t rng = seed_base ^ (0x94d049bb133111ebULL * static_cast<uint64_t>(tid + 1));
            for (uint32_t b = b_start; b < b_end; ++b) {
                uint32_t mk = 0;
                double mr_ln = 0.0;
                for (uint32_t i = 0; i < block_size; ++i) {
                    uint64_t n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                    u128 cur = static_cast<u128>(n0);
                    u128 peak = cur;
                    uint32_t K = 0;
                    while (cur > static_cast<u128>(stop_M)) {
                        u128 y = 3 * cur + 1;
                        cur = y >> ctz128(y);
                        K++;
                        if (cur > peak) peak = cur;
                    }
                    if (K > mk) mk = K;
                    double lnr = log_u128(peak) - std::log(static_cast<double>(n0));
                    if (lnr > mr_ln) mr_ln = lnr;
                }
                out[b] = {mk, mr_ln};
            }
        });
    }
    for (auto& th : threads) th.join();
    return out;
}

}  // namespace

int main() {
    std::cout << std::setprecision(12);

    // Pillars 1 & 3: 5 tight-shell scales (1e8..1e16), 300,000 odds each, BULK & FULL
    const std::array<uint64_t, 5> scales = {
        100000000ULL, 10000000000ULL, 1000000000000ULL, 100000000000000ULL, 10000000000000000ULL
    };
    for (size_t si = 0; si < scales.size(); ++si) {
        uint64_t N = scales[si];
        for (int mode = 0; mode < 2; ++mode) {
            uint64_t stop_M = (mode == 0) ? 1000000ULL : 1ULL;
            std::string mname = (mode == 0) ? "BULK" : "FULL";
            BivRunStats st = run_biv_and_runs(N, 300000ULL, stop_M, 0x20A00000ULL + static_cast<uint64_t>(si) * 101ULL + static_cast<uint64_t>(mode) * 13ULL);

            double inv_n = 1.0 / static_cast<double>(st.n);
            double mx = st.sum_x.value() * inv_n;
            double mK = st.sum_K.value() * inv_n;
            double vK = st.sum_K2.value() * inv_n - mK * mK;
            double mS = st.sum_S.value() * inv_n;
            double vS = st.sum_S2.value() * inv_n - mS * mS;
            double cKS = st.sum_KS.value() * inv_n - mK * mS;
            double mR = st.sum_R.value() * inv_n;
            double vR = st.sum_R2.value() * inv_n - mR * mR;
            double cKR = st.sum_KR.value() * inv_n - mK * mR;

            std::cout << "BIV_RUNS," << N << "," << mname << "," << st.n << "," << mx << ","
                      << mK << "," << vK << "," << mS << "," << vS << "," << cKS << ","
                      << mR << "," << vR << "," << cKR << ","
                      << (st.sum_log2K.value() * inv_n) << ","
                      << (st.sum_vmax.value() * inv_n) << ","
                      << (st.sum_vmax_int.value() * inv_n) << ","
                      << (st.sum_lrise.value() * inv_n) << ","
                      << (st.sum_lfall.value() * inv_n) << "\n";
        }
    }

    // Pillar 2: 5,000 blocks x 200 = 1,000,000 tight-shell 10^16 bulk orbits
    auto blocks = run_evt_blocks(10000000000000000ULL, 5000U, 200U, 1000000ULL, 0x20B00001ULL);
    for (uint32_t b = 0; b < blocks.size(); ++b) {
        std::cout << "EVT_BLOCK," << b << "," << blocks[b].max_K << "," << blocks[b].ln_max_R << "\n";
    }

    return 0;
}

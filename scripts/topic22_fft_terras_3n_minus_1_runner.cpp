// Topic 22 C++20 Engine:
//   Pillar 1: Exact Radix-2 FFT Power Spectrum & 2-Adic Spatial Autocorrelation Comb of K(n) (65,536 contiguous odds at 10^9 & 10^15)
//   Pillar 2: Post-Terras (k > log2 N) Parity-Vector Hamming Weight W_k (k=16,32,64,128) & Non-Glide Conditional W_k (300k at 10^17)
//   Pillar 3: Exact Zero-Sampling Enumeration of All Three 3n-1 Compressed Reverse Trees (Basins 1, 5, 17; d = 0..56)
//
// Compile:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic22_fft_terras_3n_minus_1_runner.cpp -o /tmp/topic22_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <set>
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
// Pillar 1: Exact Radix-2 FFT & Spatial Autocorrelation of Contiguous K(n)
// ============================================================================
static void fft_radix2(std::vector<std::complex<double>>& a) {
    const size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    const double pi = std::acos(-1.0);
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = -2.0 * pi / static_cast<double>(len);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t j = 0; j < len / 2; ++j) {
                auto u = a[i + j];
                auto v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
}

static void run_fft_and_autocorr(uint64_t N0, int log2_M) {
    const size_t M = 1ULL << log2_M;
    std::vector<double> K(M, 0.0);

    const int n_threads = 2;
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        size_t i0 = (M * static_cast<size_t>(tid)) / n_threads;
        size_t i1 = (M * static_cast<size_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, i0, i1]() {
            for (size_t i = i0; i < i1; ++i) {
                u128 cur = static_cast<u128>(N0 + 2ULL * static_cast<uint64_t>(i));
                uint32_t steps = 0;
                while (cur > 1) {
                    u128 y = 3 * cur + 1;
                    cur = y >> ctz128(y);
                    steps++;
                }
                K[i] = static_cast<double>(steps);
            }
        });
    }
    for (auto& th : threads) th.join();

    double mean_K = 0.0;
    for (double v : K) mean_K += v;
    mean_K /= static_cast<double>(M);

    double var_K = 0.0;
    for (double v : K) var_K += (v - mean_K) * (v - mean_K);
    var_K /= static_cast<double>(M);

    // Spatial autocorrelation rho(h) for h = 1..256
    std::cout << "FFT_META," << N0 << "," << M << "," << mean_K << "," << var_K << "\n";
    for (int h = 1; h <= 256; ++h) {
        double cov = 0.0;
        size_t cnt = M - static_cast<size_t>(h);
        for (size_t i = 0; i < cnt; ++i) {
            cov += (K[i] - mean_K) * (K[i + static_cast<size_t>(h)] - mean_K);
        }
        double rho = (cov / static_cast<double>(cnt)) / var_K;
        std::cout << "AUTOCORR," << N0 << "," << h << "," << __builtin_ctz(static_cast<unsigned>(h)) << "," << rho << "\n";
    }

    // Exact normalized periodogram grouped by dyadic order r = log2_M - v2(m) for m = 1..M/2
    std::vector<std::complex<double>> buf(M);
    for (size_t i = 0; i < M; ++i) buf[i] = std::complex<double>(K[i] - mean_K, 0.0);
    fft_radix2(buf);

    std::vector<double> dyad_sum(log2_M + 1, 0.0);
    std::vector<uint64_t> dyad_cnt(log2_M + 1, 0);
    double total_power = 0.0;

    for (size_t m = 1; m <= M / 2; ++m) {
        double psd = std::norm(buf[m]) / (static_cast<double>(M) * var_K);
        int v2m = __builtin_ctzll(static_cast<uint64_t>(m));
        int r = log2_M - v2m;  // r = 1 for Nyquist (m=M/2), r = log2_M for odd m
        dyad_sum[r] += psd;
        dyad_cnt[r]++;
        total_power += psd;
    }

    for (int r = 1; r <= log2_M; ++r) {
        double mean_psd = dyad_sum[r] / static_cast<double>(dyad_cnt[r]);
        double energy_frac = dyad_sum[r] / total_power;
        std::cout << "FFT_DYADIC," << N0 << "," << r << "," << dyad_cnt[r] << "," << mean_psd << "," << energy_frac << "\n";
    }
}

// ============================================================================
// Pillar 2: Post-Terras (k > log2 N) Parity-Vector Hamming Weight W_k (10^17)
// ============================================================================
struct TerrasWeightStats {
    uint64_t samples = 0;
    uint64_t hit1_before_128 = 0;
    std::array<uint64_t, 17> w16{};
    std::array<uint64_t, 33> w32{};
    std::array<uint64_t, 65> w64{};
    std::array<uint64_t, 129> w128{};
    std::array<uint64_t, 33> w32_noglide{};
    std::array<uint64_t, 65> w64_noglide{};

    void merge(const TerrasWeightStats& o) {
        samples += o.samples;
        hit1_before_128 += o.hit1_before_128;
        for (size_t i = 0; i < w16.size(); ++i) w16[i] += o.w16[i];
        for (size_t i = 0; i < w32.size(); ++i) w32[i] += o.w32[i];
        for (size_t i = 0; i < w64.size(); ++i) w64[i] += o.w64[i];
        for (size_t i = 0; i < w128.size(); ++i) w128[i] += o.w128[i];
        for (size_t i = 0; i < w32_noglide.size(); ++i) w32_noglide[i] += o.w32_noglide[i];
        for (size_t i = 0; i < w64_noglide.size(); ++i) w64_noglide[i] += o.w64_noglide[i];
    }
};

static TerrasWeightStats run_post_terras(uint64_t N, uint64_t samples, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<TerrasWeightStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = N / 2;
    uint64_t span = N - lo + 1;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s0 = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s1 = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s0, s1]() {
            TerrasWeightStats st;
            uint64_t rng = seed_base ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(tid + 1));

            for (uint64_t idx = s0; idx < s1; ++idx) {
                uint64_t n0 = lo + (splitmix64(rng) % span);
                u128 cur = static_cast<u128>(n0);
                int w = 0;
                bool glided = false;
                bool hit1 = false;

                for (int step = 1; step <= 128; ++step) {
                    if (cur == 1) hit1 = true;
                    if (cur & 1U) {
                        cur = (3 * cur + 1) >> 1;
                        w++;
                    } else {
                        cur >>= 1;
                    }
                    if (!glided && cur < static_cast<u128>(n0)) glided = true;

                    if (step == 16) st.w16[w]++;
                    else if (step == 32) {
                        st.w32[w]++;
                        if (!glided) st.w32_noglide[w]++;
                    } else if (step == 64) {
                        st.w64[w]++;
                        if (!glided) st.w64_noglide[w]++;
                    } else if (step == 128) {
                        st.w128[w]++;
                    }
                }
                st.samples++;
                if (hit1) st.hit1_before_128++;
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    TerrasWeightStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

// ============================================================================
// Pillar 3: Exact Zero-Sampling Enumeration of All Three 3n-1 Compressed Reverse Trees
// ============================================================================
constexpr int M3_MAX_D = 54;
constexpr int M3_SPLIT_D = 16;

struct M3Level {
    uint64_t total = 0;
    uint64_t odd = 0;
    uint64_t m0 = 0, m1 = 0, m2 = 0;
    NeumaierSum sum_ln;
    NeumaierSum sum_ln2;

    inline void record(u128 n) {
        total++;
        if (n & 1U) odd++;
        uint64_t r3 = static_cast<uint64_t>(n % 3);
        if (r3 == 0) m0++;
        else if (r3 == 1) m1++;
        else m2++;
        double ln = log_u128(n);
        sum_ln.add(ln);
        sum_ln2.add(ln * ln);
    }

    void merge(const M3Level& o) {
        total += o.total;
        odd += o.odd;
        m0 += o.m0;
        m1 += o.m1;
        m2 += o.m2;
        sum_ln.add(o.sum_ln.value());
        sum_ln2.add(o.sum_ln2.value());
    }
};

static void dfs_3n_minus_1(u128 n, int d, int max_d, std::array<M3Level, M3_MAX_D + 1>& lv) {
    lv[d].record(n);
    if (d == max_d) return;
    dfs_3n_minus_1(n << 1, d + 1, max_d, lv);
    if (n % 3 == 1) {
        // (2*n + 1)/3 is guaranteed odd and > 0; no cycle edge can appear outside depth 0
        dfs_3n_minus_1((2 * n + 1) / 3, d + 1, max_d, lv);
    }
}

static std::array<M3Level, M3_MAX_D + 1> run_3n_minus_1_basin_tree(uint64_t cycle_seed) {
    // Trace exact compressed cycle of 3n-1 starting from cycle_seed
    std::set<u128> cyc;
    u128 cur = cycle_seed;
    while (cyc.find(cur) == cyc.end()) {
        cyc.insert(cur);
        if (cur & 1U) cur = (3 * cur - 1) >> 1;
        else cur >>= 1;
    }

    std::array<M3Level, M3_MAX_D + 1> total{};
    std::vector<std::pair<u128, int>> stk;
    for (u128 c : cyc) {
        total[0].record(c);
        u128 ev = c << 1;
        if (cyc.find(ev) == cyc.end()) stk.push_back({ev, 1});
        if (c % 3 == 1) {
            u128 od = (2 * c + 1) / 3;
            if (cyc.find(od) == cyc.end()) stk.push_back({od, 1});
        }
    }

    std::vector<u128> frontier;
    while (!stk.empty()) {
        auto [n, d] = stk.back();
        stk.pop_back();
        if (d == M3_SPLIT_D) {
            frontier.push_back(n);
            continue;
        }
        total[d].record(n);
        stk.push_back({n << 1, d + 1});
        if (n % 3 == 1) stk.push_back({(2 * n + 1) / 3, d + 1});
    }
    std::sort(frontier.begin(), frontier.end());

    const int n_threads = 2;
    std::vector<std::array<M3Level, M3_MAX_D + 1>> partial(n_threads);
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            for (size_t i = static_cast<size_t>(tid); i < frontier.size(); i += n_threads) {
                dfs_3n_minus_1(frontier[i], M3_SPLIT_D, M3_MAX_D, partial[tid]);
            }
        });
    }
    for (auto& th : threads) th.join();

    for (int tid = 0; tid < n_threads; ++tid) {
        for (int d = M3_SPLIT_D; d <= M3_MAX_D; ++d) total[d].merge(partial[tid][d]);
    }
    return total;
}

}  // namespace

int main() {
    std::cout << std::setprecision(12);

    // Pillar 1: Exact FFT & Spatial Autocorrelation on 65,536 contiguous odds at 10^9 and 10^15
    run_fft_and_autocorr(1000000001ULL, 16);
    run_fft_and_autocorr(1000000000000001ULL, 16);

    // Pillar 2: Post-Terras Parity-Vector Hamming Weight at 10^17 (300,000 uniform integers)
    TerrasWeightStats tw = run_post_terras(100000000000000000ULL, 300000ULL, 0x22A00001ULL);
    std::cout << "TERRAS_META,100000000000000000," << tw.samples << "," << tw.hit1_before_128 << "\n";
    auto emit_arr = [](const std::string& tag, const auto& arr) {
        std::cout << tag;
        for (uint64_t v : arr) std::cout << "," << v;
        std::cout << "\n";
    };
    emit_arr("TERRAS_W16", tw.w16);
    emit_arr("TERRAS_W32", tw.w32);
    emit_arr("TERRAS_W64", tw.w64);
    emit_arr("TERRAS_W128", tw.w128);
    emit_arr("TERRAS_W32_NG", tw.w32_noglide);
    emit_arr("TERRAS_W64_NG", tw.w64_noglide);

    // Pillar 3: All Three 3n-1 Compressed Reverse Trees (Basins 1, 5, 17; d = 0..54)
    for (uint64_t seed : {1ULL, 5ULL, 17ULL}) {
        auto tr = run_3n_minus_1_basin_tree(seed);
        for (int d = 0; d <= M3_MAX_D; ++d) {
            const auto& lv = tr[d];
            double mean_ln = lv.total > 0 ? lv.sum_ln.value() / static_cast<double>(lv.total) : 0.0;
            double var_ln = lv.total > 0 ? std::max(0.0, lv.sum_ln2.value() / static_cast<double>(lv.total) - mean_ln * mean_ln) : 0.0;
            std::cout << "M3_TREE," << seed << "," << d << "," << lv.total << ","
                      << lv.m0 << "," << lv.m1 << "," << lv.m2 << "," << lv.odd << ","
                      << mean_ln << "," << var_ln << "\n";
        }
    }

    return 0;
}

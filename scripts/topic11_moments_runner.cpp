// Topic 11: Exact 128-bit Syracuse Stopping-Time Moments (Histogram-Exact),
// Bulk vs All-Step Green-Kubo v2-Autocorrelation (lags 1..8),
// Contiguous vs Uniform Dyadic Shell Comparison, and Large-Deviation Tails.
//
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
//          scripts/topic11_moments_runner.cpp -o /tmp/topic11_moments_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <thread>
#include <vector>

namespace {

__extension__ using u128 = unsigned __int128;

constexpr int MAX_K_BIN = 8192;
constexpr int MAX_LAG = 8;
constexpr uint64_t BULK_THRESHOLD = 10000ULL;

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct AcStats {
    uint64_t total_steps = 0;
    uint64_t sum_V = 0;
    uint64_t sum_V2 = 0;
    std::array<uint64_t, MAX_LAG + 1> pair_cnt{};
    std::array<uint64_t, MAX_LAG + 1> sum_Va{};
    std::array<uint64_t, MAX_LAG + 1> sum_Vb{};
    std::array<uint64_t, MAX_LAG + 1> sum_Va2{};
    std::array<uint64_t, MAX_LAG + 1> sum_Vb2{};
    std::array<uint64_t, MAX_LAG + 1> sum_VaVb{};

    void merge(const AcStats& o) {
        total_steps += o.total_steps;
        sum_V += o.sum_V;
        sum_V2 += o.sum_V2;
        for (size_t h = 1; h <= MAX_LAG; ++h) {
            pair_cnt[h] += o.pair_cnt[h];
            sum_Va[h] += o.sum_Va[h];
            sum_Vb[h] += o.sum_Vb[h];
            sum_Va2[h] += o.sum_Va2[h];
            sum_Vb2[h] += o.sum_Vb2[h];
            sum_VaVb[h] += o.sum_VaVb[h];
        }
    }
};

struct WorkerResult {
    uint64_t count = 0;
    uint64_t overflow64_events = 0;
    uint64_t max_K = 0;
    uint64_t max_K_n = 0;
    uint64_t max_T = 0;
    uint64_t max_T_n = 0;
    long double sum_ln_n = 0.0L;
    std::vector<uint64_t> hist_K;
    AcStats ac_all;
    AcStats ac_bulk;

    WorkerResult() : hist_K(MAX_K_BIN, 0) {}
};

inline int ctz_u128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

inline void record_ac(AcStats& ac, uint32_t uv, const std::array<uint32_t, MAX_LAG>& ring,
                      int ring_pos, int avail) {
    ac.total_steps++;
    ac.sum_V += uv;
    ac.sum_V2 += static_cast<uint64_t>(uv) * uv;
    for (int h = 1; h <= avail; ++h) {
        int idx = ring_pos - h;
        if (idx < 0) idx += MAX_LAG;
        uint32_t prev_v = ring[static_cast<size_t>(idx)];
        ac.pair_cnt[static_cast<size_t>(h)]++;
        ac.sum_Va[static_cast<size_t>(h)] += prev_v;
        ac.sum_Vb[static_cast<size_t>(h)] += uv;
        ac.sum_Va2[static_cast<size_t>(h)] += static_cast<uint64_t>(prev_v) * prev_v;
        ac.sum_Vb2[static_cast<size_t>(h)] += static_cast<uint64_t>(uv) * uv;
        ac.sum_VaVb[static_cast<size_t>(h)] += static_cast<uint64_t>(prev_v) * uv;
    }
}

struct RegimeSpec {
    std::string label;
    bool uniform_sample;  // false = exhaustive contiguous odds; true = SplitMix64 uniform odds in [lo, hi]
    uint64_t lo;
    uint64_t hi;
    uint64_t sample_count;  // used when uniform_sample == true
    uint64_t seed;
};

void process_worker(const RegimeSpec& spec, uint64_t idx_start, uint64_t idx_end, WorkerResult& out) {
    constexpr u128 U64_MAX_128 = static_cast<u128>(std::numeric_limits<uint64_t>::max());
    uint64_t odd_span = ((spec.hi - spec.lo) / 2) + 1;

    std::array<uint32_t, MAX_LAG> ring_all{};
    std::array<uint32_t, MAX_LAG> ring_bulk{};

    for (uint64_t idx = idx_start; idx <= idx_end; ++idx) {
        uint64_t n = 0;
        if (!spec.uniform_sample) {
            n = spec.lo + 2 * idx;
        } else {
            uint64_t h = splitmix64(spec.seed + idx);
            uint64_t offset = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
            n = spec.lo + 2 * offset;
        }

        u128 cur = n;
        uint64_t K = 0;
        uint64_t T = 0;
        bool overflowed = false;
        int pos_all = 0;
        int avail_all = 0;
        int pos_bulk = 0;
        int avail_bulk = 0;

        while (cur != 1) {
            bool in_bulk = (cur > BULK_THRESHOLD);
            u128 next = cur * 3 + 1;
            if (next > U64_MAX_128) overflowed = true;
            int v = ctz_u128(next);
            cur = next >> v;
            uint32_t uv = static_cast<uint32_t>(v);

            record_ac(out.ac_all, uv, ring_all, pos_all, avail_all);
            ring_all[static_cast<size_t>(pos_all)] = uv;
            pos_all = (pos_all + 1 == MAX_LAG) ? 0 : (pos_all + 1);
            if (avail_all < MAX_LAG) avail_all++;

            if (in_bulk) {
                record_ac(out.ac_bulk, uv, ring_bulk, pos_bulk, avail_bulk);
                ring_bulk[static_cast<size_t>(pos_bulk)] = uv;
                pos_bulk = (pos_bulk + 1 == MAX_LAG) ? 0 : (pos_bulk + 1);
                if (avail_bulk < MAX_LAG) avail_bulk++;
            } else {
                // Break bulk run if trajectory drops below BULK_THRESHOLD
                avail_bulk = 0;
            }

            K++;
            T += uv;
        }

        out.count++;
        out.sum_ln_n += std::log(static_cast<long double>(n));
        if (overflowed) out.overflow64_events++;

        size_t bin = (K < static_cast<uint64_t>(MAX_K_BIN))
                         ? static_cast<size_t>(K)
                         : static_cast<size_t>(MAX_K_BIN - 1);
        out.hist_K[bin]++;

        if (K > out.max_K) {
            out.max_K = K;
            out.max_K_n = n;
        }
        if (T > out.max_T) {
            out.max_T = T;
            out.max_T_n = n;
        }
    }
}

void print_ac(const std::string& tag, const std::string& label, const AcStats& ac) {
    long double ts = static_cast<long double>(ac.total_steps);
    long double mean_V = static_cast<long double>(ac.sum_V) / ts;
    long double var_V = (static_cast<long double>(ac.sum_V2) / ts) - mean_V * mean_V;
    std::cout << tag << "," << label << "," << ac.total_steps << ","
              << static_cast<double>(mean_V) << "," << static_cast<double>(var_V);
    for (size_t h = 1; h <= MAX_LAG; ++h) {
        long double pc = static_cast<long double>(ac.pair_cnt[h]);
        long double ma = static_cast<long double>(ac.sum_Va[h]) / pc;
        long double mb = static_cast<long double>(ac.sum_Vb[h]) / pc;
        long double va = (static_cast<long double>(ac.sum_Va2[h]) / pc) - ma * ma;
        long double vb = (static_cast<long double>(ac.sum_Vb2[h]) / pc) - mb * mb;
        long double cov = (static_cast<long double>(ac.sum_VaVb[h]) / pc) - ma * mb;
        long double rho = cov / std::sqrt(va * vb);
        std::cout << "," << static_cast<double>(cov) << "," << static_cast<double>(rho);
    }
    std::cout << "\n";
}

void run_regime(const RegimeSpec& spec, unsigned int num_threads) {
    uint64_t total_items = spec.uniform_sample
                               ? spec.sample_count
                               : (((spec.hi - spec.lo) / 2) + 1);
    std::vector<WorkerResult> results(num_threads);
    std::vector<std::thread> threads;
    threads.reserve(num_threads);

    uint64_t chunk = (total_items + num_threads - 1) / num_threads;
    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= total_items) break;
        uint64_t e = std::min(total_items - 1, (t + 1) * chunk - 1);
        threads.emplace_back(process_worker, std::cref(spec), s, e, std::ref(results[t]));
    }
    for (auto& th : threads) th.join();

    WorkerResult agg;
    for (const auto& r : results) {
        agg.count += r.count;
        agg.overflow64_events += r.overflow64_events;
        agg.sum_ln_n += r.sum_ln_n;
        if (r.max_K > agg.max_K || (r.max_K == agg.max_K && r.max_K_n < agg.max_K_n)) {
            agg.max_K = r.max_K;
            agg.max_K_n = r.max_K_n;
        }
        if (r.max_T > agg.max_T || (r.max_T == agg.max_T && r.max_T_n < agg.max_T_n)) {
            agg.max_T = r.max_T;
            agg.max_T_n = r.max_T_n;
        }
        for (size_t b = 0; b < MAX_K_BIN; ++b) agg.hist_K[b] += r.hist_K[b];
        agg.ac_all.merge(r.ac_all);
        agg.ac_bulk.merge(r.ac_bulk);
    }

    long double N = static_cast<long double>(agg.count);
    long double mean_ln_n = agg.sum_ln_n / N;
    long double mean_K = 0.0L;
    for (size_t k = 0; k < MAX_K_BIN; ++k) {
        if (agg.hist_K[k] != 0) mean_K += static_cast<long double>(agg.hist_K[k]) * k;
    }
    mean_K /= N;

    long double m2 = 0.0L, m3 = 0.0L, m4 = 0.0L;
    for (size_t k = 0; k < MAX_K_BIN; ++k) {
        if (agg.hist_K[k] != 0) {
            long double d = static_cast<long double>(k) - mean_K;
            long double w = static_cast<long double>(agg.hist_K[k]);
            long double d2 = d * d;
            m2 += w * d2;
            m3 += w * d2 * d;
            m4 += w * d2 * d2;
        }
    }
    m2 /= N;
    m3 /= N;
    m4 /= N;
    long double k2 = m2;
    long double k3 = m3;
    long double k4 = m4 - 3.0L * m2 * m2;
    long double skew = m3 / std::pow(m2, 1.5L);
    long double exkurt = k4 / (m2 * m2);

    const std::array<double, 9> alphas = {5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0};
    std::array<uint64_t, 9> tail_counts{};
    for (size_t i = 0; i < alphas.size(); ++i) {
        uint64_t thresh = static_cast<uint64_t>(std::ceil(alphas[i] * static_cast<double>(mean_ln_n)));
        uint64_t cnt = 0;
        for (size_t k = thresh; k < MAX_K_BIN; ++k) cnt += agg.hist_K[k];
        tail_counts[i] = cnt;
    }

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "MOMENTS," << spec.label << "," << (spec.uniform_sample ? "uniform" : "exact")
              << "," << spec.lo << "," << spec.hi << ","
              << agg.count << "," << static_cast<double>(mean_ln_n) << ","
              << static_cast<double>(mean_K) << ","
              << static_cast<double>(k2) << ","
              << static_cast<double>(k3) << ","
              << static_cast<double>(k4) << ","
              << static_cast<double>(skew) << ","
              << static_cast<double>(exkurt) << ","
              << agg.max_K << "," << agg.max_K_n << ","
              << agg.max_T << "," << agg.max_T_n << ","
              << agg.overflow64_events;
    for (size_t i = 0; i < alphas.size(); ++i) std::cout << "," << tail_counts[i];
    std::cout << "\n";

    print_ac("AC_ALL", spec.label, agg.ac_all);
    print_ac("AC_BULK", spec.label, agg.ac_bulk);
}

}  // namespace

int main() {
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 2;

    const uint64_t S = 2000000ULL;  // 2M uniform odd integers per dyadic shell
    const std::vector<RegimeSpec> regimes = {
        // 4 exhaustive complete shells
        {"exact_1M_2M",     false,          1000001ULL,          1999999ULL, 0, 0},
        {"exact_2M_5M",     false,          2000001ULL,          4999999ULL, 0, 0},
        {"exact_5M_10M",    false,          5000001ULL,          9999999ULL, 0, 0},
        {"exact_10M_20M",   false,         10000001ULL,         19999999ULL, 0, 0},
        // 10 deterministic SplitMix64 uniform dyadic shells [10^k, 2*10^k) for k = 8..17
        {"unif_1e8",        true,         100000001ULL,        199999999ULL, S, 108ULL},
        {"unif_1e9",        true,        1000000001ULL,       1999999999ULL, S, 109ULL},
        {"unif_1e10",       true,       10000000001ULL,      19999999999ULL, S, 110ULL},
        {"unif_1e11",       true,      100000000001ULL,     199999999999ULL, S, 111ULL},
        {"unif_1e12",       true,     1000000000001ULL,    1999999999999ULL, S, 112ULL},
        {"unif_1e13",       true,    10000000000001ULL,   19999999999999ULL, S, 113ULL},
        {"unif_1e14",       true,   100000000000001ULL,  199999999999999ULL, S, 114ULL},
        {"unif_1e15",       true,  1000000000000001ULL, 1999999999999999ULL, S, 115ULL},
        {"unif_1e16",       true, 10000000000000001ULL,19999999999999999ULL, S, 116ULL},
        {"unif_1e17",       true,100000000000000001ULL,199999999999999999ULL,S, 117ULL},
        // Contiguous-window control at 10^15 to contrast local coalescence bias vs uniform sampling
        {"contig_1e15",     false, 1000000000000001ULL, 1000000003999999ULL, 0, 0},
    };

    for (const auto& r : regimes) {
        run_regime(r, num_threads);
    }
    return 0;
}

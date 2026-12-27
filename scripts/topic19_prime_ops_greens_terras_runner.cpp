// Topic 19 C++20 Engine:
//   Pillar 1: Odd-Prime Syracuse Transfer Operators P_p (p in {5,7,11,13,17,23,31}) on 300k Bulk & Full 10^16 Orbits
//   Pillar 2: Exact Log-Height Green's Function G(x0, y) & Above-Start Excursion Decay (300k Tight-Shell 10^16 Orbits)
//   Pillar 3: Exact Exhaustive Cycle Decomposition of Terras Parity-Vector Permutations Q_k (LSB) & Q~_k (MSB), k=1..22
//
// Compile:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic19_prime_ops_greens_terras_runner.cpp -o /tmp/topic19_runner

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
// Pillars 1 & 2: Odd-Prime Operators P_p + Tight-Shell Green's Function G(x0, y)
// ============================================================================
constexpr std::array<int, 7> PRIMES = {5, 7, 11, 13, 17, 23, 31};
constexpr int MAX_P = 31;
constexpr int G_BINS = 76;     // y in [0, 38.0), bin width 0.5 nats
constexpr int EXC_BINS = 48;   // u = y - x0 in [0, 12.0), bin width 0.25 nats

struct OrbitPillarStats {
    uint64_t trajs = 0;
    uint64_t total_steps = 0;
    uint64_t above_start_steps = 0;
    NeumaierSum sum_x0;
    NeumaierSum sum_frac_above;
    std::array<std::array<uint64_t, MAX_P>, 7> pi_p{};
    // 1-step transition matrices for first 5 primes: 5, 7, 11, 13, 17 (max 17x17)
    std::array<std::array<uint64_t, 17 * 17>, 5> trans_p{};
    std::array<uint64_t, G_BINS> g_hist{};
    std::array<uint64_t, EXC_BINS> exc_hist{};

    void merge(const OrbitPillarStats& o) {
        trajs += o.trajs;
        total_steps += o.total_steps;
        above_start_steps += o.above_start_steps;
        sum_x0.add(o.sum_x0.value());
        sum_frac_above.add(o.sum_frac_above.value());
        for (size_t pi = 0; pi < 7; ++pi) {
            for (int r = 0; r < MAX_P; ++r) pi_p[pi][r] += o.pi_p[pi][r];
        }
        for (size_t pi = 0; pi < 5; ++pi) {
            for (int i = 0; i < 17 * 17; ++i) trans_p[pi][i] += o.trans_p[pi][i];
        }
        for (int i = 0; i < G_BINS; ++i) g_hist[i] += o.g_hist[i];
        for (int i = 0; i < EXC_BINS; ++i) exc_hist[i] += o.exc_hist[i];
    }
};

static OrbitPillarStats run_pillars_1_and_2(uint64_t lo_bound, uint64_t hi_bound, uint64_t samples, uint64_t stop_M, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<OrbitPillarStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = lo_bound | 1ULL;
    uint64_t span_odds = (hi_bound - lo) / 2 + 1;
    const double ln_M = std::log(static_cast<double>(stop_M));

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            OrbitPillarStats st;
            uint64_t rng = seed_base ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(tid + 1));

            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                u128 cur = static_cast<u128>(n0);
                double ln_n0 = std::log(static_cast<double>(n0));
                double x0 = ln_n0 - ln_M;

                st.trajs++;
                st.sum_x0.add(x0);

                std::array<int, 5> prev_r{};
                for (size_t pi = 0; pi < 5; ++pi) {
                    prev_r[pi] = static_cast<int>(cur % static_cast<uint64_t>(PRIMES[pi]));
                }

                uint64_t k_steps = 0;
                uint64_t k_above = 0;

                while (cur > static_cast<u128>(stop_M)) {
                    double ln_c = log_u128(cur);
                    double y = ln_c - ln_M;
                    if (y >= 0.0) {
                        int gb = static_cast<int>(y * 2.0);
                        if (gb >= 0 && gb < G_BINS) st.g_hist[gb]++;
                    }
                    if (cur > static_cast<u128>(n0)) {
                        k_above++;
                        double u = ln_c - ln_n0;
                        int eb = static_cast<int>(u * 4.0);
                        if (eb >= 0 && eb < EXC_BINS) st.exc_hist[eb]++;
                    }

                    // Record stationary prime residues at current state
                    for (size_t pi = 0; pi < 7; ++pi) {
                        int r = static_cast<int>(cur % static_cast<uint64_t>(PRIMES[pi]));
                        st.pi_p[pi][r]++;
                    }

                    // Syracuse step
                    u128 z = 3 * cur + 1;
                    cur = z >> ctz128(z);
                    k_steps++;

                    // Record 1-step prime transition
                    for (size_t pi = 0; pi < 5; ++pi) {
                        int p = PRIMES[pi];
                        int nr = static_cast<int>(cur % static_cast<uint64_t>(p));
                        st.trans_p[pi][prev_r[pi] * p + nr]++;
                        prev_r[pi] = nr;
                    }
                }

                st.total_steps += k_steps;
                st.above_start_steps += k_above;
                if (k_steps > 0) {
                    st.sum_frac_above.add(static_cast<double>(k_above) / static_cast<double>(k_steps));
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    OrbitPillarStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

// ============================================================================
// Pillar 3: Exact Exhaustive Cycle Decomposition of Terras Permutations Q_k & Q~_k (k = 1..22)
// ============================================================================
struct PermStats {
    int k = 0;
    std::string kind;
    uint32_t size = 0;
    uint32_t num_cycles = 0;
    uint32_t fixed_pts = 0;
    uint32_t two_cycles = 0;
    uint32_t max_cycle = 0;
    uint32_t non_pow2_cycles = 0;
    uint32_t max_odd_factor = 1;
};

static inline uint32_t strip_twos(uint32_t x) {
    while ((x & 1U) == 0 && x > 0) x >>= 1;
    return x;
}

static PermStats analyze_terras_perm(int k, bool msb_first) {
    const uint32_t M = 1U << k;
    const uint32_t mask = M - 1U;
    std::vector<uint32_t> perm(M);

    for (uint32_t x = 0; x < M; ++x) {
        uint64_t cur = x;
        uint32_t pv = 0;
        if (!msb_first) {
            for (int j = 0; j < k; ++j) {
                uint32_t bit = static_cast<uint32_t>(cur & 1ULL);
                pv |= (bit << j);
                if (bit) cur = (3ULL * cur + 1ULL) >> 1;
                else cur >>= 1;
            }
        } else {
            for (int j = 0; j < k; ++j) {
                uint32_t bit = static_cast<uint32_t>(cur & 1ULL);
                pv = (pv << 1) | bit;
                if (bit) cur = (3ULL * cur + 1ULL) >> 1;
                else cur >>= 1;
            }
        }
        perm[x] = pv & mask;
    }

    std::vector<uint8_t> vis(M, 0);
    PermStats ps;
    ps.k = k;
    ps.kind = msb_first ? "MSB" : "LSB";
    ps.size = M;

    for (uint32_t i = 0; i < M; ++i) {
        if (vis[i]) continue;
        uint32_t cur = i;
        uint32_t len = 0;
        while (!vis[cur]) {
            vis[cur] = 1;
            cur = perm[cur];
            len++;
        }
        ps.num_cycles++;
        if (len == 1) ps.fixed_pts++;
        if (len == 2) ps.two_cycles++;
        if (len > ps.max_cycle) ps.max_cycle = len;
        uint32_t oddf = strip_twos(len);
        if (oddf > 1) ps.non_pow2_cycles++;
        if (oddf > ps.max_odd_factor) ps.max_odd_factor = oddf;
    }
    return ps;
}

}  // namespace

int main() {
    std::cout << std::setprecision(12);

    // Pillars 1 & 2: Tight 1% shell [0.99e16, 1.00e16], 300,000 uniform odd integers
    // BULK (M = 10^6) and FULL (M = 1)
    const uint64_t LO = 9900000000000000ULL;
    const uint64_t HI = 10000000000000000ULL;
    OrbitPillarStats bulk = run_pillars_1_and_2(LO, HI, 300000ULL, 1000000ULL, 0x19A00001ULL);
    OrbitPillarStats full = run_pillars_1_and_2(LO, HI, 300000ULL, 1ULL,       0x19A00001ULL);

    auto emit_orbit = [](const std::string& mode, const OrbitPillarStats& st) {
        std::cout << "ORBIT_META," << mode << "," << st.trajs << "," << st.total_steps << ","
                  << st.above_start_steps << "," << (st.sum_x0.value() / static_cast<double>(st.trajs)) << ","
                  << (st.sum_frac_above.value() / static_cast<double>(st.trajs)) << "\n";
        for (size_t pi = 0; pi < 7; ++pi) {
            int p = PRIMES[pi];
            std::cout << "PRIME_PI," << mode << "," << p;
            for (int r = 0; r < p; ++r) std::cout << "," << st.pi_p[pi][r];
            std::cout << "\n";
        }
        if (mode == "BULK") {
            for (size_t pi = 0; pi < 5; ++pi) {
                int p = PRIMES[pi];
                std::cout << "PRIME_TRANS," << p;
                for (int i = 0; i < p * p; ++i) std::cout << "," << st.trans_p[pi][i];
                std::cout << "\n";
            }
            std::cout << "GREEN_HIST";
            for (int i = 0; i < G_BINS; ++i) std::cout << "," << st.g_hist[i];
            std::cout << "\n";
            std::cout << "EXC_HIST";
            for (int i = 0; i < EXC_BINS; ++i) std::cout << "," << st.exc_hist[i];
            std::cout << "\n";
        }
    };

    emit_orbit("BULK", bulk);
    emit_orbit("FULL", full);

    // Pillar 3: Exact Terras Parity-Vector Permutation Cycle Decomposition (k = 1..22)
    for (int k = 1; k <= 22; ++k) {
        for (bool msb : {false, true}) {
            PermStats ps = analyze_terras_perm(k, msb);
            std::cout << "TERRAS_PERM," << ps.kind << "," << ps.k << "," << ps.size << ","
                      << ps.num_cycles << "," << ps.fixed_pts << "," << ps.two_cycles << ","
                      << ps.max_cycle << "," << ps.non_pow2_cycles << "," << ps.max_odd_factor << "\n";
        }
    }

    return 0;
}

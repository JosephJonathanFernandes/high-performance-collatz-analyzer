// Topic 21 C++20 Engine:
//   Pillar 1: Exact 2-Adic x 3-Adic (mod 16 x mod 27) & 3-Adic x 5-Adic (mod 27 x mod 5) CRT Factorization (10^16 BULK vs FULL)
//   Pillar 2: Exact Exhaustive Record-Breaking Catalog (n <= 10^8, 50,000,000 consecutive odds) for K, P, R, G (Renyi 1962)
//   Pillar 3: Supercritical 5n+d Shift Universality (d in {1,3,7,9,11,13}, 10^4..10^8, 3,000,000 trajectories, barrier 2^105)
//
// Compile:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic21_crt_records_5n_plus_d_runner.cpp -o /tmp/topic21_runner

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

// Map non-multiple-of-3 residue mod 27 to index 0..17
constexpr std::array<int, 27> make_mod27_idx() {
    std::array<int, 27> t{};
    int idx = 0;
    for (int r = 0; r < 27; ++r) {
        if (r % 3 == 0) t[r] = -1;
        else t[r] = idx++;
    }
    return t;
}
constexpr std::array<int, 27> MOD27_IDX = make_mod27_idx();

// ============================================================================
// Pillar 1: Exact CRT Joint Tables (mod 16 x mod 27) & (mod 27 x mod 5)
// ============================================================================
struct CRTStats {
    uint64_t steps = 0;
    std::array<uint64_t, 8 * 18> tab_2_3{};
    std::array<uint64_t, 18 * 5> tab_3_5{};

    void merge(const CRTStats& o) {
        steps += o.steps;
        for (size_t i = 0; i < tab_2_3.size(); ++i) tab_2_3[i] += o.tab_2_3[i];
        for (size_t i = 0; i < tab_3_5.size(); ++i) tab_3_5[i] += o.tab_3_5[i];
    }
};

static CRTStats run_crt_factorization(uint64_t N, uint64_t samples, uint64_t stop_M, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<CRTStats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = (N / 2) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            CRTStats st;
            uint64_t rng = seed_base ^ (0x517cc1b727220a95ULL * static_cast<uint64_t>(tid + 1));

            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                u128 cur = static_cast<u128>(n0);

                // Take first step so cur is guaranteed coprime to 3 (and odd)
                while (cur > static_cast<u128>(stop_M)) {
                    u128 y = 3 * cur + 1;
                    cur = y >> ctz128(y);
                    if (cur <= static_cast<u128>(stop_M)) break;

                    int i2 = static_cast<int>((static_cast<uint64_t>(cur) & 15ULL) >> 1);  // 0..7
                    int i3 = MOD27_IDX[static_cast<int>(cur % 27ULL)];                     // 0..17
                    int i5 = static_cast<int>(cur % 5ULL);                                 // 0..4
                    if (i3 >= 0) {
                        st.steps++;
                        st.tab_2_3[i2 * 18 + i3]++;
                        st.tab_3_5[i3 * 5 + i5]++;
                    }
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    CRTStats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

// ============================================================================
// Pillar 2: Exact Exhaustive Record-Breaking Catalog (n <= 10^8, 50M odds)
// ============================================================================
struct RecordEntry {
    uint64_t n;
    uint64_t val_u64;
    double val_dbl;
};

struct ChunkRecords {
    std::vector<RecordEntry> rec_K;
    std::vector<RecordEntry> rec_P;
    std::vector<RecordEntry> rec_R;
    std::vector<RecordEntry> rec_G;
};

static void run_exhaustive_records_100m(
    std::vector<RecordEntry>& out_K,
    std::vector<RecordEntry>& out_P,
    std::vector<RecordEntry>& out_R,
    std::vector<RecordEntry>& out_G
) {
    // Precompute exact odd-step K and odd peak P for all odd n < CACHE_LIMIT (2^21 = 2,097,152)
    constexpr uint64_t CACHE_ODDS = 1ULL << 20;  // covers odd n < 2^21
    constexpr uint64_t CACHE_LIMIT = CACHE_ODDS * 2ULL;
    std::vector<uint16_t> cache_K(CACHE_ODDS, 0);
    std::vector<uint64_t> cache_P(CACHE_ODDS, 0);
    cache_K[0] = 0;  // n = 1
    cache_P[0] = 1;

    for (uint64_t idx = 1; idx < CACHE_ODDS; ++idx) {
        u128 cur = 2 * idx + 1;
        u128 pk = cur;
        uint32_t k = 0;
        while (cur > 1) {
            if (cur < CACHE_LIMIT) {
                uint64_t ci = static_cast<uint64_t>(cur) >> 1;
                if (ci < idx) {
                    k += cache_K[ci];
                    if (cache_P[ci] > pk) pk = cache_P[ci];
                    break;
                }
            }
            u128 y = 3 * cur + 1;
            cur = y >> ctz128(y);
            k++;
            if (cur > pk) pk = cur;
        }
        cache_K[idx] = static_cast<uint16_t>(k);
        cache_P[idx] = static_cast<uint64_t>(pk);
    }

    constexpr uint64_t MAX_N = 100000000ULL;
    constexpr uint64_t CHUNKS = 100ULL;
    constexpr uint64_t CHUNK_SPAN = MAX_N / CHUNKS;  // 1,000,000 per chunk (500k odds)
    std::vector<ChunkRecords> chunks(CHUNKS);

    const int n_threads = 2;
    std::vector<std::thread> threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        threads.emplace_back([&, tid]() {
            for (uint64_t c = static_cast<uint64_t>(tid); c < CHUNKS; c += n_threads) {
                uint64_t n_start = c * CHUNK_SPAN + 1ULL;
                uint64_t n_end = (c + 1ULL) * CHUNK_SPAN;
                auto& cr = chunks[c];

                uint64_t best_K = 0;
                uint64_t best_P = 0;
                double best_R = 0.0;
                uint64_t best_G = 0;

                for (uint64_t n0 = n_start; n0 < n_end; n0 += 2ULL) {
                    u128 cur = static_cast<u128>(n0);
                    u128 pk = cur;
                    uint64_t k = 0;
                    uint64_t g = 0;
                    bool glided = (n0 == 1ULL);

                    while (cur > 1) {
                        if (glided && cur < CACHE_LIMIT) {
                            uint64_t ci = static_cast<uint64_t>(cur) >> 1;
                            k += cache_K[ci];
                            if (cache_P[ci] > pk) pk = cache_P[ci];
                            break;
                        }
                        u128 y = 3 * cur + 1;
                        cur = y >> ctz128(y);
                        k++;
                        if (cur > pk) pk = cur;
                        if (!glided && cur < static_cast<u128>(n0)) {
                            g = k;
                            glided = true;
                        }
                    }

                    uint64_t pk64 = static_cast<uint64_t>(pk);
                    double ratio = static_cast<double>(pk64) / static_cast<double>(n0);

                    if (k > best_K) {
                        best_K = k;
                        cr.rec_K.push_back({n0, k, static_cast<double>(k)});
                    }
                    if (pk64 > best_P) {
                        best_P = pk64;
                        cr.rec_P.push_back({n0, pk64, static_cast<double>(pk64)});
                    }
                    if (ratio > best_R) {
                        best_R = ratio;
                        cr.rec_R.push_back({n0, pk64, ratio});
                    }
                    if (g > best_G) {
                        best_G = g;
                        cr.rec_G.push_back({n0, g, static_cast<double>(g)});
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    // Deterministic strictly-ascending merge across chunks 0..99
    uint64_t best_K = 0, best_P = 0, best_G = 0;
    double best_R = 0.0;
    for (uint64_t c = 0; c < CHUNKS; ++c) {
        for (const auto& e : chunks[c].rec_K) {
            if (e.val_u64 > best_K) { best_K = e.val_u64; out_K.push_back(e); }
        }
        for (const auto& e : chunks[c].rec_P) {
            if (e.val_u64 > best_P) { best_P = e.val_u64; out_P.push_back(e); }
        }
        for (const auto& e : chunks[c].rec_R) {
            if (e.val_dbl > best_R) { best_R = e.val_dbl; out_R.push_back(e); }
        }
        for (const auto& e : chunks[c].rec_G) {
            if (e.val_u64 > best_G) { best_G = e.val_u64; out_G.push_back(e); }
        }
    }
}

// ============================================================================
// Pillar 3: Supercritical 5n+d Shift Universality (d in {1,3,7,9,11,13})
// ============================================================================
static inline u128 syracuse_5d(u128 n, uint64_t d) {
    u128 y = 5 * n + static_cast<u128>(d);
    return y >> ctz128(y);
}

static std::pair<uint64_t, uint64_t> find_cycle_5d(u128 start, uint64_t d, u128 escape_lim) {
    uint64_t power = 1, lam = 1, steps = 0;
    u128 tortoise = start;
    u128 hare = syracuse_5d(start, d);
    while (tortoise != hare) {
        if (hare > escape_lim || steps >= 10000) return {0, 0};
        if (power == lam) {
            tortoise = hare;
            power <<= 1;
            lam = 0;
        }
        hare = syracuse_5d(hare, d);
        lam++;
        steps++;
    }
    u128 cmin = tortoise;
    u128 cur = tortoise;
    for (uint64_t i = 0; i < lam; ++i) {
        if (cur < cmin) cmin = cur;
        cur = syracuse_5d(cur, d);
    }
    return {static_cast<uint64_t>(cmin), lam};
}

struct Super5Stats {
    uint64_t samples = 0;
    uint64_t escaped = 0;
    uint64_t timeouts = 0;
    uint64_t hit_le1000 = 0;
    uint64_t hit_le100 = 0;
    uint64_t cycle_hits = 0;
    std::map<std::pair<uint64_t, uint64_t>, uint64_t> cycles;

    void merge(const Super5Stats& o) {
        samples += o.samples;
        escaped += o.escaped;
        timeouts += o.timeouts;
        hit_le1000 += o.hit_le1000;
        hit_le100 += o.hit_le100;
        cycle_hits += o.cycle_hits;
        for (const auto& [k, v] : o.cycles) cycles[k] += v;
    }
};

static Super5Stats run_5n_plus_d(uint64_t d, uint64_t N, uint64_t samples, uint64_t seed_base) {
    const int n_threads = 2;
    std::vector<Super5Stats> partial(n_threads);
    std::vector<std::thread> threads;

    uint64_t lo = (N / 2) | 1ULL;
    uint64_t span_odds = (N - lo) / 2 + 1;
    const u128 ESCAPE_LIM = static_cast<u128>(1) << 105;

    for (int tid = 0; tid < n_threads; ++tid) {
        uint64_t s_start = (samples * static_cast<uint64_t>(tid)) / n_threads;
        uint64_t s_end = (samples * static_cast<uint64_t>(tid + 1)) / n_threads;
        threads.emplace_back([&, tid, s_start, s_end]() {
            Super5Stats st;
            uint64_t rng = seed_base ^ (0x94d049bb133111ebULL * static_cast<uint64_t>(tid + 1));

            for (uint64_t idx = s_start; idx < s_end; ++idx) {
                uint64_t n0 = lo + 2ULL * (splitmix64(rng) % span_odds);
                u128 cur = static_cast<u128>(n0);
                u128 min_val = cur;
                bool esc = false;
                uint64_t steps = 0;

                while (steps < 4000) {
                    if (cur > ESCAPE_LIM) {
                        esc = true;
                        break;
                    }
                    cur = syracuse_5d(cur, d);
                    steps++;
                    if (cur < min_val) min_val = cur;
                }

                st.samples++;
                if (min_val <= 1000ULL) st.hit_le1000++;
                if (min_val <= 100ULL) st.hit_le100++;

                if (esc) {
                    st.escaped++;
                } else {
                    auto cyc = find_cycle_5d(cur, d, ESCAPE_LIM);
                    if (cyc.first > 0) {
                        st.cycle_hits++;
                        st.cycles[cyc]++;
                    } else if (cur > ESCAPE_LIM) {
                        st.escaped++;
                    } else {
                        st.timeouts++;
                    }
                }
            }
            partial[tid] = st;
        });
    }
    for (auto& th : threads) th.join();

    Super5Stats total;
    for (const auto& p : partial) total.merge(p);
    return total;
}

}  // namespace

int main() {
    std::cout << std::setprecision(12);

    // Pillar 1: CRT Factorization at 10^16 (BULK M=10^6 vs FULL M=1)
    CRTStats crt_bulk = run_crt_factorization(10000000000000000ULL, 300000ULL, 1000000ULL, 0x21A00001ULL);
    CRTStats crt_full = run_crt_factorization(10000000000000000ULL, 300000ULL, 1ULL,       0x21A00001ULL);

    auto emit_crt = [](const std::string& mode, const CRTStats& st) {
        std::cout << "CRT_META," << mode << "," << st.steps << "\n";
        std::cout << "CRT_2_3," << mode;
        for (uint64_t v : st.tab_2_3) std::cout << "," << v;
        std::cout << "\n";
        std::cout << "CRT_3_5," << mode;
        for (uint64_t v : st.tab_3_5) std::cout << "," << v;
        std::cout << "\n";
    };
    emit_crt("BULK", crt_bulk);
    emit_crt("FULL", crt_full);

    // Pillar 2: Exact Exhaustive Record-Breaking Catalog (n <= 10^8, 50,000,000 odds)
    std::vector<RecordEntry> rec_K, rec_P, rec_R, rec_G;
    run_exhaustive_records_100m(rec_K, rec_P, rec_R, rec_G);
    for (const auto& e : rec_K) std::cout << "REC,K," << e.n << "," << e.val_u64 << "," << e.val_dbl << "\n";
    for (const auto& e : rec_P) std::cout << "REC,P," << e.n << "," << e.val_u64 << "," << e.val_dbl << "\n";
    for (const auto& e : rec_R) std::cout << "REC,R," << e.n << "," << e.val_u64 << "," << e.val_dbl << "\n";
    for (const auto& e : rec_G) std::cout << "REC,G," << e.n << "," << e.val_u64 << "," << e.val_dbl << "\n";

    // Pillar 3: Supercritical 5n+d Shift Universality (d in {1,3,7,9,11,13}, 1e4..1e8)
    const std::array<uint64_t, 6> shifts5 = {1ULL, 3ULL, 7ULL, 9ULL, 11ULL, 13ULL};
    const std::array<uint64_t, 5> scales5 = {10000ULL, 100000ULL, 1000000ULL, 10000000ULL, 100000000ULL};
    for (uint64_t d : shifts5) {
        std::map<std::pair<uint64_t, uint64_t>, uint64_t> all_cycs;
        for (size_t si = 0; si < scales5.size(); ++si) {
            uint64_t N = scales5[si];
            Super5Stats st = run_5n_plus_d(d, N, 100000ULL, 0x21B00000ULL + d * 1009ULL + static_cast<uint64_t>(si) * 37ULL);
            std::cout << "SUPER5," << d << "," << N << "," << st.samples << ","
                      << st.escaped << "," << st.timeouts << ","
                      << st.hit_le1000 << "," << st.hit_le100 << "," << st.cycle_hits << "\n";
            for (const auto& [k, v] : st.cycles) all_cycs[k] += v;
        }
        for (const auto& [cyc, cnt] : all_cycs) {
            std::cout << "SUPER5_CYC," << d << "," << cyc.first << "," << cyc.second << "," << cnt << "\n";
        }
    }

    return 0;
}

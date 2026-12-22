// Topic 16: Williams 3D Bessel-Bridge Entropic Repulsion, Terminal-Funnel
// Variance Collapse, and Crandall Phase-Transition Universality (a = 7, 9).
//
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic16_bessel_and_crandall_runner.cpp -o /tmp/topic16_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace {

__extension__ using u128 = unsigned __int128;

constexpr double LN2 = 0.69314718055994530941723212145818;
constexpr double LN3 = 1.09861228866810969139524523692253;
constexpr double ABS_M_DRIFT = 2.0 * LN2 - LN3;
constexpr double D_BRIDGE = (2.0 * LN2 * LN2) / ABS_M_DRIFT;
constexpr int NUM_PROF = 19;
constexpr int FUNNEL_MAX_R = 20;
constexpr int FUNNEL_MAP_R = 12;

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline int ctz_u128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

// Experiment 1: Brownian-Bridge & Williams 3D Bessel-Bridge Entropic Repulsion
struct BridgeAcc {
    uint64_t count = 0;
    long double sum_x = 0.0L;
    long double sum_ov = 0.0L;
    long double sum_sup = 0.0L, sum_sup2 = 0.0L;
    long double sum_ks = 0.0L, sum_ks2 = 0.0L;
    long double sum_arg = 0.0L, sum_arg2 = 0.0L;
    long double sum_occ = 0.0L, sum_occ2 = 0.0L;
    long double sum_area = 0.0L, sum_area2 = 0.0L;
    std::array<long double, NUM_PROF> sum_Z{};
    std::array<long double, NUM_PROF> sum_Z2{};
    std::array<long double, NUM_PROF> sum_B{};

    void merge(const BridgeAcc& o) {
        count += o.count;
        sum_x += o.sum_x;
        sum_ov += o.sum_ov;
        sum_sup += o.sum_sup;
        sum_sup2 += o.sum_sup2;
        sum_ks += o.sum_ks;
        sum_ks2 += o.sum_ks2;
        sum_arg += o.sum_arg;
        sum_arg2 += o.sum_arg2;
        sum_occ += o.sum_occ;
        sum_occ2 += o.sum_occ2;
        sum_area += o.sum_area;
        sum_area2 += o.sum_area2;
        for (int i = 0; i < NUM_PROF; ++i) {
            size_t idx = static_cast<size_t>(i);
            sum_Z[idx] += o.sum_Z[idx];
            sum_Z2[idx] += o.sum_Z2[idx];
            sum_B[idx] += o.sum_B[idx];
        }
    }
};

void run_bridge_experiment(const std::string& mode, const std::string& label,
                           uint64_t M_gate, uint64_t lo, uint64_t hi,
                           uint64_t sample_count, uint64_t seed,
                           unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    double lnM = std::log(static_cast<double>(M_gate));
    std::vector<BridgeAcc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= sample_count) break;
        uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& a = accs[t];
            std::vector<double> logs;
            logs.reserve(512);
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t h = splitmix64(seed + i);
                uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                uint64_t n = lo + 2 * off;

                logs.clear();
                double x = std::log(static_cast<double>(n)) - lnM;
                logs.push_back(x);
                u128 cur = n;
                while (cur > M_gate) {
                    u128 nxt = cur * 3 + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    logs.push_back(std::log(static_cast<double>(cur)) - lnM);
                }

                if (logs.size() < 3) continue;  // K < 2
                size_t K = logs.size() - 1;
                double dK = static_cast<double>(K);
                double yK = logs[K];
                double sc = std::sqrt(D_BRIDGE * x);
                double inv_sc = 1.0 / sc;

                double mx = 0.0;
                double mabs = 0.0;
                size_t jmax = 0;
                size_t pos_cnt = 0;
                double area_sum = 0.0;

                for (size_t j = 0; j <= K; ++j) {
                    double frac = static_cast<double>(j) / dK;
                    double chord = (1.0 - frac) * x + frac * yK;
                    double z = (logs[j] - chord) * inv_sc;
                    if (z > mx) {
                        mx = z;
                        jmax = j;
                    }
                    double az = std::abs(z);
                    if (az > mabs) mabs = az;
                    if (j > 0 && j < K) {
                        if (z > 0.0) pos_cnt++;
                        area_sum += z;
                    }
                }

                double arg_t = static_cast<double>(jmax) / dK;
                double occ = static_cast<double>(pos_cnt) / static_cast<double>(K - 1);
                double area = area_sum / dK;

                a.count++;
                a.sum_x += x;
                a.sum_ov += (-yK);
                a.sum_sup += mx;
                a.sum_sup2 += mx * mx;
                a.sum_ks += mabs;
                a.sum_ks2 += mabs * mabs;
                a.sum_arg += arg_t;
                a.sum_arg2 += arg_t * arg_t;
                a.sum_occ += occ;
                a.sum_occ2 += occ * occ;
                a.sum_area += area;
                a.sum_area2 += area * area;

                for (int pi = 0; pi < NUM_PROF; ++pi) {
                    double tp = 0.05 * static_cast<double>(pi + 1);
                    size_t jp = static_cast<size_t>(std::llround(tp * dK));
                    if (jp > K) jp = K;
                    double frac = static_cast<double>(jp) / dK;
                    double b_nats = logs[jp] - ((1.0 - frac) * x + frac * yK);
                    double z = b_nats * inv_sc;
                    size_t idx = static_cast<size_t>(pi);
                    a.sum_Z[idx] += z;
                    a.sum_Z2[idx] += z * z;
                    a.sum_B[idx] += b_nats;
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    BridgeAcc tot;
    for (const auto& a : accs) tot.merge(a);

    long double N = static_cast<long double>(tot.count);
    auto mean_var = [N](long double s1, long double s2) {
        long double m = s1 / N;
        long double v = (s2 / N) - m * m;
        return std::pair<double, double>{static_cast<double>(m), static_cast<double>(v)};
    };

    auto [sup_m, sup_v] = mean_var(tot.sum_sup, tot.sum_sup2);
    auto [ks_m, ks_v] = mean_var(tot.sum_ks, tot.sum_ks2);
    auto [arg_m, arg_v] = mean_var(tot.sum_arg, tot.sum_arg2);
    auto [occ_m, occ_v] = mean_var(tot.sum_occ, tot.sum_occ2);
    auto [area_m, area_v] = mean_var(tot.sum_area, tot.sum_area2);

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "BRIDGE_FUNC," << mode << "," << label << "," << M_gate << "," << tot.count
              << "," << static_cast<double>(tot.sum_x / N)
              << "," << static_cast<double>(tot.sum_ov / N)
              << "," << sup_m << "," << sup_v
              << "," << ks_m << "," << ks_v
              << "," << arg_m << "," << arg_v
              << "," << occ_m << "," << occ_v
              << "," << area_m << "," << area_v << "\n";

    for (int pi = 0; pi < NUM_PROF; ++pi) {
        size_t idx = static_cast<size_t>(pi);
        double tp = 0.05 * static_cast<double>(pi + 1);
        auto [zm, zv] = mean_var(tot.sum_Z[idx], tot.sum_Z2[idx]);
        double bm = static_cast<double>(tot.sum_B[idx] / N);
        std::cout << "BRIDGE_PROF," << mode << "," << label << "," << M_gate
                  << "," << std::setprecision(2) << tp
                  << "," << std::setprecision(10) << zm << "," << zv << "," << bm << "\n";
    }
}

// Experiment 2: Arithmetic Terminal Funnel Profile (M = 1 at 10^16)
struct FunnelAcc {
    uint64_t count = 0;
    std::array<long double, FUNNEL_MAX_R> sum_ln{};
    std::array<long double, FUNNEL_MAX_R> sum_ln2{};
    std::array<std::unordered_map<uint64_t, uint64_t>, FUNNEL_MAP_R> node_maps;

    void merge(const FunnelAcc& o) {
        count += o.count;
        for (int r = 0; r < FUNNEL_MAX_R; ++r) {
            size_t idx = static_cast<size_t>(r);
            sum_ln[idx] += o.sum_ln[idx];
            sum_ln2[idx] += o.sum_ln2[idx];
        }
        for (int r = 0; r < FUNNEL_MAP_R; ++r) {
            size_t idx = static_cast<size_t>(r);
            for (const auto& kv : o.node_maps[idx]) {
                node_maps[idx][kv.first] += kv.second;
            }
        }
    }
};

void run_terminal_funnel(uint64_t lo, uint64_t hi, uint64_t sample_count,
                         uint64_t seed, unsigned int num_threads) {
    constexpr u128 U64_MAX_128 = static_cast<u128>(std::numeric_limits<uint64_t>::max());
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<FunnelAcc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= sample_count) break;
        uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& a = accs[t];
            std::vector<u128> orbit;
            orbit.reserve(512);
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t h = splitmix64(seed + i);
                uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                uint64_t n = lo + 2 * off;

                orbit.clear();
                u128 cur = n;
                orbit.push_back(cur);
                while (cur != 1) {
                    u128 nxt = cur * 3 + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                    orbit.push_back(cur);
                }
                size_t K = orbit.size() - 1;
                if (K < 25) continue;
                a.count++;
                for (int r = 1; r <= FUNNEL_MAX_R; ++r) {
                    u128 val = orbit[K - static_cast<size_t>(r)];
                    double lv = std::log(static_cast<double>(val));
                    size_t idx = static_cast<size_t>(r - 1);
                    a.sum_ln[idx] += lv;
                    a.sum_ln2[idx] += lv * lv;
                    if (r <= FUNNEL_MAP_R && val <= U64_MAX_128) {
                        a.node_maps[idx][static_cast<uint64_t>(val)]++;
                    }
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    FunnelAcc tot;
    for (const auto& a : accs) tot.merge(a);

    long double N = static_cast<long double>(tot.count);
    std::cout << std::fixed << std::setprecision(10);
    for (int r = 1; r <= FUNNEL_MAX_R; ++r) {
        size_t idx = static_cast<size_t>(r - 1);
        long double mean_ln = tot.sum_ln[idx] / N;
        long double var_ln = (tot.sum_ln2[idx] / N) - mean_ln * mean_ln;
        double excess = static_cast<double>(mean_ln) - static_cast<double>(r) * ABS_M_DRIFT;
        uint64_t uniq = 0;
        uint64_t top1_node = 0;
        double top1_frac = 0.0;
        double top3_frac = 0.0;
        if (r <= FUNNEL_MAP_R) {
            const auto& mp = tot.node_maps[idx];
            uniq = static_cast<uint64_t>(mp.size());
            std::vector<std::pair<uint64_t, uint64_t>> items;
            items.reserve(mp.size());
            for (const auto& kv : mp) items.push_back(kv);
            std::sort(items.begin(), items.end(), [](const auto& lhs, const auto& rhs) {
                if (lhs.second != rhs.second) return lhs.second > rhs.second;
                return lhs.first < rhs.first;
            });
            if (!items.empty()) {
                top1_node = items[0].first;
                top1_frac = static_cast<double>(items[0].second) / static_cast<double>(tot.count);
                uint64_t top3_sum = 0;
                for (size_t k = 0; k < std::min<size_t>(3, items.size()); ++k) {
                    top3_sum += items[k].second;
                }
                top3_frac = static_cast<double>(top3_sum) / static_cast<double>(tot.count);
            }
        }
        std::cout << "TERMINAL_FUNNEL," << r << "," << tot.count
                  << "," << static_cast<double>(mean_ln)
                  << "," << static_cast<double>(var_ln)
                  << "," << excess
                  << "," << uniq << "," << top1_node
                  << "," << top1_frac << "," << top3_frac << "\n";
    }
}

// Experiment 3: Crandall Supercritical Phase-Transition Universality (a = 7, 9)
struct CrandallAcc {
    uint64_t count = 0;
    uint64_t hit_le1000 = 0;
    uint64_t hit_le100 = 0;
    uint64_t hit_1 = 0;
    uint64_t escaped = 0;
    uint64_t timeout = 0;
    long double sum_ln_n = 0.0L;

    void merge(const CrandallAcc& o) {
        count += o.count;
        hit_le1000 += o.hit_le1000;
        hit_le100 += o.hit_le100;
        hit_1 += o.hit_1;
        escaped += o.escaped;
        timeout += o.timeout;
        sum_ln_n += o.sum_ln_n;
    }
};

void run_crandall_experiment(uint64_t mult_a, const std::string& label, bool uniform,
                             uint64_t lo, uint64_t hi, uint64_t sample_count,
                             uint64_t seed, unsigned int num_threads) {
    const u128 ESCAPE_CAP = (static_cast<u128>(1) << 105);
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    uint64_t total_items = uniform ? sample_count : odd_span;
    std::vector<CrandallAcc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (total_items + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= total_items) break;
        uint64_t e = std::min(total_items - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            auto& a = accs[t];
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t n = 0;
                if (!uniform) {
                    n = lo + 2 * i;
                } else {
                    uint64_t h = splitmix64(seed + i);
                    uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                    n = lo + 2 * off;
                }
                u128 cur = n;
                bool h1000 = false;
                bool h100 = false;
                bool h1 = false;
                bool esc = false;
                for (int step = 0; step < 4000; ++step) {
                    if (cur <= 1000) h1000 = true;
                    if (cur <= 100) h100 = true;
                    if (cur == 1) {
                        h1 = true;
                        if (mult_a == 7) break;
                    }
                    if (cur > ESCAPE_CAP) {
                        esc = true;
                        break;
                    }
                    u128 nxt = cur * static_cast<u128>(mult_a) + 1;
                    int v = ctz_u128(nxt);
                    cur = nxt >> v;
                }
                a.count++;
                a.sum_ln_n += std::log(static_cast<long double>(n));
                if (h1000) a.hit_le1000++;
                if (h100) a.hit_le100++;
                if (h1) a.hit_1++;
                if (esc) {
                    a.escaped++;
                } else if (!(mult_a == 7 && h1)) {
                    a.timeout++;
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    CrandallAcc tot;
    for (const auto& a : accs) tot.merge(a);

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "CRANDALL," << mult_a << "," << label << "," << lo << "," << hi
              << "," << tot.count << "," << static_cast<double>(tot.sum_ln_n / tot.count)
              << "," << tot.hit_le1000 << "," << tot.hit_le100 << "," << tot.hit_1
              << "," << tot.escaped << "," << tot.timeout << "\n";
}

}  // namespace

int main() {
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 2;

    const uint64_t N_BRIDGE = 300000ULL;
    const uint64_t M_BULK = 1000000ULL;

    // 1a. Bulk-stopped Brownian / Williams 3D Bessel bridge (M = 10^6)
    run_bridge_experiment("bulk", "1e10", M_BULK,       10000000001ULL,        19999999999ULL, N_BRIDGE, 16100ULL, num_threads);
    run_bridge_experiment("bulk", "1e12", M_BULK,     1000000000001ULL,      1999999999999ULL, N_BRIDGE, 16120ULL, num_threads);
    run_bridge_experiment("bulk", "1e14", M_BULK,   100000000000001ULL,    199999999999999ULL, N_BRIDGE, 16140ULL, num_threads);
    run_bridge_experiment("bulk", "1e16", M_BULK, 10000000000000001ULL,  19999999999999999ULL, N_BRIDGE, 16160ULL, num_threads);
    run_bridge_experiment("bulk", "1e17", M_BULK,100000000000000001ULL, 199999999999999999ULL, N_BRIDGE, 16170ULL, num_threads);

    // 1b. Full-trajectory bridge (M = 1)
    run_bridge_experiment("full", "1e8",  1ULL,           100000001ULL,          199999999ULL, N_BRIDGE, 16081ULL, num_threads);
    run_bridge_experiment("full", "1e10", 1ULL,         10000000001ULL,        19999999999ULL, N_BRIDGE, 16101ULL, num_threads);
    run_bridge_experiment("full", "1e12", 1ULL,       1000000000001ULL,      1999999999999ULL, N_BRIDGE, 16121ULL, num_threads);
    run_bridge_experiment("full", "1e14", 1ULL,     100000000000001ULL,    199999999999999ULL, N_BRIDGE, 16141ULL, num_threads);
    run_bridge_experiment("full", "1e16", 1ULL,   10000000000000001ULL,  19999999999999999ULL, N_BRIDGE, 16161ULL, num_threads);
    run_bridge_experiment("full", "1e17", 1ULL,  100000000000000001ULL, 199999999999999999ULL, N_BRIDGE, 16171ULL, num_threads);

    // 2. Arithmetic terminal funnel profile at 10^16 (300k uniform odd integers)
    run_terminal_funnel(10000000000000001ULL, 19999999999999999ULL, 300000ULL, 16216ULL, num_threads);

    // 3. Crandall supercritical phase-transition universality (a = 7, 9)
    for (uint64_t a : {7ULL, 9ULL}) {
        run_crandall_experiment(a, "1e4", false,     10001ULL,     19999ULL,      0ULL, a * 10000 + 4, num_threads);
        run_crandall_experiment(a, "1e5", false,    100001ULL,    199999ULL,      0ULL, a * 10000 + 5, num_threads);
        run_crandall_experiment(a, "1e6", true,    1000001ULL,   1999999ULL, 500000ULL, a * 10000 + 6, num_threads);
        run_crandall_experiment(a, "1e7", true,   10000001ULL,  19999999ULL, 500000ULL, a * 10000 + 7, num_threads);
        run_crandall_experiment(a, "1e8", true,  100000001ULL, 199999999ULL, 500000ULL, a * 10000 + 8, num_threads);
    }

    return 0;
}

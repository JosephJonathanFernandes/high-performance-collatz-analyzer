// Topic 12: Exact 128-bit 2-Adic Ultrametric Correlation Law,
// Adjacent-Odd Orbit Coalescence (10^6 -> 10^17), and Contiguous-Window
// Orbit-Collapse Diagnosis.
//
// Compile: g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic12_coalescence_runner.cpp -o /tmp/topic12_coalescence_runner

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace {

__extension__ using u128 = unsigned __int128;

constexpr uint64_t BULK_THRESH = 10000ULL;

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

inline void syracuse_KT(uint64_t n, uint32_t& out_K, uint32_t& out_T) {
    u128 cur = n;
    uint32_t K = 0, T = 0;
    while (cur != 1) {
        u128 next = cur * 3 + 1;
        int v = ctz_u128(next);
        cur = next >> v;
        K++;
        T += static_cast<uint32_t>(v);
    }
    out_K = K;
    out_T = T;
}

struct CorrAcc {
    uint64_t count = 0;
    long double sum_x = 0, sum_y = 0, sum_x2 = 0, sum_y2 = 0, sum_xy = 0;
    uint64_t eq_K = 0;
    uint64_t eq_T = 0;

    void add(uint32_t x, uint32_t y, uint32_t tx, uint32_t ty) {
        count++;
        long double dx = x, dy = y;
        sum_x += dx;
        sum_y += dy;
        sum_x2 += dx * dx;
        sum_y2 += dy * dy;
        sum_xy += dx * dy;
        if (x == y) eq_K++;
        if (tx == ty) eq_T++;
    }

    void merge(const CorrAcc& o) {
        count += o.count;
        sum_x += o.sum_x;
        sum_y += o.sum_y;
        sum_x2 += o.sum_x2;
        sum_y2 += o.sum_y2;
        sum_xy += o.sum_xy;
        eq_K += o.eq_K;
        eq_T += o.eq_T;
    }

    double corr() const {
        long double N = static_cast<long double>(count);
        long double mx = sum_x / N;
        long double my = sum_y / N;
        long double vx = sum_x2 / N - mx * mx;
        long double vy = sum_y2 / N - my * my;
        long double cov = sum_xy / N - mx * my;
        return static_cast<double>(cov / std::sqrt(vx * vy));
    }
};

// Experiment 1: 2-adic correlation Corr(K(n), K(n + 2^b)) vs control Corr(K(n), K(n + 2^b + 2))
void run_2adic_experiment(const std::string& label, uint64_t lo, uint64_t hi,
                          uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    const std::vector<int> bs = {1, 2, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48};
    uint64_t odd_span = ((hi - lo) / 2) + 1;

    // Mean log2(n) for this dyadic shell
    long double sum_log2 = 0.0L;
    for (uint64_t i = 0; i < sample_count; ++i) {
        uint64_t h = splitmix64(seed + i);
        uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
        uint64_t n = lo + 2 * off;
        sum_log2 += std::log2(static_cast<long double>(n));
    }
    double mean_log2_n = static_cast<double>(sum_log2 / sample_count);

    for (int b : bs) {
        uint64_t delta = 1ULL << b;
        if (delta >= lo) continue;

        std::vector<CorrAcc> acc_pow2(num_threads);
        std::vector<CorrAcc> acc_ctrl(num_threads);
        std::vector<std::thread> threads;
        uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

        for (unsigned int t = 0; t < num_threads; ++t) {
            uint64_t s = t * chunk;
            if (s >= sample_count) break;
            uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
            threads.emplace_back([&, s, e, t, delta]() {
                for (uint64_t i = s; i <= e; ++i) {
                    uint64_t h = splitmix64(seed + i);
                    uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                    uint64_t n = lo + 2 * off;
                    uint32_t k1, t1, k2, t2, k3, t3;
                    syracuse_KT(n, k1, t1);
                    syracuse_KT(n + delta, k2, t2);
                    acc_pow2[t].add(k1, k2, t1, t2);
                    if (delta > 2) {
                        syracuse_KT(n + delta + 2, k3, t3);
                        acc_ctrl[t].add(k1, k3, t1, t3);
                    }
                }
            });
        }
        for (auto& th : threads) th.join();

        CorrAcc tot_p2, tot_ct;
        for (unsigned int t = 0; t < num_threads; ++t) {
            tot_p2.merge(acc_pow2[t]);
            tot_ct.merge(acc_ctrl[t]);
        }

        double ctrl_corr = (delta > 2) ? tot_ct.corr() : tot_p2.corr();
        double ctrl_eqK = (delta > 2) ? (static_cast<double>(tot_ct.eq_K) / tot_ct.count)
                                      : (static_cast<double>(tot_p2.eq_K) / tot_p2.count);

        std::cout << std::fixed << std::setprecision(10);
        std::cout << "TWADIC," << label << "," << mean_log2_n << "," << b << "," << delta << ","
                  << tot_p2.count << "," << tot_p2.corr() << ","
                  << (static_cast<double>(tot_p2.eq_K) / tot_p2.count) << ","
                  << (static_cast<double>(tot_p2.eq_T) / tot_p2.count) << ","
                  << ctrl_corr << "," << ctrl_eqK << "\n";
    }
}

struct CoalAcc {
    uint64_t count = 0;
    uint64_t bulk_coal = 0;          // earliest shared odd node > BULK_THRESH
    uint64_t sync_bulk_coal = 0;     // shared odd node > BULK_THRESH at identical odd step k
    uint64_t eq_K = 0;
    uint64_t eq_T = 0;
    long double sum_rel_height = 0;  // ln(m_coal) / ln(n) over bulk_coal
    long double sum_coal_step = 0;   // step k1 at which bulk coalescence happens
    long double sum_ln_n = 0;
    CorrAcc corr_K;

    void merge(const CoalAcc& o) {
        count += o.count;
        bulk_coal += o.bulk_coal;
        sync_bulk_coal += o.sync_bulk_coal;
        eq_K += o.eq_K;
        eq_T += o.eq_T;
        sum_rel_height += o.sum_rel_height;
        sum_coal_step += o.sum_coal_step;
        sum_ln_n += o.sum_ln_n;
        corr_K.merge(o.corr_K);
    }
};

// Experiment 2: Adjacent-odd (n, n+2) coalescence census across 10^6 -> 10^17
void run_neighbor_coalescence(const std::string& label, uint64_t lo, uint64_t hi,
                              uint64_t sample_count, uint64_t seed, unsigned int num_threads) {
    uint64_t odd_span = ((hi - lo) / 2) + 1;
    std::vector<CoalAcc> accs(num_threads);
    std::vector<std::thread> threads;
    uint64_t chunk = (sample_count + num_threads - 1) / num_threads;

    for (unsigned int t = 0; t < num_threads; ++t) {
        uint64_t s = t * chunk;
        if (s >= sample_count) break;
        uint64_t e = std::min(sample_count - 1, (t + 1) * chunk - 1);
        threads.emplace_back([&, s, e, t]() {
            std::vector<u128> orb1;
            orb1.reserve(512);
            for (uint64_t i = s; i <= e; ++i) {
                uint64_t h = splitmix64(seed + i);
                uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
                uint64_t n = lo + 2 * off;

                orb1.clear();
                u128 c1 = n;
                uint32_t k1 = 0, t1 = 0;
                orb1.push_back(c1);
                while (c1 != 1) {
                    u128 nxt = c1 * 3 + 1;
                    int v = ctz_u128(nxt);
                    c1 = nxt >> v;
                    k1++;
                    t1 += static_cast<uint32_t>(v);
                    orb1.push_back(c1);
                }

                u128 c2 = n + 2;
                uint32_t k2 = 0, t2 = 0;
                u128 first_shared = 0;
                uint32_t shared_step1 = 0;
                uint32_t shared_step2 = 0;
                bool found = false;

                while (c2 != 1) {
                    if (!found && c2 > BULK_THRESH) {
                        for (size_t idx = 0; idx < orb1.size(); ++idx) {
                            if (orb1[idx] == c2) {
                                first_shared = c2;
                                shared_step1 = static_cast<uint32_t>(idx);
                                shared_step2 = k2;
                                found = true;
                                break;
                            }
                        }
                    }
                    u128 nxt = c2 * 3 + 1;
                    int v = ctz_u128(nxt);
                    c2 = nxt >> v;
                    k2++;
                    t2 += static_cast<uint32_t>(v);
                }

                auto& a = accs[t];
                a.count++;
                long double ln_n = std::log(static_cast<long double>(n));
                a.sum_ln_n += ln_n;
                if (k1 == k2) a.eq_K++;
                if (t1 == t2) a.eq_T++;
                a.corr_K.add(k1, k2, t1, t2);
                if (found && first_shared > BULK_THRESH) {
                    a.bulk_coal++;
                    if (shared_step1 == shared_step2) a.sync_bulk_coal++;
                    a.sum_rel_height += std::log(static_cast<long double>(first_shared)) / ln_n;
                    a.sum_coal_step += static_cast<long double>(shared_step1);
                }
            }
        });
    }
    for (auto& th : threads) th.join();

    CoalAcc tot;
    for (const auto& a : accs) tot.merge(a);

    double N = static_cast<double>(tot.count);
    double mean_ln = static_cast<double>(tot.sum_ln_n / tot.count);
    double p_bulk = static_cast<double>(tot.bulk_coal) / N;
    double p_sync = static_cast<double>(tot.sync_bulk_coal) / N;
    double p_eqK = static_cast<double>(tot.eq_K) / N;
    double p_eqT = static_cast<double>(tot.eq_T) / N;
    double mean_rh = (tot.bulk_coal > 0) ? static_cast<double>(tot.sum_rel_height / tot.bulk_coal) : 0.0;
    double mean_st = (tot.bulk_coal > 0) ? static_cast<double>(tot.sum_coal_step / tot.bulk_coal) : 0.0;

    std::cout << std::fixed << std::setprecision(10);
    std::cout << "NEIGHBOR," << label << "," << mean_ln << "," << tot.count << ","
              << tot.corr_K.corr() << "," << p_eqK << "," << p_eqT << ","
              << p_bulk << "," << p_sync << "," << mean_rh << "," << mean_st << "\n";
}

// Experiment 3: Orbit-collapse diagnosis of contig_1e15 vs unif_1e15
void run_orbit_collapse(const std::string& label, bool uniform, uint64_t lo, uint64_t hi,
                        uint64_t count, uint64_t seed) {
    const std::array<uint64_t, 4> gates = {1000000000000ULL, 10000000000ULL, 100000000ULL, 1000000ULL};
    std::array<std::unordered_map<uint64_t, uint64_t>, 4> maps;
    uint64_t odd_span = ((hi - lo) / 2) + 1;

    for (uint64_t i = 0; i < count; ++i) {
        uint64_t n = 0;
        if (!uniform) {
            n = lo + 2 * i;
        } else {
            uint64_t h = splitmix64(seed + i);
            uint64_t off = static_cast<uint64_t>((static_cast<u128>(h) * odd_span) >> 64);
            n = lo + 2 * off;
        }
        u128 cur = n;
        std::array<bool, 4> hit{false, false, false, false};
        while (cur != 1) {
            for (size_t g = 0; g < 4; ++g) {
                if (!hit[g] && cur < gates[g]) {
                    maps[g][static_cast<uint64_t>(cur)]++;
                    hit[g] = true;
                }
            }
            if (hit[3]) break;
            u128 nxt = cur * 3 + 1;
            int v = ctz_u128(nxt);
            cur = nxt >> v;
        }
    }

    for (size_t g = 0; g < 4; ++g) {
        uint64_t uniq = maps[g].size();
        uint64_t max_cluster = 0;
        uint64_t max_node = 0;
        for (const auto& kv : maps[g]) {
            if (kv.second > max_cluster) {
                max_cluster = kv.second;
                max_node = kv.first;
            }
        }
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "COLLAPSE," << label << "," << gates[g] << "," << count << ","
                  << uniq << "," << (static_cast<double>(uniq) / count) << ","
                  << max_cluster << "," << (static_cast<double>(max_cluster) / count) << ","
                  << max_node << "\n";
    }
}

}  // namespace

int main() {
    unsigned int num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 2;

    // 1. 2-Adic ultrametric correlation law at 10^10, 10^13, 10^16
    run_2adic_experiment("1e10", 10000000001ULL, 19999999999ULL, 300000ULL, 210ULL, num_threads);
    run_2adic_experiment("1e13", 10000000000001ULL, 19999999999999ULL, 300000ULL, 213ULL, num_threads);
    run_2adic_experiment("1e16", 10000000000000001ULL, 19999999999999999ULL, 300000ULL, 216ULL, num_threads);

    // 2. Adjacent-odd (n, n+2) coalescence across 10^6 -> 10^17
    run_neighbor_coalescence("1e6",  1000001ULL,            1999999ULL,            300000ULL, 306ULL, num_threads);
    run_neighbor_coalescence("1e8",  100000001ULL,          199999999ULL,          300000ULL, 308ULL, num_threads);
    run_neighbor_coalescence("1e10", 10000000001ULL,        19999999999ULL,        300000ULL, 310ULL, num_threads);
    run_neighbor_coalescence("1e12", 1000000000001ULL,      1999999999999ULL,      300000ULL, 312ULL, num_threads);
    run_neighbor_coalescence("1e14", 100000000000001ULL,    199999999999999ULL,    300000ULL, 314ULL, num_threads);
    run_neighbor_coalescence("1e16", 10000000000000001ULL,  19999999999999999ULL,  300000ULL, 316ULL, num_threads);
    run_neighbor_coalescence("1e17", 100000000000000001ULL, 199999999999999999ULL, 300000ULL, 317ULL, num_threads);

    // 3. Direct orbit-collapse diagnosis at 10^15 (200k contiguous vs 200k uniform)
    run_orbit_collapse("contig_1e15", false, 1000000000000001ULL, 1000000000399999ULL, 200000ULL, 415ULL);
    run_orbit_collapse("unif_1e15",   true,  1000000000000001ULL, 1999999999999999ULL, 200000ULL, 415ULL);

    return 0;
}

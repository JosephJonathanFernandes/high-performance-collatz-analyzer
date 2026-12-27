// Topic 24: Exhaustive Collatz Orbit-Traffic & 5/12 Leaf Theorem (N = 20M),
// Valuation-Threshold Renewal Process at 10^16, and Matthews-Watts Mod-3 Criticality (m1*m2 = 27).
//
// Build:
//   g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic24_traffic_renewal_mod3_runner.cpp -o /tmp/topic24_runner
// Run:
//   /tmp/topic24_runner data/topic24_traffic_renewal_mod3_raw.csv

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

__extension__ using u128 = unsigned __int128;

namespace {

struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    uint64_t next() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};

inline int ctz128(u128 x) {
    uint64_t lo = static_cast<uint64_t>(x);
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = static_cast<uint64_t>(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

// ---------- PILLAR 1: Exhaustive Orbit-Traffic & Exact 5/12 Leaf Theorem ----------
struct TrafficResults {
    uint64_t N_odd;
    std::array<uint64_t, 3> total_mod3{};
    std::array<uint64_t, 3> leaves_mod3{};
    uint64_t mod1_leaf_mismatches = 0;  // check exact n > (3N+1)/4 rule
    std::vector<std::pair<uint64_t, uint64_t>> ccdf;
    std::vector<std::tuple<uint64_t, uint64_t, double, double>> hill;  // w0, count, alpha_hat, se
    std::vector<std::pair<uint64_t, uint64_t>> top_hubs;               // (n, traffic)
};

TrafficResults run_pillar1_traffic() {
    const uint64_t N_max = 20000000ULL;  // odd n in [1, 20,000,000) -> 10,000,000 odds
    const uint64_t N_odd = N_max / 2;
    std::vector<uint32_t> traffic(N_odd, 0);

    for (uint64_t i = 0; i < N_odd; ++i) {
        uint64_t n = 2 * i + 1;
        while (true) {
            if (n < N_max) traffic[n >> 1]++;
            if (n == 1) break;
            u128 q = static_cast<u128>(3) * n + 1;
            n = static_cast<uint64_t>(q >> ctz128(q));
        }
    }

    TrafficResults res{};
    res.N_odd = N_odd;
    const uint64_t thresh_mod1 = (3 * (N_max - 1) + 1) / 4;  // (4n - 1)/3 <= N_max - 1 <=> n <= (3*(N_max-1)+1)/4

    const std::vector<uint64_t> w_grid = {
        1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000,
        10000, 20000, 50000, 100000, 200000, 500000, 1000000
    };
    std::vector<uint64_t> ccdf_cnt(w_grid.size(), 0);

    const std::vector<uint64_t> hill_w0 = {50, 100, 250, 500, 1000, 2500, 5000};
    std::vector<uint64_t> hill_cnt(hill_w0.size(), 0);
    std::vector<double> hill_logsum(hill_w0.size(), 0.0);

    std::vector<std::pair<uint64_t, uint64_t>> hubs;
    hubs.reserve(64);

    for (uint64_t i = 0; i < N_odd; ++i) {
        uint64_t n = 2 * i + 1;
        uint32_t w = traffic[i];
        int r3 = static_cast<int>(n % 3);
        res.total_mod3[r3]++;
        if (w == 1) res.leaves_mod3[r3]++;
        if (r3 == 1) {
            bool pred_leaf = (n > thresh_mod1);
            if ((w == 1) != pred_leaf) res.mod1_leaf_mismatches++;
        }
        for (size_t k = 0; k < w_grid.size(); ++k) {
            if (w >= w_grid[k]) ccdf_cnt[k]++;
        }
        if (w >= hill_w0[0]) {
            double lw = std::log(static_cast<double>(w));
            for (size_t k = 0; k < hill_w0.size(); ++k) {
                if (w >= hill_w0[k]) {
                    hill_cnt[k]++;
                    hill_logsum[k] += lw - std::log(static_cast<double>(hill_w0[k]));
                }
            }
        }
        if (w >= 500000) hubs.emplace_back(w, n);
    }

    for (size_t k = 0; k < w_grid.size(); ++k) {
        res.ccdf.emplace_back(w_grid[k], ccdf_cnt[k]);
    }
    for (size_t k = 0; k < hill_w0.size(); ++k) {
        double alpha = static_cast<double>(hill_cnt[k]) / hill_logsum[k];
        double se = alpha / std::sqrt(static_cast<double>(hill_cnt[k]));
        res.hill.emplace_back(hill_w0[k], hill_cnt[k], alpha, se);
    }
    std::sort(hubs.begin(), hubs.end(), std::greater<>());
    for (size_t k = 0; k < std::min<size_t>(10, hubs.size()); ++k) {
        res.top_hubs.emplace_back(hubs[k].second, hubs[k].first);
    }
    return res;
}

// ---------- PILLAR 2: Valuation-Threshold Renewal Process at 10^16 ----------
struct RenewalStats {
    int m;
    std::string mode;
    uint64_t n_gaps = 0;
    double sum_g = 0.0, sum_g2 = 0.0;
    uint64_t n_pairs = 0;
    double sum_x = 0.0, sum_y = 0.0, sum_x2 = 0.0, sum_y2 = 0.0, sum_xy = 0.0;
    static constexpr int HIST_MAX = 64;  // bins 1..63, bin 64 = >=64
    std::array<uint64_t, HIST_MAX + 1> hist{};
};

std::vector<RenewalStats> run_pillar2_renewal() {
    const uint64_t M_orbits = 300000;
    const uint64_t N_base = 10000000000000000ULL;  // 10^16
    const uint64_t BULK_CUT = 1000000ULL;
    SplitMix64 rng(0x24242424ULL);

    // m = 2, 3, 4, 5, 6 -> indices 0..4 for BULK, 5..9 for FULL
    std::vector<RenewalStats> st(10);
    for (int i = 0; i < 5; ++i) {
        st[i].m = i + 2;
        st[i].mode = "BULK";
        st[i + 5].m = i + 2;
        st[i + 5].mode = "FULL";
    }

    auto record_gap = [](RenewalStats& s, int gap, int& prev_gap) {
        s.n_gaps++;
        double dg = static_cast<double>(gap);
        s.sum_g += dg;
        s.sum_g2 += dg * dg;
        int b = std::min(gap, RenewalStats::HIST_MAX);
        s.hist[b]++;
        if (prev_gap > 0) {
            double px = static_cast<double>(prev_gap);
            s.n_pairs++;
            s.sum_x += px;
            s.sum_y += dg;
            s.sum_x2 += px * px;
            s.sum_y2 += dg * dg;
            s.sum_xy += px * dg;
        }
        prev_gap = gap;
    };

    for (uint64_t i = 0; i < M_orbits; ++i) {
        u128 n = static_cast<u128>(N_base + (rng.next() % N_base)) | 1ULL;
        int step = 0;
        std::array<int, 5> last_b = {-1, -1, -1, -1, -1};
        std::array<int, 5> prev_b = {-1, -1, -1, -1, -1};
        std::array<int, 5> last_f = {-1, -1, -1, -1, -1};
        std::array<int, 5> prev_f = {-1, -1, -1, -1, -1};
        bool in_bulk = true;

        while (n != 1) {
            if (in_bulk && n < BULK_CUT) in_bulk = false;
            u128 q = 3 * n + 1;
            int v = ctz128(q);
            n = q >> v;
            ++step;
            for (int k = 0; k < 5; ++k) {
                int m_thr = k + 2;
                if (v >= m_thr) {
                    if (in_bulk) {
                        if (last_b[k] >= 0) record_gap(st[k], step - last_b[k], prev_b[k]);
                        last_b[k] = step;
                    }
                    if (last_f[k] >= 0) record_gap(st[k + 5], step - last_f[k], prev_f[k]);
                    last_f[k] = step;
                }
            }
        }
    }
    return st;
}

// ---------- PILLAR 3: Matthews-Watts Mod-3 Criticality (m1*m2 = 27) ----------
struct Mod3Map {
    int m1, m2;
    int r1, r2;
    std::string label;
    Mod3Map(int a, int b) : m1(a), m2(b) {
        r1 = (3 - (m1 % 3)) % 3;
        r2 = (3 - ((2 * m2) % 3)) % 3;
        label = "M_" + std::to_string(m1) + "_" + std::to_string(m2);
    }
    inline u128 step(u128 n, int& res_out) const {
        int r = static_cast<int>(n % 3);
        res_out = r;
        if (r == 0) return n / 3;
        if (r == 1) return (static_cast<u128>(m1) * n + static_cast<u128>(r1)) / 3;
        return (static_cast<u128>(m2) * n + static_cast<u128>(r2)) / 3;
    }
};

struct Mod3DriftRow {
    std::string label;
    int m1, m2;
    double th_lambda;
    double emp_lambda;
    uint64_t steps;
    double p0, p1, p2;
    int cycles_found;
    int max_cyc_len;
};

struct Mod3CapRow {
    std::string label;
    int m1, m2;
    int exp10;
    uint64_t samples;
    uint64_t captured;
    uint64_t escaped;
    uint64_t timeouts;
};

void run_pillar3_mod3(std::vector<Mod3DriftRow>& drift_rows, std::vector<Mod3CapRow>& cap_rows) {
    const std::vector<Mod3Map> maps = {
        Mod3Map(2, 2), Mod3Map(4, 4), Mod3Map(4, 5), Mod3Map(5, 5),
        Mod3Map(4, 7), Mod3Map(5, 7), Mod3Map(7, 7)
    };
    const u128 ESC_BARRIER = static_cast<u128>(1) << 105;

    for (const auto& mp : maps) {
        // A. Bulk Lyapunov drift at 10^16 (50,000 starts x up to 200 steps)
        SplitMix64 rng(0x33333333ULL ^ static_cast<uint64_t>(mp.m1 * 100 + mp.m2));
        const uint64_t N_base = 10000000000000000ULL;
        uint64_t tot_steps = 0;
        std::array<uint64_t, 3> r_cnt{};
        double sum_dlog = 0.0;

        for (int i = 0; i < 50000; ++i) {
            u128 n = static_cast<u128>(N_base + (rng.next() % N_base));
            for (int s = 0; s < 200; ++s) {
                if (n < 1000000ULL || n > ESC_BARRIER) break;
                int r = 0;
                u128 nxt = mp.step(n, r);
                sum_dlog += std::log(static_cast<double>(nxt)) - std::log(static_cast<double>(n));
                r_cnt[r]++;
                tot_steps++;
                n = nxt;
            }
        }

        // Discover distinct positive cycles reachable from n = 1..10,000
        std::set<uint64_t> cyc_mins;
        int max_clen = 0;
        for (uint64_t n0 = 1; n0 <= 10000; ++n0) {
            u128 tort = n0, hare = n0;
            int r_tmp = 0;
            for (int s = 0; s < 2000; ++s) {
                if (hare > ESC_BARRIER) break;
                tort = mp.step(tort, r_tmp);
                hare = mp.step(hare, r_tmp);
                if (hare > ESC_BARRIER) break;
                hare = mp.step(hare, r_tmp);
                if (tort == hare) {
                    u128 cur = mp.step(tort, r_tmp);
                    u128 mn = tort;
                    int clen = 1;
                    while (cur != tort && clen < 5000) {
                        if (cur < mn) mn = cur;
                        cur = mp.step(cur, r_tmp);
                        ++clen;
                    }
                    if (mn <= 1000000000000ULL) {
                        cyc_mins.insert(static_cast<uint64_t>(mn));
                        if (clen > max_clen) max_clen = clen;
                    }
                    break;
                }
            }
        }

        double th_lam = std::log(static_cast<double>(mp.m1 * mp.m2) / 27.0) / 3.0;
        drift_rows.push_back({
            mp.label, mp.m1, mp.m2, th_lam,
            sum_dlog / static_cast<double>(tot_steps),
            tot_steps,
            static_cast<double>(r_cnt[0]) / tot_steps,
            static_cast<double>(r_cnt[1]) / tot_steps,
            static_cast<double>(r_cnt[2]) / tot_steps,
            static_cast<int>(cyc_mins.size()),
            max_clen
        });

        // B. Capture vs Escape scaling for near-critical & supercritical maps (m1*m2 >= 25)
        if (mp.m1 * mp.m2 >= 25) {
            const std::vector<int> cap_exps = {4, 5, 6, 7};
            for (int e : cap_exps) {
                uint64_t base = 1;
                for (int j = 0; j < e; ++j) base *= 10;
                const uint64_t M_cap = 50000;
                uint64_t cap = 0, esc = 0, tout = 0;
                SplitMix64 crng(0x44444444ULL ^ (static_cast<uint64_t>(mp.m1 * 100 + mp.m2) << 8) ^ static_cast<uint64_t>(e));
                for (uint64_t i = 0; i < M_cap; ++i) {
                    u128 n = static_cast<u128>(base + (crng.next() % base));
                    int r_tmp = 0;
                    bool done = false;
                    for (int s = 0; s < 50000; ++s) {
                        if (n <= 1000) {
                            ++cap;
                            done = true;
                            break;
                        }
                        if (n >= ESC_BARRIER) {
                            ++esc;
                            done = true;
                            break;
                        }
                        n = mp.step(n, r_tmp);
                    }
                    if (!done) ++tout;
                }
                cap_rows.push_back({mp.label, mp.m1, mp.m2, e, M_cap, cap, esc, tout});
            }
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/topic24_traffic_renewal_mod3_raw.csv";
    auto t0 = std::chrono::steady_clock::now();

    auto p1 = run_pillar1_traffic();
    auto p2 = run_pillar2_renewal();
    std::vector<Mod3DriftRow> p3_drift;
    std::vector<Mod3CapRow> p3_cap;
    run_pillar3_mod3(p3_drift, p3_cap);

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    std::ofstream out(out_path);
    out << std::fixed << std::setprecision(10);
    out << "section,key1,key2,v1,v2,v3,v4,v5,v6,v7,v8\n";

    // Pillar 1
    out << "LEAF_THEOREM,ALL," << p1.N_odd << ","
        << p1.total_mod3[0] << "," << p1.leaves_mod3[0] << ","
        << p1.total_mod3[1] << "," << p1.leaves_mod3[1] << ","
        << p1.total_mod3[2] << "," << p1.leaves_mod3[2] << ","
        << p1.mod1_leaf_mismatches << ",0\n";
    for (const auto& [w, cnt] : p1.ccdf) {
        out << "TRAFFIC_CCDF," << w << "," << cnt << ","
            << (static_cast<double>(cnt) / p1.N_odd) << ",0,0,0,0,0,0,0\n";
    }
    for (const auto& [w0, cnt, alpha, se] : p1.hill) {
        out << "TRAFFIC_HILL," << w0 << "," << cnt << "," << alpha << "," << se << ",0,0,0,0,0,0\n";
    }
    for (size_t k = 0; k < p1.top_hubs.size(); ++k) {
        out << "TOP_HUB," << (k + 1) << "," << p1.top_hubs[k].first << "," << p1.top_hubs[k].second << ",0,0,0,0,0,0,0\n";
    }

    // Pillar 2
    for (const auto& s : p2) {
        double mean = s.sum_g / s.n_gaps;
        double var = s.sum_g2 / s.n_gaps - mean * mean;
        double fano = var / mean;
        double mx = s.sum_x / s.n_pairs;
        double my = s.sum_y / s.n_pairs;
        double vx = s.sum_x2 / s.n_pairs - mx * mx;
        double vy = s.sum_y2 / s.n_pairs - my * my;
        double cov = s.sum_xy / s.n_pairs - mx * my;
        double r1 = cov / std::sqrt(vx * vy);
        out << "RENEWAL_STAT," << s.mode << "," << s.m << ","
            << s.n_gaps << "," << mean << "," << var << "," << fano << "," << r1 << ",0,0,0\n";
        for (int b = 1; b <= RenewalStats::HIST_MAX; ++b) {
            out << "RENEWAL_HIST," << s.mode << "_" << s.m << "," << b << "," << s.hist[b] << ",0,0,0,0,0,0,0\n";
        }
    }

    // Pillar 3
    for (const auto& d : p3_drift) {
        out << "MOD3_DRIFT," << d.label << "," << (d.m1 * d.m2) << ","
            << d.th_lambda << "," << d.emp_lambda << "," << d.steps << ","
            << d.p0 << "," << d.p1 << "," << d.p2 << ","
            << d.cycles_found << "," << d.max_cyc_len << "\n";
    }
    for (const auto& c : p3_cap) {
        out << "MOD3_CAP," << c.label << "," << c.exp10 << ","
            << c.samples << "," << c.captured << "," << c.escaped << "," << c.timeouts << ",0,0,0,0\n";
    }

    std::cout << "Topic 24 complete in " << std::fixed << std::setprecision(3) << elapsed
              << " s -> " << out_path << "\n";
    return 0;
}

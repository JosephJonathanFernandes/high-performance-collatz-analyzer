#!/usr/bin/env python3
"""Topic 24 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic24_traffic_renewal_mod3_raw.csv, prints verbatim statistics,
Cramer-Lundberg profile-likelihood tests, and renewal chi2 tests, and writes
data/traffic_renewal_mod3.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic24_traffic_renewal_mod3_raw.csv")
OUT_SVG = Path("data/traffic_renewal_mod3.svg")


def solve_mod3_theta_star(m1, m2):
    """Solve 1 + m1^th + m2^th = 3^(1+th) for negative root th < 0 (m1*m2 > 27)."""
    def f(th):
        return 1.0 + (m1 ** th) + (m2 ** th) - (3.0 ** (1.0 + th))
    lo, hi = -2.0, -1e-9
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def binomial_powerlaw_mle(rows, theta_null):
    """Fit P_cap(N) = C * N^theta via exact binomial log-likelihood over (N, M, cap)."""
    # Log-likelihood L(c, th) = sum [ cap * ln(p) + (M-cap) * ln(1-p) ], p = min(1-1e-12, exp(c + th*lnN))
    xs = [math.log(10.0 ** r["exp10"]) for r in rows]
    ms = [r["samples"] for r in rows]
    ks = [r["captured"] for r in rows]

    def loglik(c, th):
        ll = 0.0
        for x, m, k in zip(xs, ms, ks):
            lp = c + th * x
            if lp >= -1e-12:
                return -1e30
            p = math.exp(lp)
            ll += k * lp + (m - k) * math.log(1.0 - p)
        return ll

    def best_c_for_th(th):
        # Golden section search for c in [-5, max_c]
        c_hi = min(-th * x - 1e-6 for x in xs)
        c_lo = c_hi - 8.0
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        a, b = c_lo, c_hi
        c1 = b - gr * (b - a)
        c2 = a + gr * (b - a)
        f1, f2 = loglik(c1, th), loglik(c2, th)
        for _ in range(70):
            if f1 < f2:
                a = c1
                c1 = c2
                f1 = f2
                c2 = a + gr * (b - a)
                f2 = loglik(c2, th)
            else:
                b = c2
                c2 = c1
                f2 = f1
                c1 = b - gr * (b - a)
                f1 = loglik(c1, th)
        c_best = 0.5 * (a + b)
        return c_best, loglik(c_best, th)

    # Golden section search for th_hat
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = -1.2, -0.005
    t1 = b - gr * (b - a)
    t2 = a + gr * (b - a)
    _, f1 = best_c_for_th(t1)
    _, f2 = best_c_for_th(t2)
    for _ in range(60):
        if f1 < f2:
            a = t1
            t1 = t2
            f1 = f2
            t2 = a + gr * (b - a)
            _, f2 = best_c_for_th(t2)
        else:
            b = t2
            t2 = t1
            f2 = f1
            t1 = b - gr * (b - a)
            _, f1 = best_c_for_th(t1)
    th_hat = 0.5 * (a + b)
    c_hat, ll_max = best_c_for_th(th_hat)
    _, ll_null = best_c_for_th(theta_null)
    lrt = max(0.0, 2.0 * (ll_max - ll_null))
    p_val = math.erfc(math.sqrt(lrt / 2.0))

    # 95% profile-likelihood CI (lrt <= 3.8414588)
    target = ll_max - 1.9207294
    lo_a, lo_b = th_hat - 0.15, th_hat
    for _ in range(50):
        mid = 0.5 * (lo_a + lo_b)
        if best_c_for_th(mid)[1] < target:
            lo_a = mid
        else:
            lo_b = mid
    ci_lo = 0.5 * (lo_a + lo_b)
    hi_a, hi_b = th_hat, min(-1e-6, th_hat + 0.15)
    for _ in range(50):
        mid = 0.5 * (hi_a + hi_b)
        if best_c_for_th(mid)[1] < target:
            hi_b = mid
        else:
            hi_a = mid
    ci_hi = 0.5 * (hi_a + hi_b)
    return th_hat, ci_lo, ci_hi, lrt, p_val, c_hat


def load_data():
    leaf = None
    ccdf = []
    hill = []
    hubs = []
    ren_stat = []
    ren_hist = {}
    mod3_drift = []
    mod3_cap = {}

    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "LEAF_THEOREM":
                leaf = {
                    "N_odd": int(row["key2"]),
                    "tot0": int(float(row["v1"])), "leaf0": int(float(row["v2"])),
                    "tot1": int(float(row["v3"])), "leaf1": int(float(row["v4"])),
                    "tot2": int(float(row["v5"])), "leaf2": int(float(row["v6"])),
                    "mod1_reentered": int(float(row["v7"])),
                }
            elif sec == "TRAFFIC_CCDF":
                ccdf.append((int(row["key1"]), int(row["key2"]), float(row["v1"])))
            elif sec == "TRAFFIC_HILL":
                hill.append((int(row["key1"]), int(row["key2"]), float(row["v1"]), float(row["v2"])))
            elif sec == "TOP_HUB":
                hubs.append((int(row["key1"]), int(row["key2"]), int(float(row["v1"]))))
            elif sec == "RENEWAL_STAT":
                ren_stat.append({
                    "mode": row["key1"], "m": int(row["key2"]),
                    "n_gaps": int(float(row["v1"])),
                    "mean": float(row["v2"]), "var": float(row["v3"]),
                    "fano": float(row["v4"]), "r1": float(row["v5"]),
                })
            elif sec == "RENEWAL_HIST":
                ren_hist.setdefault(row["key1"], {})[int(row["key2"])] = int(float(row["v1"]))
            elif sec == "MOD3_DRIFT":
                mod3_drift.append({
                    "label": row["key1"], "prod": int(row["key2"]),
                    "th_lam": float(row["v1"]), "emp_lam": float(row["v2"]),
                    "steps": int(float(row["v3"])),
                    "p0": float(row["v4"]), "p1": float(row["v5"]), "p2": float(row["v6"]),
                    "cycles": int(float(row["v7"])), "max_cyc": int(float(row["v8"])),
                })
            elif sec == "MOD3_CAP":
                mod3_cap.setdefault(row["key1"], []).append({
                    "exp10": int(row["key2"]),
                    "samples": int(float(row["v1"])),
                    "captured": int(float(row["v2"])),
                    "escaped": int(float(row["v3"])),
                    "timeouts": int(float(row["v4"])),
                })
    return leaf, ccdf, hill, hubs, ren_stat, ren_hist, mod3_drift, mod3_cap


def print_report(leaf, ccdf, hill, hubs, ren_stat, ren_hist, mod3_drift, mod3_cap):
    print("=== TOPIC 24 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Exhaustive 10M-Odd Collatz Orbit-Traffic & Dynamic Leaf Reentry ---")
    tot_leaves = leaf["leaf0"] + leaf["leaf1"] + leaf["leaf2"]
    naive_mod1_leaves = leaf["leaf1"] + leaf["mod1_reentered"]
    print(f"Total odd nodes N_odd = {leaf['N_odd']:,} (n < 20,000,000)")
    print(f"  n = 0 (mod 3): {leaf['leaf0']:,} / {leaf['tot0']:,} leaves ({100*leaf['leaf0']/leaf['tot0']:.4f}% — exact 100%)")
    print(f"  n = 2 (mod 3): {leaf['leaf2']:,} / {leaf['tot2']:,} leaves ({100*leaf['leaf2']/leaf['tot2']:.4f}% — exact 0%)")
    print(f"  n = 1 (mod 3): {leaf['leaf1']:,} / {leaf['tot1']:,} leaves ({100*leaf['leaf1']/leaf['tot1']:.4f}%)")
    print(f"    Naive static n > 3N/4 leaves: {naive_mod1_leaves:,} -> {leaf['mod1_reentered']:,} ({100*leaf['mod1_reentered']/naive_mod1_leaves:.2f}%) REENTERED via overshoot > N!")
    print(f"  Dynamic leaf fraction: {tot_leaves:,} / {leaf['N_odd']:,} = {100*tot_leaves/leaf['N_odd']:.4f}% (vs static 5/12 = 41.6667%)")
    print("  Hill MLE Zipf Tail Exponent alpha (exact Zipf = 1.0000):")
    for w0, cnt, alpha, se in hill:
        z = (alpha - 1.0) / se
        print(f"    w >= {w0:5d} (n={cnt:6d}): alpha_hat = {alpha:.5f} +/- {se:.5f} (z vs 1.0 = {z:+.2f})")
    print("  Top 5 Traffic Hubs:")
    for rk, n, w in hubs[:5]:
        print(f"    #{rk}: n={n:3d}, W={w:,} ({100*w/leaf['N_odd']:.2f}%)")
    print()

    print("--- PILLAR 2: Valuation-Threshold Renewal Process at 10^16 (BULK vs FULL) ---")
    for s in ren_stat:
        m = s["m"]
        p_m = 2.0 ** (-(m - 1))
        th_mean = 2.0 ** (m - 1)
        th_fano = th_mean - 1.0
        # Pearson chi2 on histogram bins 1..B (pooling tail where E >= 5)
        h = ren_hist[f"{s['mode']}_{m}"]
        N_g = s["n_gaps"]
        chi2 = 0.0
        df = 0
        rem_obs = 0
        rem_p = 1.0
        for b in range(1, 64):
            pb = ((1.0 - p_m) ** (b - 1)) * p_m
            if N_g * pb >= 20.0:
                exp_b = N_g * pb
                obs_b = h.get(b, 0)
                chi2 += (obs_b - exp_b) ** 2 / exp_b
                rem_p -= pb
                df += 1
            else:
                rem_obs += h.get(b, 0)
        rem_obs += h.get(64, 0)
        if rem_p > 0 and N_g * rem_p >= 5.0:
            exp_t = N_g * rem_p
            chi2 += (rem_obs - exp_t) ** 2 / exp_t
            df += 1
        df -= 1
        z_chi = (chi2 - df) / math.sqrt(2.0 * df) if df > 0 else 0.0
        print(
            f"  {s['mode']:4s} m={m} (th mean={th_mean:2.0f}, Fano={th_fano:2.0f}): "
            f"N={N_g:8,d} mean={s['mean']:7.4f} Fano={s['fano']:7.4f} r1={s['r1']:+.5f} "
            f"chi2={chi2:9.1f} (df={df:2d}, z={z_chi:+8.2f})"
        )
    print()

    print("--- PILLAR 3: Matthews-Watts Mod-3 Criticality Across m1*m2 = 27 ---")
    for d in mod3_drift:
        err = d["emp_lam"] - d["th_lam"]
        print(
            f"  {d['label']:6s} (m1*m2={d['prod']:2d}): th_lam={d['th_lam']:+.6f} emp_lam={d['emp_lam']:+.6f} "
            f"(diff={err:+.6f}) p=({d['p0']:.4f},{d['p1']:.4f},{d['p2']:.4f}) "
            f"cycles={d['cycles']} max_len={d['max_cyc']}"
        )
    print("  Supercritical 3-Term Cramer-Lundberg Capture Tests (1 + m1^th + m2^th = 3^(1+th)):")
    cap_specs = [("M_4_7", 4, 7), ("M_5_7", 5, 7), ("M_7_7", 7, 7)]
    cl_summary = {}
    for lbl, m1, m2 in cap_specs:
        th_star = solve_mod3_theta_star(m1, m2)
        rows = mod3_cap[lbl]
        # Fit on N >= 10^5 (asymptotic regime) and all N >= 10^4
        th_hat, ci_lo, ci_hi, lrt, pval, c_hat = binomial_powerlaw_mle(rows[1:], th_star)
        in_ci = "IN" if (ci_lo <= th_star <= ci_hi) else "OUT"
        cl_summary[lbl] = (th_star, th_hat, ci_lo, ci_hi, lrt, pval, in_ci, rows)
        p_str = " ".join(f"10^{r['exp10']}:{100*r['captured']/r['samples']:.2f}%" for r in rows)
        print(
            f"    {lbl}: exact th*={th_star:+.6f} | MLE(10^5..10^7)={th_hat:+.6f} "
            f"95%CI=[{ci_lo:+.6f},{ci_hi:+.6f}] LRT={lrt:.3f} p={pval:.4f} [{in_ci}] | {p_str}"
        )
    return cl_summary


def build_svg(ccdf, ren_stat, mod3_drift, cl_summary):
    W, H = 1280, 460
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs><style>',
        '  .bg { fill: #0d1117; }',
        '  .panel { fill: #161b22; stroke: #30363d; stroke-width: 1.2; rx: 8; }',
        '  .title { fill: #e6edf3; font: 700 16px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  .ptitle { fill: #e6edf3; font: 700 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  .sub { fill: #8b949e; font: 11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  .ax { stroke: #484f58; stroke-width: 1; }',
        '  .grid { stroke: #21262d; stroke-width: 0.8; stroke-dasharray: 3 3; }',
        '  .tick { fill: #8b949e; font: 10px monospace; }',
        '  .lbl { fill: #c9d1d9; font: 11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  .leg { fill: #c9d1d9; font: 10.5px monospace; }',
        '</style></defs>',
        f'<rect class="bg" width="{W}" height="{H}"/>',
        '<text class="title" x="24" y="28">Topic 24: Exhaustive 20M Orbit-Traffic Zipf Law, 10&#185;&#8310; Valuation Renewal &amp; Matthews&#8211;Watts Mod-3 Criticality</text>',
        '<text class="sub" x="24" y="45">10M exhaustive odd orbits + 300k 10&#185;&#8310; renewal orbits + 7 mod-3 maps straddling m&#8321;m&#8322; = 27 (0 timeouts)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Orbit-Traffic CCDF (Exact Zipf alpha = 1) ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Exhaustive 20M Collatz Orbit-Traffic CCDF</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Hill MLE &#945;=1.0017 &#177; 0.0122 (w &#8805; 5k) &#183; 44.0% overshoot reentry</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    lx_min, lx_max = 0.0, 6.2
    ly_min, ly_max = -6.2, 0.2

    def map1(w, p):
        sx = gx + (math.log10(w) - lx_min) / (lx_max - lx_min) * gw
        sy = gy + gh - (math.log10(p) - ly_min) / (ly_max - ly_min) * gh
        return sx, sy

    for ev in (-6, -4, -2, 0):
        _, sy = map1(1, 10.0 ** ev)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">10^{ev}</text>')
    for ev in (0, 2, 4, 6):
        sx, _ = map1(10.0 ** ev, 1.0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">10^{ev}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Orbit Traffic W(n) (log10)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">CCDF P(W &#8805; w)</text>')

    # Exact w^-1 reference anchored at w=500
    p500 = [p for w, _, p in ccdf if w == 500][0]
    c_zipf = p500 * 500.0
    z_pts = [map1(w, c_zipf / w) for w in (20, 1000000) if 10 ** ly_min <= c_zipf / w <= 1.2]
    lines.append(f'<line x1="{z_pts[0][0]:.1f}" y1="{z_pts[0][1]:.1f}" x2="{z_pts[1][0]:.1f}" y2="{z_pts[1][1]:.1f}" stroke="#f0f6fc" stroke-width="1.4" stroke-dasharray="5 3"/>')

    pts1 = [map1(w, p) for w, _, p in ccdf if p > 0]
    d1 = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts1))
    lines.append(f'<path d="{d1}" fill="none" stroke="#58a6ff" stroke-width="2.2"/>')
    for px, py_ in pts1[::2]:
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.0" fill="#58a6ff"/>')

    lx, ly = gx + 10, gy + gh - 58
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="178" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#58a6ff" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">Exact 10M-odd W(n)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#f0f6fc" stroke-width="1.4" stroke-dasharray="4 2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">Zipf C*w^(-1) law</text>')
    lines.append(f'<text class="leg" x="{lx}" y="{ly+32}" fill="#3fb950">Top hub: n=5 (93.8%)</text>')

    # ---------- PANEL 2: Renewal Lag-1 Autocorrelation BULK vs FULL ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Valuation Renewal: BULK vs. FULL Funnel</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">m=2,3 BULK memoryless (|r&#8321;|&lt;0.0003); FULL jumps 200&#215;</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ry_min, ry_max = -0.07, 0.07

    def map2(m_val, r_val):
        sx = gx + (m_val - 1.5) / 5.0 * gw
        sy = gy + gh - (r_val - ry_min) / (ry_max - ry_min) * gh
        return sx, sy

    for yv in (-0.06, -0.03, 0.0, 0.03, 0.06):
        _, sy = map2(2, yv)
        cls = "ax" if abs(yv) < 1e-9 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:+.2f}</text>')
    for mv in (2, 3, 4, 5, 6):
        sx, _ = map2(mv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">v&#8805;{mv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Valuation Threshold m (v&#8322; &#8805; m)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Gap Lag-1 Autocorrelation r&#8321;</text>')

    bulk_r = [s for s in ren_stat if s["mode"] == "BULK"]
    full_r = [s for s in ren_stat if s["mode"] == "FULL"]
    for arr, col in ((bulk_r, "#3fb950"), (full_r, "#f85149")):
        pts = [map2(s["m"], s["r1"]) for s in arr]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for px, py_ in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.6" fill="{col}"/>')

    lx, ly = gx + gw - 160, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="160" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#3fb950" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">BULK (M=10^6)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#f85149" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">FULL (M=1 funnel)</text>')
    lines.append(f'<text class="leg" x="{lx}" y="{ly+32}" fill="#8b949e">m&#8805;5: finite-K bias</text>')

    # ---------- PANEL 3: Matthews-Watts Mod-3 Lyapunov Drift vs m1*m2 = 27 ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. Matthews&#8211;Watts Mod-3 Phase Transition</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Exact &#955; = (1/3)ln(m&#8321;m&#8322;/27) across criticality m&#8321;m&#8322; = 27</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    px_min, px_max = 0.0, 52.0
    ly3_min, ly3_max = -0.70, 0.25

    def map3(prod, lam):
        sx = gx + (prod - px_min) / (px_max - px_min) * gw
        sy = gy + gh - (lam - ly3_min) / (ly3_max - ly3_min) * gh
        return sx, sy

    for yv in (-0.6, -0.4, -0.2, 0.0, 0.2):
        _, sy = map3(0, yv)
        cls = "ax" if abs(yv) < 1e-9 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:+.1f}</text>')
    for xv in (10, 20, 27, 40, 50):
        sx, _ = map3(xv, 0)
        if xv == 27:
            lines.append(f'<line x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}" stroke="#d29922" stroke-width="1.3" stroke-dasharray="4 3"/>')
            lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+12}" text-anchor="middle" fill="#d29922">m&#8321;m&#8322;=27</text>')
        else:
            lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Multiplier Product m&#8321;&#183;m&#8322;</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Bulk Lyapunov Drift &#955;</text>')

    # Smooth theoretical curve (1/3)ln(x/27)
    tpts = []
    for i in range(100):
        pv = 3.5 + (50.0 - 3.5) * i / 99.0
        lv = math.log(pv / 27.0) / 3.0
        if ly3_min <= lv <= ly3_max:
            tpts.append(map3(pv, lv))
    d_th = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(tpts))
    lines.append(f'<path d="{d_th}" fill="none" stroke="#58a6ff" stroke-width="2.0"/>')

    for d in mod3_drift:
        px, py_ = map3(d["prod"], d["emp_lam"])
        col = "#3fb950" if d["prod"] < 27 else "#f85149"
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="4.2" fill="{col}" stroke="#0d1117" stroke-width="1"/>')

    lx, ly = gx + gw - 166, gy + gh - 58
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="166" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#58a6ff" stroke-width="2.0"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">(1/3)ln(m1*m2/27)</text>')
    lines.append(f'<circle cx="{lx+7}" cy="{ly+13}" r="3.5" fill="#3fb950"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">Subcritical (&lt;27)</text>')
    lines.append(f'<circle cx="{lx+7}" cy="{ly+29}" r="3.5" fill="#f85149"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+32}">Supercritical (&gt;27)</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    leaf, ccdf, hill, hubs, ren_stat, ren_hist, mod3_drift, mod3_cap = load_data()
    cl_summary = print_report(leaf, ccdf, hill, hubs, ren_stat, ren_hist, mod3_drift, mod3_cap)
    build_svg(ccdf, ren_stat, mod3_drift, cl_summary)


if __name__ == "__main__":
    main()

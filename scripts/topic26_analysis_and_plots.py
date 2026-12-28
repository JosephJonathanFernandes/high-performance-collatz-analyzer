#!/usr/bin/env python3
"""Topic 26 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic26_primes_spectrum_runup_raw.csv, computes exact p x p Syracuse
Markov matrix powers (P_p^L)_{0,0} for L=1..8, prime vs composite z-tests, and
Gumbel double-log run-up fits, prints verbatim summaries, and writes
data/primes_spectrum_runup.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic26_primes_spectrum_runup_raw.csv")
OUT_SVG = Path("data/primes_spectrum_runup.svg")


def build_syracuse_markov(p):
    """Build exact p x p Syracuse transition matrix P_p(r, s) = sum_{v>=1: (3r+1)2^-v = s mod p} 2^-v."""
    inv2 = pow(2, -1, p)
    # Find multiplicative order of 2 mod p
    cur = 1
    ord2 = 0
    for k in range(1, p):
        cur = (cur * 2) % p
        if cur == 1:
            ord2 = k
            break
    denom = 1.0 - (2.0 ** (-ord2))
    P = [[0.0] * p for _ in range(p)]
    for r in range(p):
        base = (3 * r + 1) % p
        if base == 0:
            P[r][0] = 1.0
        else:
            val = base
            for v in range(1, ord2 + 1):
                val = (val * inv2) % p
                P[r][val] += (2.0 ** (-v)) / denom
    return P


def mat_mul(A, B):
    n = len(A)
    C = [[0.0] * n for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Ci = C[i]
        for k in range(n):
            aik = Ai[k]
            if aik == 0.0:
                continue
            Bk = B[k]
            for j in range(n):
                Ci[j] += aik * Bk[j]
    return C


def exact_return_curve(p, max_L=8):
    """Return list [(L, (P_p^L)_{0,0}) for L=1..max_L]."""
    P = build_syracuse_markov(p)
    M = P
    out = [M[0][0]]
    for _ in range(2, max_L + 1):
        M = mat_mul(M, P)
        out.append(M[0][0])
    return out


def ols_2param(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    sst = sum((y - my) ** 2 for y in ys)
    sse = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - sse / sst if sst > 0 else 1.0
    return a, b, r2


def load_data():
    prime_tot = None
    shells = []
    lags = {}
    runups = []
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "PRIME_TOT":
                prime_tot = {
                    "primes": int(float(row["v1"])),
                    "comps": int(float(row["v2"])),
                    "twin_pairs": int(float(row["v3"])),
                    "twin_eq": int(float(row["v4"])),
                    "m65_pairs": int(float(row["v5"])),
                    "m65_eq": int(float(row["v6"])),
                    "gen_pairs": int(float(row["v7"])),
                    "gen_eq": int(float(row["v8"])),
                }
            elif sec == "PRIME_SHELL":
                shells.append({
                    "k": int(row["key1"]),
                    "n_p": int(row["key2"]),
                    "n_c": int(float(row["v1"])),
                    "m_p": float(row["v2"]),
                    "v_p": float(row["v3"]),
                    "ln_p": float(row["v4"]),
                    "m_c": float(row["v5"]),
                    "v_c": float(row["v6"]),
                    "ln_c": float(row["v7"]),
                    "twin_rate": float(row["v8"]),
                    "m65_rate": float(row["v9"]),
                })
            elif sec == "PRIME_LAG":
                p = int(row["key1"])
                L = int(row["key2"])
                lags.setdefault(p, {})[L] = (
                    int(float(row["v1"])),
                    int(float(row["v2"])),
                    float(row["v3"]),
                )
            elif sec == "RUNUP":
                runups.append({
                    "exp10": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "overflows": int(float(row["v1"])),
                    "ln_n": float(row["v2"]),
                    "m_full": float(row["v3"]),
                    "v_full": float(row["v4"]),
                    "sk_full": float(row["v5"]),
                    "m_bulk": float(row["v6"]),
                    "v_bulk": float(row["v7"]),
                    "sk_bulk": float(row["v8"]),
                    "m_init": float(row["v9"]),
                })
    return prime_tot, shells, lags, runups


def print_report(prime_tot, shells, lags, runups):
    c1 = 1.0 / math.log(4.0 / 3.0)
    print("=== TOPIC 26 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Exhaustive 20M Prime vs. Composite & Twin-Prime Equivalence ---")
    print(f"Total odd primes < 20M: {prime_tot['primes']:,} | odd composites: {prime_tot['comps']:,}")
    print(
        f"Global equal-K pairs: Twin primes {prime_tot['twin_eq']:,}/{prime_tot['twin_pairs']:,} "
        f"({100*prime_tot['twin_eq']/prime_tot['twin_pairs']:.4f}%) | "
        f"mod6=5 control {prime_tot['m65_eq']:,}/{prime_tot['m65_pairs']:,} "
        f"({100*prime_tot['m65_eq']/prime_tot['m65_pairs']:.4f}%) | "
        f"All odd {prime_tot['gen_eq']:,}/{prime_tot['gen_pairs']:,} "
        f"({100*prime_tot['gen_eq']/prime_tot['gen_pairs']:.4f}%)"
    )
    for sh in shells:
        # Adjust composite mean for tiny ln_n difference using exact c1 * (ln_p - ln_c)
        adj_diff = (sh["m_p"] - sh["m_c"]) - c1 * (sh["ln_p"] - sh["ln_c"])
        se = math.sqrt(sh["v_p"] / sh["n_p"] + sh["v_c"] / sh["n_c"])
        z = adj_diff / se
        print(
            f"  2^{sh['k']:2d}..2^{sh['k']+1:2d}: n_p={sh['n_p']:6,d} E[K_p]={sh['m_p']:6.3f} E[K_c]={sh['m_c']:6.3f} "
            f"adj_diff={adj_diff:+.4f} (z={z:+.2f}) | twin={100*sh['twin_rate']:5.2f}% vs m6=5:{100*sh['m65_rate']:5.2f}%"
        )
    print()

    print("--- PILLAR 2: Exact 8-Lag Prime Return Spectrum (P_p^L)_{0,0} vs Empirical ---")
    exact_curves = {}
    max_abs_err = 0.0
    max_err_info = None
    for p in sorted(lags.keys()):
        th = exact_return_curve(p, 8)
        exact_curves[p] = th
        errs = []
        row_str = []
        for L in range(1, 9):
            elig, ret, emp = lags[p][L]
            e = abs(emp - th[L - 1])
            errs.append(e)
            if e > max_abs_err:
                max_abs_err = e
                max_err_info = (p, L, emp, th[L - 1])
            if L in (1, 2, 3, 4, 8):
                row_str.append(f"L{L}:{emp:.4f}/{th[L-1]:.4f}")
        mae = sum(errs) / len(errs)
        print(f"  p={p:2d}: MAE={mae:.5f} | " + "  ".join(row_str))
    print(f"  Global max abs error across all 56 (p, L) cells: {max_abs_err:.5f} at p={max_err_info[0]}, L={max_err_info[1]} (emp={max_err_info[2]:.5f}, exact={max_err_info[3]:.5f})")
    print()

    print("--- PILLAR 3: Global Maximum Run-Up Gumbel Universality (10^6..10^24) ---")
    gumbel_var = (math.pi ** 2) / 6.0
    gumbel_skew = 1.1395470994
    tot_ovf = sum(r["overflows"] for r in runups)
    print(f"Total u128 overflows across 1,600,000 orbits: {tot_ovf}")
    print(f"Exact Gumbel constants: Var = pi^2/6 = {gumbel_var:.6f}, Skew = {gumbel_skew:.6f}")
    ln_cut = math.log(10000.0)
    for r in runups:
        print(
            f"  10^{r['exp10']:2d}: E[U_bulk]={r['m_bulk']:.4f} Var={r['v_bulk']:.4f} Skew={r['sk_bulk']:.4f} | "
            f"E[U_full]={r['m_full']:.4f} Var={r['v_full']:.4f} Skew={r['sk_full']:.4f} | E[R_init]={r['m_init']:.4f}"
        )
    sub = [r for r in runups if r["exp10"] >= 10]
    xs_b = [math.log(r["ln_n"] - ln_cut) for r in sub]
    ys_b = [r["m_bulk"] for r in sub]
    a_b, sl_b, r2_b = ols_2param(xs_b, ys_b)
    xs_f = [math.log(r["ln_n"]) for r in sub]
    ys_f = [r["m_full"] for r in sub]
    a_f, sl_f, r2_f = ols_2param(xs_f, ys_f)
    print(f"  Double-log fit (N>=10^10): E[U_bulk] = {a_b:.4f} + {sl_b:.4f} * ln(ln(n/10^4))  (exact slope 1.0000, R^2={r2_b:.6f})")
    print(f"  Double-log fit (N>=10^10): E[U_full] = {a_f:.4f} + {sl_f:.4f} * ln(ln n)        (R^2={r2_f:.6f})")
    return exact_curves


def build_svg(shells, lags, exact_curves, runups):
    W, H = 1280, 460
    gumbel_var = (math.pi ** 2) / 6.0
    ln_cut = math.log(10000.0)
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
        '<text class="title" x="24" y="28">Topic 26: Exhaustive 20M Prime Equivalence, Exact 8-Lag Prime Return Spectrum &amp; Run-Up Gumbel Law</text>',
        '<text class="sub" x="24" y="45">1.27M odd primes vs 8.73M composites + 56 exact (P_p^L)&#8320;&#8320; predictions + 1.6M u128 orbits (10&#8310;&#8594;10&#178;&#8308;)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Prime vs Composite Adjusted Stopping-Time z-scores ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Exhaustive 20M Prime vs. Composite Null Test</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">All 7 shells &amp; twin primes (32.80% vs 32.77%) strictly null</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    zy_min, zy_max = -3.0, 3.0
    c1 = 1.0 / math.log(4.0 / 3.0)

    def map1(idx, zval):
        sx = gx + (idx + 0.5) / len(shells) * gw
        sy = gy + gh - (zval - zy_min) / (zy_max - zy_min) * gh
        return sx, sy

    # +-1.96 95% band
    _, sy_hi = map1(0, 1.96)
    _, sy_lo = map1(0, -1.96)
    lines.append(f'<rect x="{gx}" y="{sy_hi:.1f}" width="{gw}" height="{sy_lo - sy_hi:.1f}" fill="#3fb950" fill-opacity="0.10"/>')
    for zv in (-2.0, -1.0, 0.0, 1.0, 2.0):
        _, sy = map1(0, zv)
        cls = "ax" if abs(zv) < 1e-9 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{zv:+.0f}&#963;</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Dyadic Shell [2^k, 2^(k+1))</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Prime &#8722; Composite z-score</text>')

    pts1 = []
    for i, sh in enumerate(shells):
        adj_diff = (sh["m_p"] - sh["m_c"]) - c1 * (sh["ln_p"] - sh["ln_c"])
        se = math.sqrt(sh["v_p"] / sh["n_p"] + sh["v_c"] / sh["n_c"])
        z = adj_diff / se
        sx, sy = map1(i, z)
        pts1.append((sx, sy))
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">2^{sh["k"]}</text>')
    d1 = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts1))
    lines.append(f'<path d="{d1}" fill="none" stroke="#58a6ff" stroke-width="2.1"/>')
    for px, py_ in pts1:
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="4.0" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{gx+10}" y="{gy+18}" fill="#3fb950">Shaded: 95% null band (|z| &lt; 1.96)</text>')

    # ---------- PANEL 2: Exact 8-Lag Prime Return Spectrum (p=5, 7, 17) ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Exact 8-Lag Prime Return Spectrum (P_p^L)&#8320;&#8320;</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">56 exact Markov predictions (max abs err = 0.0072)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    py_min, py_max = 0.0, 0.58

    def map2(L, val):
        sx = gx + (L - 0.7) / 7.6 * gw
        sy = gy + gh - (val - py_min) / (py_max - py_min) * gh
        return sx, sy

    for yv in (0.0, 0.15, 0.30, 0.45):
        _, sy = map2(1, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.2f}</text>')
    for Lv in range(1, 9):
        sx, _ = map2(Lv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{Lv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Step Lag L</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Return Prob P(p|n_&#123;j+L&#125; | p|n_j)</text>')

    p_styles = [(5, "#58a6ff", "p=5 (oscillates -> 0.20)"), (7, "#3fb950", "p=7 (-> 0.143)"), (17, "#f85149", "p=17 (L=1,2 = 0!)")]
    for p, col, _ in p_styles:
        th_pts = [map2(L, exact_curves[p][L - 1]) for L in range(1, 9)]
        d_th = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(th_pts))
        lines.append(f'<path d="{d_th}" fill="none" stroke="{col}" stroke-width="1.8" stroke-dasharray="4 2"/>')
        for L in range(1, 9):
            px, py_ = map2(L, lags[p][L][2])
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.6" fill="{col}" stroke="#0d1117" stroke-width="0.9"/>')

    lx, ly = gx + gw - 178, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="178" height="58" fill="#0d1117" fill-opacity="0.84" stroke="#30363d" rx="4"/>')
    for idx, (_, col, lab) in enumerate(p_styles):
        yy = ly + idx * 16
        lines.append(f'<circle cx="{lx+6}" cy="{yy-3}" r="3.4" fill="{col}"/>')
        lines.append(f'<text class="leg" x="{lx+16}" y="{yy}">{lab}</text>')

    # ---------- PANEL 3: Global Maximum Run-Up Double-Log Gumbel Law ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. Global Max Run-Up Gumbel Law (10&#8310;&#8594;10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">E[U_bulk] ~ 1.00&#183;ln(ln n) &#183; Var &#8594; &#960;&#178;/6, Skew &#8594; 1.14</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ux_min, ux_max = 1.5, 4.1
    uy_min, uy_max = 1.4, 4.1

    def map3(xval, yval):
        sx = gx + (xval - ux_min) / (ux_max - ux_min) * gw
        sy = gy + gh - (yval - uy_min) / (uy_max - uy_min) * gh
        return sx, sy

    for yv in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
        _, sy = map3(ux_min, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.1f}</text>')
    for xv in (2.0, 2.5, 3.0, 3.5, 4.0):
        sx, _ = map3(xv, uy_min)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv:.1f}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Double-Log Height ln(ln n)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Mean Max Run-Up E[U(n)]</text>')

    pts_b = [map3(math.log(r["ln_n"] - ln_cut), r["m_bulk"]) for r in runups]
    pts_f = [map3(math.log(r["ln_n"]), r["m_full"]) for r in runups]
    for pts, col in ((pts_b, "#3fb950"), (pts_f, "#58a6ff")):
        d_s = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_s}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for px, py_ in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.4" fill="{col}"/>')

    # Exact slope=1.0 reference line anchored at 10^24 bulk point
    x24 = math.log(runups[-1]["ln_n"] - ln_cut)
    y24 = runups[-1]["m_bulk"]
    r_p1 = map3(2.2, y24 + (2.2 - x24))
    r_p2 = map3(4.0, y24 + (4.0 - x24))
    lines.append(f'<line x1="{r_p1[0]:.1f}" y1="{r_p1[1]:.1f}" x2="{r_p2[0]:.1f}" y2="{r_p2[1]:.1f}" stroke="#f0f6fc" stroke-width="1.3" stroke-dasharray="4 3"/>')

    lx, ly = gx + gw - 166, gy + gh - 58
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="166" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#3fb950" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">E[U_bulk] (M=10^4)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#58a6ff" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">E[U_full] (M=1)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+29}" x2="{lx+14}" y2="{ly+29}" stroke="#f0f6fc" stroke-width="1.4" stroke-dasharray="4 2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+32}">Exact slope 1.00</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    prime_tot, shells, lags, runups = load_data()
    exact_curves = print_report(prime_tot, shells, lags, runups)
    build_svg(shells, lags, exact_curves, runups)


if __name__ == "__main__":
    main()

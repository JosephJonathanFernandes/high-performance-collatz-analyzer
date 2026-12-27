#!/usr/bin/env python3
"""Topic 25 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic25_spitzer_2adic_prime_raw.csv, computes exact zero-parameter
Spitzer constants and cyclic-subgroup (-3 in <2> mod p) selection probabilities,
prints verbatim summaries, and writes data/spitzer_2adic_prime_selection.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic25_spitzer_2adic_prime_raw.csv")
OUT_SVG = Path("data/spitzer_2adic_prime_selection.svg")


def exact_spitzer_constants(k_max=600):
    """Exact Spitzer series for Syracuse walk S_k = k ln 3 - (v_1+...+v_k) ln 2.

    P(S_k > 0) = P(V_k <= floor(k log2 3)) where V_k = sum_{i=1}^k Geom(1/2) on {1,2,...}.
    So P(V_k = r) = C(r-1, k-1) * 2^(-r) for r >= k.
    By Spitzer (1956):
      p_0 = P(tau_peak = 0) = exp(-sum_{k>=1} P(S_k > 0) / k)
      E[tau_peak] = E[N_+] = sum_{k>=1} P(S_k > 0)
    """
    log2_3 = math.log2(3.0)
    sum_p = 0.0
    sum_p_over_k = 0.0
    # Compute C(r-1, k-1) 2^{-r} cleanly in log space for exactness
    for k in range(1, k_max + 1):
        r_max = int(math.floor(k * log2_3))
        pk = 0.0
        for r in range(k, r_max + 1):
            lp = math.lgamma(r) - math.lgamma(k) - math.lgamma(r - k + 1) - r * math.log(2.0)
            pk += math.exp(lp)
        sum_p += pk
        sum_p_over_k += pk / k
    p0 = math.exp(-sum_p_over_k)
    return p0, sum_p


def prime_selection_theory(p):
    """Return (ord_2, e_p_or_None, p2_exact) for -3 == 2^e (mod p), 1 <= e <= ord_2."""
    target = (-3) % p
    cur = 1
    ord2 = 0
    e_p = None
    for k in range(1, p):
        cur = (cur * 2) % p
        if cur == target and e_p is None:
            e_p = k
        if cur == 1:
            ord2 = k
            break
    if e_p is None:
        return ord2, None, 0.0
    p2 = (2.0 ** (-e_p)) / (1.0 - 2.0 ** (-ord2))
    return ord2, e_p, p2


def load_data():
    spitzer = []
    tau_pmf = []
    vario = []
    primes = []
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "SPITZER":
                spitzer.append({
                    "exp10": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "overflows": int(float(row["v1"])),
                    "ln_n": float(row["v2"]),
                    "p_peak0": float(row["v3"]),
                    "mean_tau": float(row["v4"]),
                    "var_tau": float(row["v5"]),
                    "mean_above": float(row["v6"]),
                    "mean_ratio": float(row["v7"]),
                })
            elif sec == "TAU_PMF":
                tau_pmf.append((int(row["key2"]), float(row["v2"])))
            elif sec == "VARIOGRAM":
                vario.append({
                    "b": int(row["key1"]),
                    "pairs": int(row["key2"]),
                    "s2": float(row["v1"]),
                    "s1": float(row["v2"]),
                    "kurt": float(row["v3"]),
                    "p_eq": float(row["v4"]),
                    "p_merge": float(row["v5"]),
                    "var_K": float(row["v6"]),
                })
            elif sec == "PRIME_SEL":
                primes.append({
                    "p": int(row["key1"]),
                    "steps": int(row["key2"]),
                    "hit_p": int(float(row["v1"])),
                    "ret_1": int(float(row["v2"])),
                    "ret_2": int(float(row["v3"])),
                    "ret_3": int(float(row["v4"])),
                    "vp": [int(float(row[f"v{i}"])) for i in range(5, 9)],
                })
    return spitzer, tau_pmf, vario, primes


def print_report(spitzer, vario, primes):
    p0_ex, etau_ex = exact_spitzer_constants(600)
    print("=== TOPIC 25 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Exact Spitzer Peak-Time & No-Overshoot Identity (10^6..10^24) ---")
    print(f"Exact Spitzer (1956) constants (k_max=600):")
    print(f"  p_0 = P(tau_peak = 0) = {p0_ex:.8f}")
    print(f"  E[tau_peak] = E[N_+]  = {etau_ex:.8f}")
    tot_ovf = sum(s["overflows"] for s in spitzer)
    print(f"Total u128 overflows across 1,600,000 orbits: {tot_ovf}")
    for s in spitzer:
        z_p0 = (s["p_peak0"] - p0_ex) / math.sqrt(p0_ex * (1.0 - p0_ex) / s["samples"])
        se_tau = math.sqrt(s["var_tau"] / s["samples"])
        z_tau = (s["mean_tau"] - etau_ex) / se_tau
        print(
            f"  10^{s['exp10']:2d}: P(tau=0)={s['p_peak0']:.5f} (z={z_p0:+.2f}) | "
            f"E[tau]={s['mean_tau']:.4f} (z={z_tau:+.2f}) | "
            f"E[N+]={s['mean_above']:.4f} | E[tau/K]={s['mean_ratio']:.5f}"
        )
    # Pooled N >= 10^12 (1,000,000 orbits)
    hi = [s for s in spitzer if s["exp10"] >= 12]
    n_pool = sum(s["samples"] for s in hi)
    p0_pool = sum(s["p_peak0"] * s["samples"] for s in hi) / n_pool
    tau_pool = sum(s["mean_tau"] * s["samples"] for s in hi) / n_pool
    abv_pool = sum(s["mean_above"] * s["samples"] for s in hi) / n_pool
    z_p0_pool = (p0_pool - p0_ex) / math.sqrt(p0_ex * (1.0 - p0_ex) / n_pool)
    print(f"  Pooled N>=10^12 (n={n_pool:,}): P(tau=0)={p0_pool:.6f} (exact {p0_ex:.6f}, err={(p0_pool-p0_ex)/p0_ex*100:+.3f}%, z={z_p0_pool:+.2f})")
    print(f"  Pooled N>=10^12: E[tau_peak]={tau_pool:.5f}, E[N+]={abv_pool:.5f} (exact {etau_ex:.5f}, err={(tau_pool-etau_ex)/etau_ex*100:+.3f}%)")
    print()

    print("--- PILLAR 2: 2-Adic Ultrametric Variogram & Dual-Regime Coalescence (10^16) ---")
    for r in vario:
        ratio = r["s2"] / (2.0 * r["var_K"])
        print(
            f"  b={r['b']:2d}: S2(b)={r['s2']:7.1f} (S2/2Var={ratio:.4f}) "
            f"kurt={r['kurt']:+.3f} P(K1=K2)={100*r['p_eq']:5.2f}% P(bulk_merge)={100*r['p_merge']:5.2f}%"
        )
    print()

    print("--- PILLAR 3: Prime-Divisibility 2-Step Selection Rule (-3 in <2> mod p) ---")
    # Note: 300,000 orbits have ~25.447M bulk steps -> mean bulk length ~84.825 steps.
    # The last 2 steps of each bulk orbit cannot have a bulk step at j+2 -> boundary factor = 1 - 2/84.825 = 0.97642
    mean_k_bulk = primes[0]["steps"] / 300000.0
    edge_factor = 1.0 - 2.0 / mean_k_bulk
    print(f"Total bulk odd steps = {primes[0]['steps']:,} (mean bulk length = {mean_k_bulk:.3f}, 2-step edge factor = {edge_factor:.5f})")
    prime_summary = []
    for r in primes:
        p = r["p"]
        ord2, ep, p2_ex = prime_selection_theory(p)
        emp_p0 = r["hit_p"] / r["steps"]
        emp_p2_raw = r["ret_2"] / r["hit_p"]
        emp_p2_adj = emp_p2_raw / edge_factor
        # v_p Geom(1-1/p) TV distance across {0,1,2,>=3}
        th_vp = [1.0 - 1.0 / p, (1.0 / p) * (1.0 - 1.0 / p), (1.0 / p) ** 2 * (1.0 - 1.0 / p), (1.0 / p) ** 3]
        emp_vp = [c / r["steps"] for c in r["vp"]]
        tv_vp = 0.5 * sum(abs(a - b) for a, b in zip(emp_vp, th_vp))
        ep_str = f"2^{ep:2d}" if ep is not None else "FORB"
        print(
            f"  p={p:2d} (ord={ord2:2d}, -3={ep_str}): "
            f"P(p|n)={emp_p0:.5f} (1/p={1/p:.5f}) | ret1={r['ret_1']} | "
            f"P2_raw={emp_p2_raw:.6f} P2_adj={emp_p2_adj:.6f} vs exact={p2_ex:.6f} "
            f"(ret2={r['ret_2']:7,d}) | TV(v_p)={tv_vp:.6f}"
        )
        prime_summary.append((p, ord2, ep, p2_ex, emp_p2_adj, r["ret_1"], r["ret_2"], tv_vp))
    return p0_ex, etau_ex, prime_summary


def build_svg(spitzer, vario, p0_ex, etau_ex, prime_summary):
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
        '<text class="title" x="24" y="28">Topic 25: Spitzer Exact Peak-Time Identity (10&#8310;&#8594;10&#178;&#8308;), 2-Adic Coalescence Spike &amp; Prime 2-Step Selection Rule</text>',
        '<text class="sub" x="24" y="45">1.6M exact u128 orbits + 750k 2-adic pairs + 25.45M bulk odd steps across 9 odd primes (zero free parameters)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Spitzer Exact Identity E[tau_peak] == E[N_+] ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Spitzer Peak-Time Identity (10&#8310; &#8594; 10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">E[&#964;_peak] = E[N&#8330;] = {etau_ex:.3f} &amp; P(&#964;=0) = {p0_ex:.4f} (scale-invariant)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ex_min, ex_max = 5.0, 25.0
    ty_min, ty_max = 4.9, 5.7

    def map1(e10, val):
        sx = gx + (e10 - ex_min) / (ex_max - ex_min) * gw
        sy = gy + gh - (val - ty_min) / (ty_max - ty_min) * gh
        return sx, sy

    for yv in (5.0, 5.2, 5.4, 5.6):
        _, sy = map1(6, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.1f}</text>')
    for xv in (6, 10, 14, 18, 22):
        sx, _ = map1(xv, 5.0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">10^{xv}</text>')
    # Exact Spitzer horizontal line
    _, sy_ex = map1(6, etau_ex)
    lines.append(f'<line x1="{gx}" y1="{sy_ex:.1f}" x2="{gx+gw}" y2="{sy_ex:.1f}" stroke="#f0f6fc" stroke-width="1.5" stroke-dasharray="5 3"/>')

    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Starting Scale N</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Expected Odd Steps</text>')

    for key, col in (("mean_tau", "#58a6ff"), ("mean_above", "#3fb950")):
        pts = [map1(s["exp10"], s[key]) for s in spitzer]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for px, py_ in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.4" fill="{col}"/>')

    lx, ly = gx + gw - 170, gy + gh - 58
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="170" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#f0f6fc" stroke-width="1.5" stroke-dasharray="4 2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">Spitzer ({etau_ex:.3f})</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#58a6ff" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">Emp E[tau_peak]</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+29}" x2="{lx+14}" y2="{ly+29}" stroke="#3fb950" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+32}">Emp E[N_above]</text>')

    # ---------- PANEL 2: Dual-Regime 2-Adic Variogram & Bulk Coalescence ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Dual-Regime Coalescence vs. 2-Adic Coupling</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">b&#8804;32: Archimedean merge (40.5%); b&#8805;36: pure 2-adic prefix</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    bx_min, bx_max = 0.0, 50.0
    vy_min, vy_max = 0.0, 0.50

    def map2(bv, pv):
        sx = gx + (bv - bx_min) / (bx_max - bx_min) * gw
        sy = gy + gh - (pv - vy_min) / (vy_max - vy_min) * gh
        return sx, sy

    for yv in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
        _, sy = map2(0, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{int(100*yv)}%</text>')
    for xv in (0, 12, 24, 36, 48):
        sx, _ = map2(xv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Dyadic Separation b (n vs. n + 2^b)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Probability / Scaled Kurtosis</text>')

    for key, col, scale in (("p_eq", "#58a6ff", 1.0), ("p_merge", "#3fb950", 1.0), ("kurt", "#d29922", 0.18)):
        pts = [map2(r["b"], r[key] * scale) for r in vario]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for px, py_ in pts[::2]:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.1" fill="{col}"/>')

    lx, ly = gx + gw - 168, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="168" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#58a6ff" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">P(K(n)=K(n+2^b))</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#3fb950" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">P(bulk merge)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+29}" x2="{lx+14}" y2="{ly+29}" stroke="#d29922" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+32}">0.18 * Kurt(dK)</text>')

    # ---------- PANEL 3: Prime 2-Step Selection Rule (-3 in <2> mod p) ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. Prime 2-Step Selection Rule (-3 &#8712; &#10216;2&#10217; mod p)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Exact 0 hits for p=17,23,31; 53.3% surge for p=5</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    py_min, py_max = 0.0, 0.60

    def map3_y(val):
        return gy + gh - (val - py_min) / (py_max - py_min) * gh

    for yv in (0.0, 0.15, 0.30, 0.45, 0.60):
        sy = map3_y(yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{int(100*yv)}%</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Odd Prime p (25.45M bulk steps)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">P(p | n_&#123;j+2&#125; | p | n_j)</text>')

    n_p = len(prime_summary)
    slot = gw / n_p
    for idx, (p, ord2, ep, p2_ex, p2_emp, ret1, ret2, tv_vp) in enumerate(prime_summary):
        cx = gx + (idx + 0.5) * slot
        bw = slot * 0.34
        # Empirical bar
        h_emp = (p2_emp / py_max) * gh
        col_emp = "#58a6ff" if ep is not None else "#f85149"
        lines.append(f'<rect x="{cx - bw - 1:.1f}" y="{gy + gh - h_emp:.1f}" width="{bw:.1f}" height="{max(1.5, h_emp):.1f}" fill="{col_emp}"/>')
        # Exact theory bar
        h_th = (p2_ex / py_max) * gh
        lines.append(f'<rect x="{cx + 1:.1f}" y="{gy + gh - h_th:.1f}" width="{bw:.1f}" height="{max(1.5, h_th):.1f}" fill="#3fb950" fill-opacity="0.75"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">{p}</text>')
        if ep is None:
            lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh-5}" text-anchor="middle" fill="#f85149">0</text>')

    lx, ly = gx + gw - 166, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="166" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<rect x="{lx}" y="{ly-9}" width="12" height="9" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly}">Empirical P2_adj</text>')
    lines.append(f'<rect x="{lx}" y="{ly+7}" width="12" height="9" fill="#3fb950" fill-opacity="0.75"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly+16}">Exact 2^-e/(1-2^-o)</text>')
    lines.append(f'<rect x="{lx}" y="{ly+23}" width="12" height="9" fill="#f85149"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly+32}">Forbidden (0 hits)</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    spitzer, tau_pmf, vario, primes = load_data()
    p0_ex, etau_ex, prime_summary = print_report(spitzer, vario, primes)
    build_svg(spitzer, vario, p0_ex, etau_ex, prime_summary)


if __name__ == "__main__":
    main()

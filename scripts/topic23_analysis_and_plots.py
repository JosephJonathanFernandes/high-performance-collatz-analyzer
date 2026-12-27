#!/usr/bin/env python3
"""Topic 23 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic23_edgeworth_area_f2_raw.csv, prints verbatim statistical
summaries and asymptote fits, and writes data/edgeworth_area_f2_collatz.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic23_edgeworth_area_f2_raw.csv")
OUT_SVG = Path("data/edgeworth_area_f2_collatz.svg")


def ols_2param(xs, ys):
    """Fit y = a + b * x via OLS; returns (a, b, r2)."""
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
    theory = {}
    cumulants = []
    ks_rows = []
    area_rows = []
    area_hists = {6: [], 12: [], 24: []}
    f2_exact = []
    f2_alt = []

    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "THEORY":
                theory[row["key1"]] = tuple(float(row[f"v{i}"]) for i in range(1, 5))
            elif sec == "CUMULANTS":
                cumulants.append({
                    "exp10": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "overflows": int(float(row["v1"])),
                    "ln_n": float(row["v2"]),
                    "mean_K": float(row["v3"]),
                    "k2": float(row["v4"]),
                    "k3": float(row["v5"]),
                    "k4": float(row["v6"]),
                    "skew": float(row["v7"]),
                    "kurt": float(row["v8"]),
                })
            elif sec == "KS_EDGEWORTH":
                ks_rows.append({
                    "exp10": int(row["key1"]),
                    "ln_n": float(row["v1"]),
                    "ks_gauss": float(row["v2"]),
                    "ks_edge1_geom": float(row["v3"]),
                    "ks_edge2_geom": float(row["v4"]),
                    "ks_edge1_ig": float(row["v5"]),
                    "ks_edge1_emp": float(row["v6"]),
                })
            elif sec == "AREA":
                area_rows.append({
                    "exp10": int(row["key1"]),
                    "ln_n": float(row["v1"]),
                    "ln_bulk": float(row["v2"]),
                    "mean_full": float(row["v3"]),
                    "var_full": float(row["v4"]),
                    "skew_full": float(row["v5"]),
                    "mean_bulk": float(row["v6"]),
                    "var_bulk": float(row["v7"]),
                    "mean_phi": float(row["v8"]),
                    "var_phi": float(row["v9"]),
                })
            elif sec == "AREA_HIST":
                area_hists[int(row["key1"])].append((float(row["v1"]), float(row["v3"])))
            elif sec == "F2_EXACT":
                f2_exact.append({
                    "deg": int(row["key1"]),
                    "count": int(row["key2"]),
                    "nonterm": int(float(row["v1"])),
                    "f2_mean": float(row["v2"]),
                    "f2_var": float(row["v3"]),
                    "f2_max": int(float(row["v4"])),
                    "f2_max_poly": int(float(row["v5"])),
                    "int_mean": float(row["v6"]),
                    "int_var": float(row["v7"]),
                    "int_max": int(float(row["v8"])),
                    "int_max_n": int(float(row["v9"])),
                })
            elif sec == "F2_ALT":
                f2_alt.append({
                    "map": row["key1"],
                    "deg": int(row["key2"]),
                    "count": int(float(row["v1"])),
                    "hit1": int(float(row["v2"])),
                    "cycles": int(float(row["v3"])),
                    "escaped": int(float(row["v4"])),
                    "max_cyc": int(float(row["v5"])),
                })
    return theory, cumulants, ks_rows, area_rows, area_hists, f2_exact, f2_alt


def print_report(theory, cumulants, ks_rows, area_rows, f2_exact, f2_alt):
    g1, g2, g3, g4 = theory["GEOM"]
    i1, i2, i3, i4 = theory["IG"]
    l2 = math.log(2.0)
    mu_abs = math.log(4.0 / 3.0)
    bridge_const = (2.0 * l2 * l2) / (12.0 * mu_abs)

    print("=== TOPIC 23 VERBATIM ANALYSIS ===")
    print(f"Exact Geom-Step slopes: c1={g1:.6f}, c2={g2:.6f}, c3={g3:.4f}, c4={g4:.2f}")
    print(f"Exact IG        slopes: c1={i1:.6f}, c2={i2:.6f}, c3={i3:.4f}, c4={i4:.2f}")
    print(f"Exact Brownian-Bridge Area constant: sigma^2/(12|mu|) = {bridge_const:.8f}")
    print()

    print("--- PILLAR 1: 4th-Order Cumulants & Edgeworth-Berry-Esseen (10^6..10^24) ---")
    total_ovf = sum(r["overflows"] for r in cumulants)
    print(f"Total u128 overflows across 1,600,000 orbits: {total_ovf}")
    for c, k in zip(cumulants, ks_rows):
        ln_n = c["ln_n"]
        ratio_g_e1 = k["ks_gauss"] / k["ks_edge1_geom"]
        ratio_ig_g = k["ks_edge1_ig"] / k["ks_edge1_geom"]
        print(
            f"10^{c['exp10']:2d} (ln n={ln_n:5.2f}): "
            f"k2/ln={c['k2']/ln_n:6.2f} k3/ln={c['k3']/ln_n:7.1f} k4/ln={c['k4']/ln_n:8.1f} | "
            f"KS_G={k['ks_gauss']:.5f} KS_E1(Geom)={k['ks_edge1_geom']:.5f} "
            f"KS_E2(Geom)={k['ks_edge2_geom']:.5f} KS_E1(IG)={k['ks_edge1_ig']:.5f} "
            f"(G/E1={ratio_g_e1:.2f}x, IG/Geom={ratio_ig_g:.2f}x)"
        )

    # Fit 1/ln n asymptotes for k3/ln n and k4/ln n on N >= 10^10
    sub_c = [c for c in cumulants if c["exp10"] >= 10]
    a_k3, b_k3, r2_k3 = ols_2param([1.0 / c["ln_n"] for c in sub_c], [c["k3"] / c["ln_n"] for c in sub_c])
    a_k4, b_k4, r2_k4 = ols_2param([1.0 / c["ln_n"] for c in sub_c], [c["k4"] / c["ln_n"] for c in sub_c])
    print(f"1/ln n asymptote (N>=10^10): k3/ln n -> {a_k3:.1f} (Geom {g3:.1f}, IG {i3:.1f}; R^2={r2_k3:.5f})")
    print(f"1/ln n asymptote (N>=10^10): k4/ln n -> {a_k4:.1f} (Geom {g4:.1f}, IG {i4:.1f}; R^2={r2_k4:.5f})")

    # Fit log-log Berry-Esseen slope for KS_edge1_geom vs ln n on N >= 10^8
    sub_k = [k for k in ks_rows if k["exp10"] >= 8]
    _, slope_g, r2_g = ols_2param([math.log(k["ln_n"]) for k in sub_k], [math.log(k["ks_gauss"]) for k in sub_k])
    _, slope_e1, r2_e1 = ols_2param([math.log(k["ln_n"]) for k in sub_k], [math.log(k["ks_edge1_geom"]) for k in sub_k])
    print(f"Log-log decay vs ln n (N>=10^8): KS_Gauss slope={slope_g:.3f} (R^2={r2_g:.4f}), KS_Edge1(Geom) slope={slope_e1:.3f} (R^2={r2_e1:.4f})")
    print()

    print("--- PILLAR 2: Brownian-Bridge Trajectory Area Law (10^6..10^24) ---")
    for a in area_rows:
        print(
            f"10^{a['exp10']:2d}: E[A_full]={a['mean_full']:.6f} E[A_bulk]={a['mean_bulk']:.6f} | "
            f"Var(A_full)*ln n={a['var_full']*a['ln_n']:.6f} "
            f"Var(A_bulk)*ln_b={a['var_bulk']*a['ln_bulk']:.6f} | "
            f"E[Phi+]={a['mean_phi']:.6f} (x ln n={a['mean_phi']*a['ln_n']:.4f})"
        )
    sub_a = [a for a in area_rows if a["exp10"] >= 10]
    a_mean, b_mean, r2_mean = ols_2param([1.0 / a["ln_n"] for a in sub_a], [a["mean_full"] for a in sub_a])
    a_var, b_var, r2_var = ols_2param([1.0 / a["ln_n"] for a in sub_a], [a["var_full"] * a["ln_n"] for a in sub_a])
    a_vbulk, b_vbulk, r2_vbulk = ols_2param([1.0 / a["ln_bulk"] for a in sub_a], [a["var_bulk"] * a["ln_bulk"] for a in sub_a])
    a_phi, b_phi, r2_phi = ols_2param([1.0 / a["ln_n"] for a in sub_a], [a["mean_phi"] * a["ln_n"] for a in sub_a])
    print(f"1/ln n asymptote (N>=10^10): E[A_full] -> {a_mean:.6f} (exact 0.500000, R^2={r2_mean:.6f})")
    print(f"1/ln n asymptote (N>=10^10): Var(A_full)*ln n -> {a_var:.6f} (exact {bridge_const:.6f}, err={(a_var-bridge_const)/bridge_const*100:+.2f}%, R^2={r2_var:.5f})")
    print(f"1/ln b asymptote (N>=10^10): Var(A_bulk)*ln b -> {a_vbulk:.6f} (exact {bridge_const:.6f}, err={(a_vbulk-bridge_const)/bridge_const*100:+.2f}%, R^2={r2_vbulk:.5f})")
    print(f"1/ln n asymptote (N>=10^10): E[Phi+]*ln n -> {a_phi:.4f} (R^2={r2_phi:.5f})")
    print()

    print("--- PILLAR 3: Exhaustive Carry-Free F2[x] vs Integer 3n+1 (d=1..20) ---")
    tot_odd = sum(r["count"] for r in f2_exact)
    tot_nonterm = sum(r["nonterm"] for r in f2_exact)
    print(f"Total odd polynomials scanned (d=1..20): {tot_odd:,} (total non-zero: {2*tot_odd+1:,}), non-terminating: {tot_nonterm}")
    for r in f2_exact:
        if r["deg"] in (4, 8, 12, 16, 18, 19, 20):
            print(
                f"d={r['deg']:2d} (N={r['count']:6d}): "
                f"F2 E[K]={r['f2_mean']:7.4f} Var={r['f2_var']:7.4f} Max={r['f2_max']:2d} | "
                f"Int E[K]={r['int_mean']:7.4f} Var={r['int_var']:8.4f} Max={r['int_max']:3d} "
                f"(Var ratio={r['int_var']/r['f2_var']:.2f}x)"
            )
    sub_f = [r for r in f2_exact if r["deg"] >= 12]
    _, sl_f2_m, r2_f2_m = ols_2param([r["deg"] for r in sub_f], [r["f2_mean"] for r in sub_f])
    _, sl_f2_v, r2_f2_v = ols_2param([r["deg"] for r in sub_f], [r["f2_var"] for r in sub_f])
    _, sl_int_m, r2_int_m = ols_2param([r["deg"] for r in sub_f], [r["int_mean"] for r in sub_f])
    _, sl_int_v, r2_int_v = ols_2param([r["deg"] for r in sub_f], [r["int_var"] for r in sub_f])
    print(f"Slopes (d=12..20): F2 E[K]/d={sl_f2_m:.5f} (exact 1.00000, R^2={r2_f2_m:.7f}), Var/d={sl_f2_v:.5f} (Geom 2.00000, R^2={r2_f2_v:.6f})")
    print(f"Slopes (d=12..20): Int E[K]/d={sl_int_m:.5f} (exact 2.40942, R^2={r2_int_m:.6f}), Var/d={sl_int_v:.5f} (exact 27.9748, R^2={r2_int_v:.6f})")
    print()
    print("--- Critical F2[x] Degree-2 Multipliers (Frobenius-Square Invariance) ---")
    for r in f2_alt:
        frob_pred = 1 << (r["deg"] // 2 - 1)
        exact_tag = "EXACT 2^(d/2-1)" if (r["map"] == "F2_x2_plus_1" and r["hit1"] == frob_pred) else ""
        print(
            f"{r['map']:20s} d={r['deg']:2d} (N={r['count']:4d}): "
            f"hit1={r['hit1']:4d} cycles={r['cycles']:4d} ({100*r['cycles']/r['count']:5.1f}%) "
            f"esc={r['escaped']:4d} max_cyc={r['max_cyc']:3d} {exact_tag}"
        )


def build_svg(theory, cumulants, ks_rows, area_rows, area_hists, f2_exact):
    W, H = 1280, 460
    l2 = math.log(2.0)
    mu_abs = math.log(4.0 / 3.0)
    bridge_const = (2.0 * l2 * l2) / (12.0 * mu_abs)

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
        '<text class="title" x="24" y="28">Topic 23: Edgeworth&#8211;Berry&#8211;Esseen Convergence (10&#8310;&#8594;10&#178;&#8308;), Brownian-Bridge Area Law &amp; Carry-Free F&#8322;[x] Collatz</text>',
        '<text class="sub" x="24" y="45">1.6M exact u128 orbits (0 overflows) + 1,048,575 exhaustive F&#8322;[x] odd polynomials (d &#8804; 20) &#183; zero free parameters</text>',
    ]

    # Panel coordinates
    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: KS Distance vs ln n (Edgeworth Collapse) ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Edgeworth Collapse of Stopping-Time KS Error</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Geom-Step Edgeworth beats Gaussian 3.71&#215; &amp; IG 1.83&#215; at 10&#178;&#8308;</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ln_min, ln_max = 12.0, 58.0
    y_min_l, y_max_l = math.log10(0.006), math.log10(0.10)

    def map1(ln_v, ks_v):
        sx = gx + (ln_v - ln_min) / (ln_max - ln_min) * gw
        sy = gy + gh - (math.log10(ks_v) - y_min_l) / (y_max_l - y_min_l) * gh
        return sx, sy

    for yv in (0.01, 0.02, 0.05, 0.08):
        _, sy = map1(ln_min, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.2f}</text>')
    for xv in (15, 25, 35, 45, 55):
        sx, _ = map1(xv, 0.01)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Mean log-height ln(n)</text>')
    lines.append(f'<text class="lbl" x="{x0+15}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+15} {gy+gh/2:.1f})">KS Distance D_KS (log scale)</text>')

    series1 = [
        ("ks_gauss", "#f85149", "Gaussian Phi(z)"),
        ("ks_edge1_ig", "#d29922", "Edgeworth-1 (IG)"),
        ("ks_edge1_geom", "#58a6ff", "Edgeworth-1 (Geom)"),
        ("ks_edge1_emp", "#3fb950", "Edgeworth-1 (Emp)"),
    ]
    for key, col, _ in series1:
        pts = [map1(k["ln_n"], k[key]) for k in ks_rows]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for px, py_ in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.2" fill="{col}"/>')

    # Legend Panel 1 (bottom-left inside plot, clear of curves)
    lx, ly = gx + 10, gy + gh - 74
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="160" height="72" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    for idx, (_, col, lab) in enumerate(series1):
        yy = ly + idx * 16
        lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+16}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(f'<text class="leg" x="{lx+22}" y="{yy}">{lab}</text>')

    # ---------- PANEL 2: Brownian-Bridge Trajectory Area Law ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Brownian-Bridge Trajectory Area Law</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Var(A)&#183;ln n &#8594; &#963;&#178;/(12|&#956;|) = 0.27835 (zero params)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    # Plot normalized area density histograms for 10^6, 10^12, 10^24
    ax_min, ax_max = 0.25, 0.95
    ay_min, ay_max = 0.0, 6.5

    def map2(av, dv):
        sx = gx + (av - ax_min) / (ax_max - ax_min) * gw
        sy = gy + gh - (dv - ay_min) / (ay_max - ay_min) * gh
        return sx, sy

    for yv in (0, 2, 4, 6):
        _, sy = map2(ax_min, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv}</text>')
    for xv in (0.3, 0.5, 0.7, 0.9):
        sx, _ = map2(xv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv:.1f}</text>')
    # Vertical asymptote A = 0.500
    sx5, _ = map2(0.5, 0)
    lines.append(f'<line x1="{sx5:.1f}" y1="{gy}" x2="{sx5:.1f}" y2="{gy+gh}" stroke="#e6edf3" stroke-width="1.2" stroke-dasharray="4 3"/>')
    lines.append(f'<text class="tick" x="{sx5+4:.1f}" y="{gy+14}" fill="#e6edf3">A = 1/2</text>')

    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Normalized log-area A(n)</text>')
    lines.append(f'<text class="lbl" x="{x0+15}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+15} {gy+gh/2:.1f})">Probability Density</text>')

    hist_cfg = [
        (6, "#d29922", "10^6  (Var*ln=0.162)"),
        (12, "#58a6ff", "10^12 (Var*ln=0.229)"),
        (24, "#3fb950", "10^24 (Var*ln=0.251)"),
    ]
    for exp10, col, _ in hist_cfg:
        pts = [map2(m, d) for m, d in area_hists[exp10] if ax_min <= m <= ax_max]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')

    # Theoretical Gaussian curve at 10^24 with mean=0.5296 and sigma^2 = bridge_const / 55.649
    sd_th = math.sqrt(bridge_const / 55.64887)
    mu_24 = area_rows[-1]["mean_full"]
    gpts = []
    for i in range(120):
        av = ax_min + (ax_max - ax_min) * i / 119.0
        dv = math.exp(-0.5 * ((av - mu_24) / sd_th) ** 2) / (sd_th * math.sqrt(2.0 * math.pi))
        if dv <= ay_max:
            gpts.append(map2(av, dv))
    d_th = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(gpts))
    lines.append(f'<path d="{d_th}" fill="none" stroke="#f0f6fc" stroke-width="1.3" stroke-dasharray="3 3"/>')

    lx, ly = gx + gw - 166, gy + 16
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="166" height="72" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    for idx, (_, col, lab) in enumerate(hist_cfg):
        yy = ly + idx * 16
        lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(f'<text class="leg" x="{lx+20}" y="{yy}">{lab}</text>')
    yy = ly + 3 * 16
    lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="#f0f6fc" stroke-width="1.4" stroke-dasharray="3 2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{yy}">Bridge th. (0.278)</text>')

    # ---------- PANEL 3: Exhaustive Carry-Free F2[x] vs Integer 3n+1 ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. Carry-Free F&#8322;[x] vs. Integer 3n+1 (d &#8804; 20)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Carries inflate E[K] by 2.41&#215; &amp; Var(K) by 18.5&#215; (d=20)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    dx_min, dx_max = 1.0, 20.5
    vy_min, vy_max = 0.0, 580.0

    def map3(dv, vv):
        sx = gx + (dv - dx_min) / (dx_max - dx_min) * gw
        sy = gy + gh - (vv - vy_min) / (vy_max - vy_min) * gh
        return sx, sy

    for yv in (0, 150, 300, 450, 550):
        _, sy = map3(dx_min, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv}</text>')
    for xv in (4, 8, 12, 16, 20):
        sx, _ = map3(xv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Exact bit-length / degree d</text>')
    lines.append(f'<text class="lbl" x="{x0+15}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+15} {gy+gh/2:.1f})">Stopping-Time Stat (steps / var)</text>')

    s3 = [
        ("int_var", "#f85149", "Int 3n+1 Var(K) (535.8)"),
        ("int_max", "#d29922", "Int 3n+1 Max(K) (207)"),
        ("int_mean", "#a371f7", "Int 3n+1 E[K]   (50.9)"),
        ("f2_max", "#58a6ff", "F2[x] Max(K)    (51)"),
        ("f2_var", "#3fb950", "F2[x] Var(K)    (28.9)"),
    ]
    for key, col, _ in s3:
        pts = [map3(r["deg"], r[key]) for r in f2_exact]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for px, py_ in pts[::2]:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="2.6" fill="{col}"/>')

    lx, ly = gx + 10, gy + 16
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="184" height="88" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    for idx, (_, col, lab) in enumerate(s3):
        yy = ly + idx * 16
        lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(f'<text class="leg" x="{lx+20}" y="{yy}">{lab}</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    theory, cumulants, ks_rows, area_rows, area_hists, f2_exact, f2_alt = load_data()
    print_report(theory, cumulants, ks_rows, area_rows, f2_exact, f2_alt)
    build_svg(theory, cumulants, ks_rows, area_rows, area_hists, f2_exact)


if __name__ == "__main__":
    main()

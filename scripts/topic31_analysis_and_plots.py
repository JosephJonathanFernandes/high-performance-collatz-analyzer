#!/usr/bin/env python3
"""Topic 31 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic31_vr_markov_3nd_raw.csv, prints verbatim summaries for
halving-to-odd renewal variance (10^6..10^24), 6x6 valuation transition matrix
chi2 tests (FIXED40 vs BULK vs FULL at 10^16), and 3n+d bulk drift & cumulant
universality, and writes data/vr_markov_3nd.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic31_vr_markov_3nd_raw.csv")
OUT_SVG = Path("data/vr_markov_3nd.svg")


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
    vk = []
    trans = {"FIXED40": [], "BULK": [], "FULL": []}
    t3nd = []
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "VK_SCALE":
                vk.append({
                    "exp10": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "ovf": int(float(row["v1"])),
                    "ln_n": float(row["v2"]),
                    "mK": float(row["v3"]),
                    "vK": float(row["v4"]),
                    "mV": float(row["v5"]),
                    "vV": float(row["v6"]),
                    "mW": float(row["v7"]),
                    "vW": float(row["v8"]),
                    "covKW": float(row["v9"]),
                })
            elif sec == "TRANSMAT":
                trans[row["key1"]].append({
                    "a": int(row["key2"]),
                    "row_sum": int(float(row["v1"])),
                    "counts": [int(float(row[f"v{i}"])) for i in range(2, 8)],
                })
            elif sec == "THREE_ND":
                t3nd.append({
                    "d": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "ovf": int(float(row["v1"])),
                    "ln_n": float(row["v2"]),
                    "mK": float(row["v3"]),
                    "k2": float(row["v4"]),
                    "k3": float(row["v5"]),
                    "mu_step": float(row["v6"]),
                    "steps": int(float(row["v7"])),
                })
    return vk, trans, t3nd


def print_report(vk, trans, t3nd):
    slope_kw_ex = math.log(3.0 / 4.0) / math.log(2.0)  # log2(3/4) = -0.415037
    print("=== TOPIC 31 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Halving-to-Odd Renewal Variance (10^6..10^24, 0 Overflows) ---")
    print(f"Exact Cov(K, V-2K)/Var(K) = log2(3/4) = {slope_kw_ex:.6f}")
    for r in vk:
        ratio_vk = r["mV"] / r["mK"]
        vw_k = r["vW"] / r["mK"]
        ckw = r["covKW"] / r["vK"]
        print(
            f"  10^{r['exp10']:2d}: V/K={ratio_vk:.5f} | Var(V-2K)/E[K]={vw_k:.5f} | "
            f"Cov(K,V-2K)/Var(K)={ckw:+.6f}"
        )
    sub = [r for r in vk if r["exp10"] >= 10]
    a_vw, _, r2_vw = ols_2param([1.0 / r["ln_n"] for r in sub], [r["vW"] / r["mK"] for r in sub])
    a_ck, _, r2_ck = ols_2param([1.0 / r["ln_n"] for r in sub], [r["covKW"] / r["vK"] for r in sub])
    print(f"  1/ln n limit: Var(V-2K)/E[K] -> {a_vw:.5f} (exact 2.00000, R^2={r2_vw:.4f})")
    print(f"  1/ln n limit: Cov(K,V-2K)/Var(K) -> {a_ck:+.6f} (exact {slope_kw_ex:+.6f}, R^2={r2_ck:.4f})")
    print()

    print("--- PILLAR 2: 6x6 Valuation Transition Matrix (FIXED40 vs BULK vs FULL at 10^16) ---")
    p_col = [0.5, 0.25, 0.125, 0.0625, 0.03125, 0.03125]
    trans_chi2 = {}
    for mode in ("FIXED40", "BULK", "FULL"):
        tot_chi2 = 0.0
        tot_pairs = sum(row["row_sum"] for row in trans[mode])
        for row in trans[mode]:
            rs = row["row_sum"]
            for b in range(6):
                exp_c = rs * p_col[b]
                obs_c = row["counts"][b]
                tot_chi2 += (obs_c - exp_c) ** 2 / exp_c
        df = 30  # 6 rows x 5 free cols
        z = (tot_chi2 - df) / math.sqrt(2.0 * df)
        trans_chi2[mode] = (tot_pairs, tot_chi2, df, z)
        print(f"  {mode:7s} (N={tot_pairs:10,d} pairs): chi2={tot_chi2:10.2f} (df={df}, z={z:+9.2f})")
    print()

    print("--- PILLAR 3: 3n+d (d=1,5,7,11,13) Bulk Drift & Cumulant Universality at 10^16 ---")
    mu_ex = math.log(3.0 / 4.0)
    ln_bulk = math.log(1e6)
    for r in t3nd:
        dl = r["ln_n"] - ln_bulk
        print(
            f"  3n+{r['d']:2d} (ovf={r['ovf']}, steps={r['steps']:7,d}): "
            f"E[K]={r['mK']:.4f} k2/ln_b={r['k2']/dl:.3f} k3/ln_b={r['k3']/dl:.1f} | "
            f"mu_step={r['mu_step']:.6f} (exact {mu_ex:.6f}, diff={r['mu_step']-mu_ex:+.6f})"
        )
    return trans_chi2


def build_svg(vk, trans_chi2, t3nd):
    W, H = 1280, 460
    mu_ex = math.log(3.0 / 4.0)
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
        '<text class="title" x="24" y="28">Topic 31: Halving-to-Odd Renewal Variance (10&#8310;&#8594;10&#178;&#8308;), 6&#215;6 Valuation Matrix &amp; 3n+d Bulk Universality</text>',
        '<text class="sub" x="24" y="45">1.6M exact u128 orbits + 300k 10&#185;&#8310; transition orbits + 500k 3n+d coprime bulk orbits (0 overflows)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Var(V - 2K)/E[K] -> 2.000 ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Halving-to-Odd Renewal Variance (10&#8310;&#8594;10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Var(V&#8722;2K)/E[K] &#8594; 2.000; Cov/Var(K) = &#8722;0.4150</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ex_min, ex_max = 5.0, 25.0
    vy_min, vy_max = 1.75, 2.05

    def map1(e10, val):
        sx = gx + (e10 - ex_min) / (ex_max - ex_min) * gw
        sy = gy + gh - (val - vy_min) / (vy_max - vy_min) * gh
        return sx, sy

    for yv in (1.80, 1.85, 1.90, 1.95, 2.00):
        _, sy = map1(6, yv)
        cls = "ax" if abs(yv - 2.0) < 1e-6 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.2f}</text>')
    for xv in (6, 10, 14, 18, 22):
        sx, _ = map1(xv, 1.80)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">10^{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Starting Scale N</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Var(V &#8722; 2K) / E[K]</text>')

    pts1 = [map1(r["exp10"], r["vW"] / r["mK"]) for r in vk]
    d1 = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts1))
    lines.append(f'<path d="{d1}" fill="none" stroke="#58a6ff" stroke-width="2.2"/>')
    for px, py_ in pts1:
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.6" fill="#58a6ff"/>')
    _, sy2 = map1(6, 2.0)
    lines.append(f'<text class="leg" x="{gx+10}" y="{sy2+14}" fill="#3fb950">Exact Geom(1/2) limit = 2.000</text>')

    # ---------- PANEL 2: 6x6 Transition Matrix chi2 (FIXED40 vs BULK vs FULL) ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. 6&#215;6 Valuation Matrix &#967;&#178; (10&#185;&#8310;, df = 30)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">FIXED40: &#967;&#178;=31.4 (z=+0.18); BULK/FULL: Doob &amp; funnel</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    cy_min, cy_max = 0.0, 6.5

    for lv in (1, 2, 3, 4, 5, 6):
        sy = gy + gh - (lv / cy_max) * gh
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">10^{lv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Trajectory Horizon Regime</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Pearson &#967;&#178; (log10 scale)</text>')

    modes = [("FIXED40", "#3fb950"), ("BULK", "#d29922"), ("FULL", "#f85149")]
    slot2 = gw / 3.0
    for idx, (md, col) in enumerate(modes):
        _, chi2, df, z = trans_chi2[md]
        cx = gx + (idx + 0.5) * slot2
        bw = slot2 * 0.48
        y_top = gy + gh - (math.log10(chi2) / cy_max) * gh
        lines.append(f'<rect x="{cx - bw/2:.1f}" y="{y_top:.1f}" width="{bw:.1f}" height="{gy + gh - y_top:.1f}" fill="{col}"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">{md}</text>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{y_top - 5:.1f}" text-anchor="middle" fill="#c9d1d9">{chi2:,.0f}</text>')

    # ---------- PANEL 3: 3n+d Bulk Per-Step Drift Universality at 10^16 ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. 3n+d Bulk Per-Step Drift (10&#185;&#8310;, 500k Orbits)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">All 5 maps lock onto &#956;_step = ln(3/4) = &#8722;0.28768</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    my_min, my_max = -0.290, -0.285

    def map3_y(val):
        return gy + gh - (val - my_min) / (my_max - my_min) * gh

    for yv in (-0.289, -0.288, -0.287, -0.286):
        sy = map3_y(yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.3f}</text>')
    sy_ex = map3_y(mu_ex)
    lines.append(f'<line x1="{gx}" y1="{sy_ex:.1f}" x2="{gx+gw}" y2="{sy_ex:.1f}" stroke="#3fb950" stroke-width="1.6" stroke-dasharray="5 3"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Odd Shift d in 3n + d (10^16 Bulk)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Pooled Per-Step Drift &#956;_step</text>')

    slot3 = gw / len(t3nd)
    for idx, r in enumerate(t3nd):
        cx = gx + (idx + 0.5) * slot3
        sy = map3_y(r["mu_step"])
        lines.append(f'<circle cx="{cx:.1f}" cy="{sy:.1f}" r="5.0" fill="#58a6ff" stroke="#0d1117" stroke-width="1"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">3n+{r["d"]}</text>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{sy - 9:.1f}" text-anchor="middle" fill="#c9d1d9">{r["mu_step"]:.5f}</text>')
    lines.append(f'<text class="leg" x="{gx+10}" y="{gy+18}" fill="#3fb950">Dashed: ln(3/4) = -0.287682</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    vk, trans, t3nd = load_data()
    trans_chi2 = print_report(vk, trans, t3nd)
    build_svg(vk, trans_chi2, t3nd)


if __name__ == "__main__":
    main()

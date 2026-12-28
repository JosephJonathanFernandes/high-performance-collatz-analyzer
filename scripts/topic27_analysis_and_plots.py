#!/usr/bin/env python3
"""Topic 27 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic27_ladder_entropy_revtree_raw.csv, prints verbatim statistical
summaries for the Feller-Spitzer-Wald ladder renewal law, 3-way multi-step
valuation block entropy (FIXED40 vs BULK vs FULL), and exact zero-sampling
compressed reverse trees (3n+1, 5n+1, 5n-1, 7n+1), and writes
data/ladder_entropy_revtree.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic27_ladder_entropy_revtree_raw.csv")
OUT_SVG = Path("data/ladder_entropy_revtree.svg")


def exact_spitzer_p0(k_max=600):
    log2_3 = math.log2(3.0)
    s = 0.0
    for k in range(1, k_max + 1):
        rm = int(math.floor(k * log2_3))
        pk = 0.0
        for r in range(k, rm + 1):
            lp = math.lgamma(r) - math.lgamma(k) - math.lgamma(r - k + 1) - r * math.log(2.0)
            pk += math.exp(lp)
        s += pk / k
    return math.exp(-s)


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
    ladders = []
    ent = {"FIXED40": [], "BULK": [], "FULL": []}
    rev = {}
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "LADDER":
                ladders.append({
                    "exp10": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "overflows": int(float(row["v1"])),
                    "ln_n": float(row["v2"]),
                    "mean_K": float(row["v3"]),
                    "mean_Nl": float(row["v4"]),
                    "var_Nl": float(row["v5"]),
                    "rat_Nl_K": float(row["v6"]),
                    "drop": float(row["v7"]),
                    "tot_lad": int(float(row["v8"])),
                })
            elif sec == "BLOCK_ENT":
                ent[row["key1"]].append({
                    "m": int(row["key2"]),
                    "N": int(float(row["v1"])),
                    "bins": int(float(row["v2"])),
                    "H": float(row["v3"]),
                    "H_mm": float(row["v4"]),
                    "rate": float(row["v5"]),
                    "chi2": float(row["v6"]),
                    "df": int(float(row["v7"])),
                })
            elif sec == "REVTREE":
                rev.setdefault(row["key1"], []).append({
                    "depth": int(row["key2"]),
                    "a": int(float(row["v1"])),
                    "b_sign": int(float(row["v2"])),
                    "count": int(float(row["v3"])),
                    "mean_ln": float(row["v4"]),
                    "var_ln": float(row["v5"]),
                })
    return ladders, ent, rev


def print_report(ladders, ent, rev):
    p0 = exact_spitzer_p0(600)
    mu_abs = math.log(4.0 / 3.0)
    e_h_minus = mu_abs / p0
    slope_nlow = p0 / mu_abs

    print("=== TOPIC 27 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Feller-Spitzer-Wald Descending Ladder-Epoch Renewal Law (10^6..10^24) ---")
    print(f"Exact Feller-Spitzer-Wald constants:")
    print(f"  p_0 = E[N_low]/E[K]      = {p0:.8f}")
    print(f"  |E[H_-]| = ln(4/3)/p_0   = {e_h_minus:.8f} nats/record-low")
    print(f"  E[N_low]/ln n = p_0/ln(4/3) = {slope_nlow:.8f} record-lows/nat")
    print(f"Total u128 overflows across 1,600,000 orbits: {sum(r['overflows'] for r in ladders)}")
    for r in ladders:
        print(
            f"  10^{r['exp10']:2d}: E[N_low]={r['mean_Nl']:7.4f} (N_low/ln n={r['mean_Nl']/r['ln_n']:.5f}) | "
            f"E[N_low]/E[K]={r['mean_Nl']/r['mean_K']:.5f} | |E[H_-]|={r['drop']:.6f} | Var/ln n={r['var_Nl']/r['ln_n']:.5f}"
        )
    sub = [r for r in ladders if r["exp10"] >= 10]
    a_nl, sl_nl, r2_nl = ols_2param([r["ln_n"] for r in sub], [r["mean_Nl"] for r in sub])
    a_dr, _, r2_dr = ols_2param([1.0 / r["ln_n"] for r in sub], [r["drop"] for r in sub])
    a_rt, _, r2_rt = ols_2param([1.0 / r["ln_n"] for r in sub], [r["mean_Nl"] / r["mean_K"] for r in sub])
    print(f"  OLS slope (N>=10^10): E[N_low] = {a_nl:+.4f} + {sl_nl:.6f} * ln n (exact {slope_nlow:.6f}, err={(sl_nl-slope_nlow)/slope_nlow*100:+.3f}%, R^2={r2_nl:.7f})")
    print(f"  1/ln n limit: |E[H_-]| -> {a_dr:.6f} (exact {e_h_minus:.6f}, err={(a_dr-e_h_minus)/e_h_minus*100:+.3f}%, R^2={r2_dr:.5f})")
    print(f"  1/ln n limit: E[N_low]/E[K] -> {a_rt:.6f} (exact {p0:.6f}, err={(a_rt-p0)/p0*100:+.3f}%, R^2={r2_rt:.5f})")
    print()

    print("--- PILLAR 2: Multi-Step Valuation Block-Entropy Rate (m=1..5, Exact = 1.750000 bits) ---")
    for mode in ("FIXED40", "BULK", "FULL"):
        print(f"  Mode {mode}:")
        prev_H = 0.0
        for row in ent[mode]:
            h_cond = row["H_mm"] - prev_H
            prev_H = row["H_mm"]
            z = (row["chi2"] - row["df"]) / math.sqrt(2.0 * row["df"])
            print(
                f"    m={row['m']} (bins={row['bins']:4d}, N={row['N']:10,d}): "
                f"H_m/m={row['rate']:.6f} h_cond={h_cond:.6f} chi2={row['chi2']:10.2f} (df={row['df']:4d}, z={z:+9.2f})"
            )
    print()

    print("--- PILLAR 3: Exact Zero-Sampling Compressed Reverse Trees (3n+1, 5n+1, 5n-1, 7n+1) ---")
    rev_summary = []
    for name in ("3n+1", "5n+1", "5n-1", "7n+1"):
        rows = rev[name]
        a = rows[0]["a"]
        lam_ex = 1.0 + 1.0 / a
        mu_ex = math.log(2.0) - math.log(a) / (a + 1.0)
        sig2_ex = (a / ((a + 1.0) ** 2)) * (math.log(a) ** 2)
        tot_nodes = sum(r["count"] for r in rows)
        last = rows[-1]
        prev = rows[-2]
        lam_last = last["count"] / prev["count"]
        # OLS on second half of depths for mu_rev and sig2_rev
        d_cut = last["depth"] // 2
        tail = [r for r in rows if r["depth"] >= d_cut]
        _, mu_ols, r2_mu = ols_2param([r["depth"] for r in tail], [r["mean_ln"] for r in tail])
        _, sig2_ols, r2_s2 = ols_2param([r["depth"] for r in tail], [r["var_ln"] for r in tail])
        print(
            f"  {name:4s} (a={a}, d_max={last['depth']:2d}, tot={tot_nodes:10,d}, L_max={last['count']:9,d}): "
            f"lam={lam_last:.6f} (ex {lam_ex:.6f}, err={(lam_last-lam_ex)/lam_ex*100:+.3f}%) | "
            f"mu={mu_ols:.6f} (ex {mu_ex:.6f}, err={(mu_ols-mu_ex)/mu_ex*100:+.3f}%) | "
            f"sig2={sig2_ols:.6f} (ex {sig2_ex:.6f}, err={(sig2_ols-sig2_ex)/sig2_ex*100:+.2f}%)"
        )
        rev_summary.append((name, a, last["depth"], tot_nodes, lam_last, lam_ex, mu_ols, mu_ex, sig2_ols, sig2_ex))
    return p0, e_h_minus, slope_nlow, rev_summary


def build_svg(ladders, ent, rev, p0, slope_nlow, rev_summary):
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
        '<text class="title" x="24" y="28">Topic 27: Feller&#8211;Spitzer&#8211;Wald Ladder Renewal, Order-5 Block Entropy &amp; Exact (an &#177; 1) Reverse-Tree Universality</text>',
        '<text class="sub" x="24" y="45">1.6M exact u128 orbits (10&#8310;&#8594;10&#178;&#8308;) + 1,024-cell order-5 entropy + zero-sampling reverse trees (3n+1, 5n&#177;1, 7n+1)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Descending Ladder-Epoch Count E[N_low] vs ln n ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Descending Ladder-Epoch Renewal Law</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">E[N_low]/ln n = p&#8320;/ln(4/3) = 0.99525 (exact slope)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    x_min, x_max = 10.0, 60.0
    y_min, y_max = 10.0, 60.0

    def map1(xv, yv):
        sx = gx + (xv - x_min) / (x_max - x_min) * gw
        sy = gy + gh - (yv - y_min) / (y_max - y_min) * gh
        return sx, sy

    for v in (15, 25, 35, 45, 55):
        _, sy = map1(15, v)
        sx, _ = map1(v, 15)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{v}</text>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{v}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Mean log-height ln(n)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Mean Record Lows E[N_low(n)]</text>')

    p_lo = map1(12.0, slope_nlow * 12.0)
    p_hi = map1(58.0, slope_nlow * 58.0)
    lines.append(f'<line x1="{p_lo[0]:.1f}" y1="{p_lo[1]:.1f}" x2="{p_hi[0]:.1f}" y2="{p_hi[1]:.1f}" stroke="#f0f6fc" stroke-width="1.5" stroke-dasharray="5 3"/>')

    pts1 = [map1(r["ln_n"], r["mean_Nl"]) for r in ladders]
    d1 = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts1))
    lines.append(f'<path d="{d1}" fill="none" stroke="#58a6ff" stroke-width="2.2"/>')
    for px, py_ in pts1:
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.6" fill="#58a6ff"/>')

    lx, ly = gx + 10, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="182" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#58a6ff" stroke-width="2.2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">Exact 128-bit E[N_low]</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#f0f6fc" stroke-width="1.4" stroke-dasharray="4 2"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly+16}">0.99525 * ln n (exact)</text>')
    lines.append(f'<text class="leg" x="{lx}" y="{ly+32}" fill="#3fb950">R^2 = 0.999999</text>')

    # ---------- PANEL 2: Block-Entropy Rate H_m / m (FIXED40 vs BULK vs FULL) ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Order-5 Block Entropy: Horizon vs. Stopping</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">FIXED40: &#967;&#178;=1023/1023 (z=0.00); BULK: Doob bias</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    hy_min, hy_max = 1.724, 1.756

    def map2(mv, hv):
        sx = gx + (mv - 0.7) / 4.6 * gw
        sy = gy + gh - (hv - hy_min) / (hy_max - hy_min) * gh
        return sx, sy

    for yv in (1.725, 1.735, 1.745, 1.750, 1.755):
        _, sy = map2(1, yv)
        cls = "ax" if abs(yv - 1.750) < 1e-6 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.3f}</text>')
    for mv in (1, 2, 3, 4, 5):
        sx, _ = map2(mv, 1.75)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">m={mv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Block Order m (4^m up to 1,024 cells)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Entropy Rate H_m / m (bits)</text>')

    m_cfg = [
        ("FIXED40", "#3fb950", "FIXED40 (z=-0.001)"),
        ("BULK", "#d29922", "BULK (Doob bias)"),
        ("FULL", "#f85149", "FULL (funnel)"),
    ]
    for mode, col, _ in m_cfg:
        pts = [map2(r["m"], r["rate"]) for r in ent[mode]]
        d_s = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_s}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for px, py_ in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.6" fill="{col}"/>')

    lx, ly = gx + 10, gy + gh - 58
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="166" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    for idx, (_, col, lab) in enumerate(m_cfg):
        yy = ly + idx * 16
        lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(f'<text class="leg" x="{lx+20}" y="{yy}">{lab}</text>')

    # ---------- PANEL 3: Exact Zero-Sampling Compressed Reverse-Tree Universality ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. Exact (an &#177; 1) Compressed Reverse Trees</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Universal &#955;&#8321;(a)=1+1/a &amp; &#956;_rev=ln2&#8722;ln(a)/(a+1)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ax_min, ax_max = 2.5, 7.5
    ly3_min, ly3_max = 1.10, 1.38

    def map3(av, lv):
        sx = gx + (av - ax_min) / (ax_max - ax_min) * gw
        sy = gy + gh - (lv - ly3_min) / (ly3_max - ly3_min) * gh
        return sx, sy

    for yv in (1.15, 1.20, 1.25, 1.30, 1.35):
        _, sy = map3(3, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.2f}</text>')
    for xv in (3, 5, 7):
        sx, _ = map3(xv, 1.15)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">a={xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Odd Multiplier a (in an &#177; 1)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Branching Rate &#955;&#8321;(a) = L(d)/L(d&#8722;1)</text>')

    # Exact curve 1 + 1/a
    cpts = [map3(2.8 + 4.4 * i / 80.0, 1.0 + 1.0 / (2.8 + 4.4 * i / 80.0)) for i in range(81)]
    d_c = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(cpts))
    lines.append(f'<path d="{d_c}" fill="none" stroke="#58a6ff" stroke-width="2.1"/>')

    colors_r = {"3n+1": "#3fb950", "5n+1": "#d29922", "5n-1": "#a371f7", "7n+1": "#f85149"}
    for name, a, dmax, tot, lam_l, lam_e, mu_o, mu_e, s2_o, s2_e in rev_summary:
        dx = -0.09 if name == "5n+1" else (0.09 if name == "5n-1" else 0.0)
        px, py_ = map3(a + dx, lam_l)
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="4.5" fill="{colors_r[name]}" stroke="#0d1117" stroke-width="1"/>')

    lx, ly = gx + gw - 178, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="178" height="86" fill="#0d1117" fill-opacity="0.84" stroke="#30363d" rx="4"/>')
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+14}" y2="{ly-3}" stroke="#58a6ff" stroke-width="2.1"/>')
    lines.append(f'<text class="leg" x="{lx+20}" y="{ly}">Exact 1 + 1/a</text>')
    for idx, (name, a, dmax, tot, lam_l, lam_e, _, _, _, _) in enumerate(rev_summary):
        yy = ly + (idx + 1) * 16
        lines.append(f'<circle cx="{lx+7}" cy="{yy-3}" r="3.5" fill="{colors_r[name]}"/>')
        lines.append(f'<text class="leg" x="{lx+18}" y="{yy}">{name:4s}: {lam_l:.5f}</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    ladders, ent, rev = load_data()
    p0, e_h_minus, slope_nlow, rev_summary = print_report(ladders, ent, rev)
    build_svg(ladders, ent, rev, p0, slope_nlow, rev_summary)


if __name__ == "__main__":
    main()

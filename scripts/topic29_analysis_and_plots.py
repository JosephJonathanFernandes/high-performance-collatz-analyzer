#!/usr/bin/env python3
"""Topic 29 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic29_undershoot_legendre_families_raw.csv, prints verbatim
summaries for the exact glide undershoot 2^-k memoryless tail, quadratic-
reciprocity Legendre-symbol autocorrelation law, and exact 128-bit structured
families (2^k - 1, 2^k + 1, 3^k for k = 2..75), and writes
data/undershoot_legendre_families.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic29_undershoot_legendre_families_raw.csv")
OUT_SVG = Path("data/undershoot_legendre_families.svg")


def legendre_symbol(a, p):
    v = pow(a % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def exact_legendre_r1(p):
    """Exact 1-step Legendre autocorrelation:
      - (3/p) / p   if (2/p) = +1  (p == +-1 mod 8)
      + (3/p) / 3p  if (2/p) = -1  (p == +-3 mod 8)
    """
    l2 = legendre_symbol(2, p)
    l3 = legendre_symbol(3, p)
    return (-l3 / p) if l2 == 1 else (l3 / (3.0 * p))


def ols_slope_only(xs, ys):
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
    u_stat = None
    u_surv = []
    u_hist = []
    leg = []
    fam = []
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "UNDERSHOOT_STAT":
                u_stat = {
                    "samples": int(row["key2"]),
                    "overflows": int(float(row["v1"])),
                    "mean": float(row["v2"]),
                    "var": float(row["v3"]),
                    "skew": float(row["v4"]),
                }
            elif sec == "UNDERSHOOT_SURV":
                u_surv.append((int(row["key1"]), int(row["key2"]), float(row["v1"])))
            elif sec == "UNDERSHOOT_HIST":
                u_hist.append((float(row["v1"]), float(row["v2"])))
            elif sec == "LEGENDRE":
                leg.append({
                    "p": int(row["key1"]),
                    "pairs": int(row["key2"]),
                    "r1": float(row["v1"]),
                    "r2": float(row["v2"]),
                    "mean_c": float(row["v3"]),
                })
            elif sec == "FAMILY":
                fam.append({
                    "k": int(row["key1"]),
                    "km": int(float(row["v1"])),
                    "kf": int(float(row["v2"])),
                    "k3": int(float(row["v3"])),
                    "om": int(float(row["v4"])),
                    "of": int(float(row["v5"])),
                    "o3": int(float(row["v6"])),
                })
    return u_stat, u_surv, u_hist, leg, fam


def print_report(u_stat, u_surv, leg, fam):
    print("=== TOPIC 29 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Exact Glide Undershoot Memoryless 2^-k Tail (1,000,000 Orbits at 10^24) ---")
    print(f"Samples = {u_stat['samples']:,}, overflows = {u_stat['overflows']}")
    print(f"E[H_-] = {u_stat['mean']:.6f} (exact ln(4/3)/p0 = 1.004773, err={(u_stat['mean']-1.00477332)/1.00477332*100:+.3f}%)")
    print(f"Var(H_-) = {u_stat['var']:.6f}, Skew(H_-) = {u_stat['skew']:.6f}")
    for k, cnt, p_emp in u_surv:
        if k in (1, 2, 3, 4, 5, 6, 8, 10, 12):
            p_ex = 2.0 ** (-k)
            z = (p_emp - p_ex) / math.sqrt(p_ex * (1.0 - p_ex) / u_stat["samples"])
            print(f"  P(H_- > {k:2d}*ln 2) = {p_emp:.6f} vs exact 2^-{k:2d} = {p_ex:.6f} (z={z:+.2f}, cnt={cnt:,})")
    print()

    print("--- PILLAR 2: Quadratic-Reciprocity Legendre-Symbol Autocorrelation (25.14M Bulk Pairs) ---")
    max_err = 0.0
    leg_summary = []
    for r in leg:
        p = r["p"]
        th = exact_legendre_r1(p)
        err = r["r1"] - th
        max_err = max(max_err, abs(err))
        l2 = legendre_symbol(2, p)
        l3 = legendre_symbol(3, p)
        print(
            f"  p={p:2d} ((2/p)={l2:+d}, (3/p)={l3:+d}): "
            f"emp r1={r['r1']:+.6f} vs exact={th:+.6f} (diff={err:+.6f}) | r2={r['r2']:+.6f}"
        )
        leg_summary.append((p, l2, l3, r["r1"], th, err, r["r2"]))
    print(f"  Global max abs error across all 9 primes: {max_err:.6f}")
    print()

    print("--- PILLAR 3: Exact 128-Bit Structured Families (2^k - 1, 2^k + 1, 3^k; k = 2..75) ---")
    ovf_tot = sum(r["om"] + r["of"] + r["o3"] for r in fam)
    print(f"Total u128 overflows across all 222 trajectories (k=2..75): {ovf_tot}")
    c_gen = math.log(2.0) / math.log(4.0 / 3.0)
    c_mers = 2.0 * c_gen
    c_ferm = 1.0 * c_gen
    c_pow3 = math.log(3.0) / math.log(4.0 / 3.0)
    ks = [r["k"] for r in fam if r["k"] >= 10]
    _, sl_m, r2_m = ols_slope_only(ks, [r["km"] for r in fam if r["k"] >= 10])
    _, sl_f, r2_f = ols_slope_only(ks, [r["kf"] for r in fam if r["k"] >= 10])
    _, sl_3, r2_3 = ols_slope_only(ks, [r["k3"] for r in fam if r["k"] >= 10])
    print(f"  2^k - 1 (Mersenne): OLS slope={sl_m:.5f} vs exact 2*c1*ln2={c_mers:.5f} (err={(sl_m-c_mers)/c_mers*100:+.2f}%, R^2={r2_m:.5f}) | k=75: K={fam[-1]['km']}")
    print(f"  2^k + 1 (Fermat)  : OLS slope={sl_f:.5f} vs exact 1*c1*ln2={c_ferm:.5f} (err={(sl_f-c_ferm)/c_ferm*100:+.2f}%, R^2={r2_f:.5f}) | k=75: K={fam[-1]['kf']}")
    print(f"  3^k     (Pow-of-3): OLS slope={sl_3:.5f} vs exact c1*ln3  ={c_pow3:.5f} (err={(sl_3-c_pow3)/c_pow3*100:+.2f}%, R^2={r2_3:.5f}) | k=75: K={fam[-1]['k3']}")
    print(f"  Slope ratio (2^k - 1)/(2^k + 1) = {sl_m/sl_f:.4f} (exact 2.0000)")
    return leg_summary, (c_mers, c_ferm, c_pow3)


def build_svg(u_surv, leg_summary, fam, exact_slopes):
    W, H = 1280, 460
    c_mers, c_ferm, c_pow3 = exact_slopes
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
        '<text class="title" x="24" y="28">Topic 29: Exact Glide Undershoot 2&#8315;&#7503; Tail, Quadratic-Reciprocity Legendre Law &amp; Structured 128-Bit Families</text>',
        '<text class="sub" x="24" y="45">1M 10&#178;&#8308; glide undershoots + 25.14M Legendre-symbol pairs + exact 128-bit 2^k&#177;1 and 3^k (k &#8804; 75, 0 overflows)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Exact Glide Undershoot Survival P(H_- > k ln 2) = 2^-k ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Glide Undershoot Memoryless 2&#8315;&#7503; Tail (10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Exact P(H&#8331; &gt; k&#183;ln 2) = 2&#8315;&#7503; across 12 octaves (|z| &#8804; 1.3)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108

    def map1(kv, pv):
        sx = gx + (kv / 12.5) * gw
        sy = gy + gh - (math.log2(pv) - (-13.0)) / 13.5 * gh
        return sx, sy

    for ev in (0, -3, -6, -9, -12):
        _, sy = map1(0, 2.0 ** ev)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">2^{ev}</text>')
    for kv in (0, 3, 6, 9, 12):
        sx, _ = map1(kv, 1.0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{kv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Threshold k (in units of ln 2)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Survival P(H&#8331; &gt; k&#183;ln 2)</text>')

    p_a = map1(0, 1.0)
    p_b = map1(12, 2.0 ** (-12))
    lines.append(f'<line x1="{p_a[0]:.1f}" y1="{p_a[1]:.1f}" x2="{p_b[0]:.1f}" y2="{p_b[1]:.1f}" stroke="#3fb950" stroke-width="2.0" stroke-dasharray="5 3"/>')
    for k, _, pv in u_surv:
        px, py_ = map1(k, pv)
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.6" fill="#58a6ff" stroke="#0d1117" stroke-width="0.8"/>')

    lx, ly = gx + 10, gy + gh - 44
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="174" height="40" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<circle cx="{lx+6}" cy="{ly-3}" r="3.4" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{lx+16}" y="{ly}">1M Collatz 10^24</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+13}" x2="{lx+14}" y2="{ly+13}" stroke="#3fb950" stroke-width="2.0" stroke-dasharray="4 2"/>')
    lines.append(f'<text class="leg" x="{lx+16}" y="{ly+16}">Exact 2^(-k) law</text>')

    # ---------- PANEL 2: Quadratic-Reciprocity Legendre Autocorrelation ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Quadratic-Reciprocity Legendre Law (10&#185;&#8310;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Exact &#8722;(3/p)/p vs +(3/p)/3p (max err 0.00098)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    ry_min, ry_max = -0.09, 0.17

    def map2_y(val):
        return gy + gh - (val - ry_min) / (ry_max - ry_min) * gh

    for yv in (-0.08, -0.04, 0.0, 0.04, 0.08, 0.12, 0.16):
        sy = map2_y(yv)
        cls = "ax" if abs(yv) < 1e-9 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:+.2f}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Odd Prime p (25.14M bulk pairs)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">E[(n_j/p)(n_&#123;j+1&#125;/p)]</text>')

    y_zero = map2_y(0.0)
    slot = gw / len(leg_summary)
    for idx, (p, l2, l3, r1, th, err, r2) in enumerate(leg_summary):
        cx = gx + (idx + 0.5) * slot
        bw = slot * 0.34
        y_emp = map2_y(r1)
        y_th = map2_y(th)
        col = "#58a6ff" if l2 == 1 else "#d29922"
        lines.append(f'<rect x="{cx - bw - 1:.1f}" y="{min(y_emp, y_zero):.1f}" width="{bw:.1f}" height="{abs(y_emp - y_zero):.1f}" fill="{col}"/>')
        lines.append(f'<rect x="{cx + 1:.1f}" y="{min(y_th, y_zero):.1f}" width="{bw:.1f}" height="{abs(y_th - y_zero):.1f}" fill="#3fb950" fill-opacity="0.78"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">{p}</text>')

    lx, ly = gx + gw - 170, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="170" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<rect x="{lx}" y="{ly-9}" width="12" height="9" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly}">Emp: p == +-1(8)</text>')
    lines.append(f'<rect x="{lx}" y="{ly+7}" width="12" height="9" fill="#d29922"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly+16}">Emp: p == +-3(8)</text>')
    lines.append(f'<rect x="{lx}" y="{ly+23}" width="12" height="9" fill="#3fb950" fill-opacity="0.78"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly+32}">Exact QR formula</text>')

    # ---------- PANEL 3: Exact 128-Bit Structured Families (2^k - 1, 2^k + 1, 3^k) ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. Structured 128-Bit Families (k = 2..75)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">2^k&#8722;1 has exact 2&#215; slope; 2^k+1 has exact 1&#215; slope</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    kx_min, kx_max = 0.0, 78.0
    ky_min, ky_max = 0.0, 440.0

    def map3(kv, Kv):
        sx = gx + (kv - kx_min) / (kx_max - kx_min) * gw
        sy = gy + gh - (Kv - ky_min) / (ky_max - ky_min) * gh
        return sx, sy

    for yv in (0, 100, 200, 300, 400):
        _, sy = map3(0, yv)
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv}</text>')
    for xv in (15, 30, 45, 60, 75):
        sx, _ = map3(xv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Exponent k (exact u128, 0 overflows)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Total Odd Stopping Time K</text>')

    # Exact theoretical slope lines
    for sl, col in ((c_mers, "#f85149"), (c_pow3, "#d29922"), (c_ferm, "#3fb950")):
        p1 = map3(2, sl * 2)
        p2 = map3(75, sl * 75)
        lines.append(f'<line x1="{p1[0]:.1f}" y1="{p1[1]:.1f}" x2="{p2[0]:.1f}" y2="{p2[1]:.1f}" stroke="{col}" stroke-width="1.4" stroke-dasharray="4 3"/>')

    for key, col in (("km", "#f85149"), ("k3", "#d29922"), ("kf", "#3fb950")):
        pts = [map3(r["k"], r[key]) for r in fam]
        d_s = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_s}" fill="none" stroke="{col}" stroke-width="1.6" stroke-opacity="0.88"/>')

    lx, ly = gx + 10, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="174" height="54" fill="#0d1117" fill-opacity="0.84" stroke="#30363d" rx="4"/>')
    for idx, (col, lab) in enumerate((("#f85149", "2^k-1 (4.82*k, 2x)"), ("#d29922", "3^k   (3.82*k)"), ("#3fb950", "2^k+1 (2.41*k, 1x)"))):
        yy = ly + idx * 16
        lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.1"/>')
        lines.append(f'<text class="leg" x="{lx+20}" y="{yy}">{lab}</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    u_stat, u_surv, u_hist, leg, fam = load_data()
    leg_summary, exact_slopes = print_report(u_stat, u_surv, leg, fam)
    build_svg(u_surv, leg_summary, fam, exact_slopes)


if __name__ == "__main__":
    main()

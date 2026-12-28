#!/usr/bin/env python3
"""Topic 28 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic28_thermalization_guibas_3nd_raw.csv, prints verbatim summaries
for 64-bit binary Hamming thermalization asymmetry, Guibas-Odlyzko waiting times
& Penney's non-transitive game at 10^24, and exact zero-sampling 3n+d coprime-
cycle compressed reverse trees, and writes data/thermalization_guibas_3nd.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic28_thermalization_guibas_3nd_raw.csv")
OUT_SVG = Path("data/thermalization_guibas_3nd.svg")


def ols_2param(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    return a, b


def load_data():
    therm = {"SPARSE": [], "UNIFORM": [], "DENSE": []}
    guibas = []
    penney = []
    rev = {}
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "THERM":
                therm[row["key1"]].append({
                    "step": int(row["key2"]),
                    "alive": int(float(row["v1"])),
                    "rho": float(row["v2"]),
                    "bl": float(row["v3"]),
                })
            elif sec == "GUIBAS":
                guibas.append({
                    "pat": row["key1"],
                    "orbits": int(row["key2"]),
                    "overflows": int(float(row["v1"])),
                    "hits": int(float(row["v2"])),
                    "mean": float(row["v3"]),
                    "var": float(row["v4"]),
                    "exact": float(row["v5"]),
                })
            elif sec == "PENNEY":
                penney.append({
                    "leg": row["key1"],
                    "decided": int(row["key2"]),
                    "wins": int(float(row["v1"])),
                    "rate": float(row["v2"]),
                    "exact": float(row["v3"]),
                })
            elif sec == "REV3ND":
                rev.setdefault(int(row["key1"]), []).append({
                    "depth": int(row["key2"]),
                    "cyc_len": int(float(row["v1"])),
                    "count": int(float(row["v2"])),
                    "mean_ln": float(row["v3"]),
                    "var_ln": float(row["v4"]),
                })
    return therm, guibas, penney, rev


def print_report(therm, guibas, penney, rev):
    print("=== TOPIC 28 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: 64-Bit Binary Hamming-Density Thermalization Asymmetry ---")
    for ens in ("SPARSE", "UNIFORM", "DENSE"):
        rows = therm[ens]
        # Find first step where |rho - 0.5| < 0.01
        t_mix = next((r["step"] for r in rows if abs(r["rho"] - 0.5) < 0.01), None)
        snap = " ".join(f"j={r['step']}:{r['rho']:.4f}" for r in rows if r["step"] in (0, 2, 5, 10, 20, 30, 45))
        print(f"  {ens:7s} (t_1%={str(t_mix):>4s} steps): {snap}")
    print()

    print("--- PILLAR 2: Guibas-Odlyzko Waiting Times & Penney's Game (500,000 Orbits at 10^24) ---")
    print(f"Total u128 overflows: {guibas[0]['overflows']}")
    for g in guibas:
        se = math.sqrt(g["var"] / g["hits"])
        z = (g["mean"] - g["exact"]) / se
        cens = g["orbits"] - g["hits"]
        print(
            f"  Pattern {g['pat']}: emp={g['mean']:7.4f} +/- {se:.4f} vs exact={g['exact']:5.1f} "
            f"(z={z:+6.2f}, censored={cens:4d}/{g['orbits']})"
        )
    for p in penney:
        se = math.sqrt(p["exact"] * (1.0 - p["exact"]) / p["decided"])
        z = (p["rate"] - p["exact"]) / se
        print(
            f"  Penney {p['leg']:10s}: emp={100*p['rate']:6.3f}% vs exact={100*p['exact']:6.3f}% "
            f"(z={z:+5.2f}, N={p['decided']:,})"
        )
    print()

    print("--- PILLAR 3: Exact Zero-Sampling 3n+d Coprime-Cycle Compressed Reverse Trees (d_depth=0..44) ---")
    lam_ex = 4.0 / 3.0
    mu_ex = math.log(2.0) - 0.25 * math.log(3.0)
    sig2_ex = (3.0 / 16.0) * (math.log(3.0) ** 2)
    rev_summary = []
    tot_all = 0
    for d_shift in sorted(rev.keys()):
        rows = rev[d_shift]
        tot = sum(r["count"] for r in rows)
        tot_all += tot
        last = rows[-1]
        prev = rows[-2]
        lam_emp = last["count"] / prev["count"]
        pref = last["count"] / (lam_ex ** last["depth"])
        tail = [r for r in rows if r["depth"] >= 22]
        _, mu_ols = ols_2param([r["depth"] for r in tail], [r["mean_ln"] for r in tail])
        _, sig2_ols = ols_2param([r["depth"] for r in tail], [r["var_ln"] for r in tail])
        print(
            f"  3n+{d_shift:2d} (cyc_len={last['cyc_len']}, tot={tot:9,d}, L44={last['count']:7,d}): "
            f"lam={lam_emp:.6f} (4/3={lam_ex:.6f}) | c_d={pref:.5f} | "
            f"mu={mu_ols:.6f} (ex {mu_ex:.6f}) | sig2={sig2_ols:.6f} (ex {sig2_ex:.6f})"
        )
        rev_summary.append((d_shift, last["cyc_len"], tot, last["count"], lam_emp, pref, mu_ols, sig2_ols))
    print(f"  Total exact nodes enumerated across all 5 coprime-cycle trees: {tot_all:,}")
    return rev_summary


def build_svg(therm, guibas, penney, rev_summary):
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
        '<text class="title" x="24" y="28">Topic 28: Binary Thermalization Asymmetry, Guibas&#8211;Odlyzko &amp; Penney&#8217;s Game (10&#178;&#8308;), and 3n+d Coprime Reverse Trees</text>',
        '<text class="sub" x="24" y="45">300k 64-bit thermalization orbits + 500k 10&#178;&#8308; u128 pattern orbits + exact zero-sampling 3n+d reverse trees (d=1..13)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Binary Hamming-Density Thermalization ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. 64-Bit Binary Thermalization Asymmetry</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Sparse mixes in O(log L) steps; Dense burns off in O(L)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108

    def map1(jv, rv):
        sx = gx + (jv / 45.0) * gw
        sy = gy + gh - rv * gh
        return sx, sy

    for yv in (0.0, 0.25, 0.50, 0.75, 1.0):
        _, sy = map1(0, yv)
        cls = "ax" if abs(yv - 0.5) < 1e-6 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.2f}</text>')
    for xv in (0, 10, 20, 30, 40):
        sx, _ = map1(xv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Syracuse Odd Step j</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Interior 1-Bit Density &#961;(j)</text>')

    t_cfg = [("DENSE", "#f85149", "Dense (62/64 ones)"), ("UNIFORM", "#3fb950", "Uniform (0.500)"), ("SPARSE", "#58a6ff", "Sparse (4/64 ones)")]
    for ens, col, _ in t_cfg:
        pts = [map1(r["step"], r["rho"]) for r in therm[ens]]
        d_s = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(pts))
        lines.append(f'<path d="{d_s}" fill="none" stroke="{col}" stroke-width="2.2"/>')

    lx, ly = gx + gw - 166, gy + gh - 58
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="166" height="54" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    for idx, (_, col, lab) in enumerate(t_cfg):
        yy = ly + idx * 16
        lines.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+14}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(f'<text class="leg" x="{lx+20}" y="{yy}">{lab}</text>')

    # ---------- PANEL 2: Guibas-Odlyzko Waiting Times & Penney's Game ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Guibas&#8211;Odlyzko Waiting Times (10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Exact 30/20/18/16 &amp; Penney 75/67/75/67% cycle</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    wy_max = 34.0

    for yv in (0, 10, 20, 30):
        sy = gy + gh - (yv / wy_max) * gh
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">4-Bit Valuation Pattern (H: v=1, T: v&#8805;2)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Mean First-Hit Time E[&#964;_W]</text>')

    slot = gw / 4.0
    for idx, g in enumerate(guibas):
        cx = gx + (idx + 0.5) * slot
        bw = slot * 0.28
        h_emp = (g["mean"] / wy_max) * gh
        h_ex = (g["exact"] / wy_max) * gh
        lines.append(f'<rect x="{cx - bw - 2:.1f}" y="{gy + gh - h_emp:.1f}" width="{bw:.1f}" height="{h_emp:.1f}" fill="#58a6ff"/>')
        lines.append(f'<rect x="{cx + 2:.1f}" y="{gy + gh - h_ex:.1f}" width="{bw:.1f}" height="{h_ex:.1f}" fill="#3fb950" fill-opacity="0.78"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">{g["pat"]}</text>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy + gh - max(h_emp, h_ex) - 5:.1f}" text-anchor="middle" fill="#c9d1d9">{g["mean"]:.1f}</text>')

    lx, ly = gx + gw - 168, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly-12}" width="168" height="40" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<rect x="{lx}" y="{ly-9}" width="12" height="9" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly}">Collatz 10^24</text>')
    lines.append(f'<rect x="{lx}" y="{ly+7}" width="12" height="9" fill="#3fb950" fill-opacity="0.78"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly+16}">Guibas-Odlyzko</text>')

    # ---------- PANEL 3: 3n+d Coprime-Cycle Reverse-Tree Prefactors ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. 3n+d Coprime-Cycle Reverse Trees (d &#8804; 44)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">All 5 match &#955;&#8321;=4/3; prefactor c_d scales with cycle len</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    cy_max = max(r[5] for r in rev_summary) * 1.2

    for yv in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5):
        if yv > cy_max:
            continue
        sy = gy + gh - (yv / cy_max) * gh
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.1f}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Map 3n + d (Coprime Cycle)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Branching Prefactor c_d = L(44)/(4/3)^44</text>')

    cols3 = ["#58a6ff", "#3fb950", "#d29922", "#a371f7", "#f85149"]
    slot3 = gw / len(rev_summary)
    for idx, (d_s, clen, tot, l44, lam, pref, mu_o, s2_o) in enumerate(rev_summary):
        cx = gx + (idx + 0.5) * slot3
        bw = slot3 * 0.54
        hb = (pref / cy_max) * gh
        lines.append(f'<rect x="{cx - bw/2:.1f}" y="{gy + gh - hb:.1f}" width="{bw:.1f}" height="{hb:.1f}" fill="{cols3[idx]}"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">3n+{d_s}</text>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy + gh - hb - 5:.1f}" text-anchor="middle" fill="#c9d1d9">{pref:.2f} (L={clen})</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    therm, guibas, penney, rev = load_data()
    rev_summary = print_report(therm, guibas, penney, rev)
    build_svg(therm, guibas, penney, rev_summary)


if __name__ == "__main__":
    main()

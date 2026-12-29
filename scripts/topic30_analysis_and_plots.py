#!/usr/bin/env python3
"""Topic 30 analysis & 3-panel SVG plotter (Python 3.12 stdlib only).

Reads data/topic30_lyapunov_precursor_carry_raw.csv, prints verbatim
summaries for the forward-orbit annealed Lyapunov moment spectrum Lambda(q),
scale-invariant terminal-funnel precursor spectrum (4^m-1)/3 with exact
m=0(mod 3) Garden-of-Eden exclusion, and exact 3n+1 binary carry-chain Markov
measure, and writes data/lyapunov_precursor_carry.svg.
"""

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW_CSV = Path("data/topic30_lyapunov_precursor_carry_raw.csv")
OUT_SVG = Path("data/lyapunov_precursor_carry.svg")


def load_data():
    lyap = []
    prec = []
    carry = []
    with RAW_CSV.open() as f:
        r = csv.DictReader(f)
        for row in r:
            sec = row["section"]
            if sec == "LYAP":
                lyap.append({
                    "qi": int(row["key1"]),
                    "q": float(row["key2"]),
                    "orbits": int(float(row["v1"])),
                    "ovf": int(float(row["v2"])),
                    "l10": float(row["v3"]),
                    "l20": float(row["v4"]),
                    "l30": float(row["v5"]),
                    "th": float(row["v6"]),
                })
            elif sec == "PRECURSOR":
                prec.append({
                    "exp10": int(row["key1"]),
                    "samples": int(row["key2"]),
                    "ovf": int(float(row["v1"])),
                    "mean_m": float(row["v2"]),
                    "p1": float(row["v3"]),
                    "p2": float(row["v4"]),
                    "p3": float(row["v5"]),
                    "p4": float(row["v6"]),
                    "p5": float(row["v7"]),
                    "p6": float(row["v8"]),
                    "p7p": float(row["v9"]),
                })
            elif sec == "CARRY":
                carry.append({
                    "step": int(row["key1"]),
                    "bits": int(row["key2"]),
                    "p00": float(row["v1"]),
                    "p01": float(row["v2"]),
                    "p10": float(row["v3"]),
                    "p11": float(row["v4"]),
                    "pc1": float(row["v5"]),
                    "pc1_b1": float(row["v6"]),
                    "p_pers": float(row["v7"]),
                    "mean_run": float(row["v8"]),
                })
    return lyap, prec, carry


def print_report(lyap, prec, carry):
    q_star = math.log2(math.log(3.0) / math.log(1.5)) - 1.0
    l_min = q_star * math.log(3.0) - math.log(2.0 ** (1.0 + q_star) - 1.0)
    print("=== TOPIC 30 VERBATIM ANALYSIS ===")
    print()
    print("--- PILLAR 1: Forward-Orbit Annealed Lyapunov Spectrum Lambda(q) at 10^24 ---")
    print(f"Samples = {lyap[0]['orbits']:,}, overflows = {lyap[0]['ovf']}")
    print(f"Exact critical minimum q* = {q_star:.6f}, Lambda(q*) = {l_min:.6f}; Martingale zero Lambda(1) = 0.000000")
    for r in lyap:
        print(
            f"  q={r['q']:+8.4f}: L10={r['l10']:+.6f} L20={r['l20']:+.6f} L30={r['l30']:+.6f} "
            f"vs exact={r['th']:+.6f} (j=10 diff={r['l10']-r['th']:+.6f})"
        )
    print()

    print("--- PILLAR 2: Terminal-Funnel Precursor Spectrum (4^m - 1)/3 (10^6..10^24) ---")
    for r in prec:
        print(
            f"  10^{r['exp10']:2d} (ovf={r['ovf']}): E[m]={r['mean_m']:.4f} | "
            f"m=2(5):{100*r['p2']:.3f}% m=3(21):{100*r['p3']:.3f}% "
            f"m=4(85):{100*r['p4']:.3f}% m=5(341):{100*r['p5']:.3f}% "
            f"m=6(1365):{100*r['p6']:.3f}% m>=7:{100*r['p7p']:.3f}%"
        )
    n_tot = sum(r["samples"] for r in prec)
    p2_pool = sum(r["p2"] * r["samples"] for r in prec) / n_tot
    p3_pool = sum(r["p3"] * r["samples"] for r in prec) / n_tot
    p4_pool = sum(r["p4"] * r["samples"] for r in prec) / n_tot
    p5_pool = sum(r["p5"] * r["samples"] for r in prec) / n_tot
    p6_pool = sum(r["p6"] * r["samples"] for r in prec) / n_tot
    p7_pool = sum(r["p7p"] * r["samples"] for r in prec) / n_tot
    print(
        f"  Pooled (1,600,000 orbits): m=2(5): {100*p2_pool:.4f}% | m=3(21): {100*p3_pool:.4f}% | "
        f"m=4(85): {100*p4_pool:.4f}% | m=5(341): {100*p5_pool:.4f}% | m=6(1365): {100*p6_pool:.4f}% | m>=7: {100*p7_pool:.4f}%"
    )
    print()

    print("--- PILLAR 3: Exact 3n+1 Binary Carry-Chain Markov Measure at 10^24 (Interior Bits) ---")
    for r in carry:
        tv = 0.5 * (
            abs(r["p00"] - 1.0 / 3.0)
            + abs(r["p01"] - 1.0 / 6.0)
            + abs(r["p10"] - 1.0 / 6.0)
            + abs(r["p11"] - 1.0 / 3.0)
        )
        print(
            f"  j={r['step']:2d} ({r['bits']:10,d} bits): pi=({r['p00']:.5f},{r['p01']:.5f},{r['p10']:.5f},{r['p11']:.5f}) "
            f"TV={tv:.6f} | P(c=1|b=1)={r['pc1_b1']:.5f} (2/3) | P(pers)={r['p_pers']:.5f} (5/6) | run={r['mean_run']:.4f} (6.000)"
        )


def build_svg(lyap, prec, carry):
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
        '<text class="title" x="24" y="28">Topic 30: Forward Lyapunov Spectrum &#923;(q) (10&#178;&#8308;), Terminal Precursor Exclusion &amp; 3n+1 Carry-Chain Markov Law</text>',
        '<text class="sub" x="24" y="45">500k 10&#178;&#8308; moment orbits + 1.6M terminal precursors (10&#8310;&#8594;10&#178;&#8308;) + 60.4M interior carry bits (zero free parameters)</text>',
    ]

    pw, ph = 398, 375
    py = 62
    pxs = [20, 441, 862]

    # ---------- PANEL 1: Forward Lyapunov Moment Spectrum Lambda(q) ----------
    x0, y0 = pxs[0], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">A. Forward Lyapunov Spectrum &#923;(q) (10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Pole at q=&#8722;1; min at q*=0.438; exact martingale &#923;(1)=0</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    qx_min, qx_max = -0.95, 2.15
    ly_min, ly_max = -0.15, 1.10

    def map1(qv, lv):
        sx = gx + (qv - qx_min) / (qx_max - qx_min) * gw
        sy = gy + gh - (lv - ly_min) / (ly_max - ly_min) * gh
        return sx, sy

    for yv in (0.0, 0.25, 0.50, 0.75, 1.0):
        _, sy = map1(0, yv)
        cls = "ax" if abs(yv) < 1e-9 else "grid"
        lines.append(f'<line class="{cls}" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:+.2f}</text>')
    for xv in (-0.5, 0.0, 0.5, 1.0, 1.5, 2.0):
        sx, _ = map1(xv, 0)
        lines.append(f'<line class="grid" x1="{sx:.1f}" y1="{gy}" x2="{sx:.1f}" y2="{gy+gh}"/>')
        lines.append(f'<text class="tick" x="{sx:.1f}" y="{gy+gh+14}" text-anchor="middle">{xv:.1f}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Moment Order q</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">&#923;(q) = (1/j) ln E[(n_j/n&#8320;)^q]</text>')

    # Exact curve
    tpts = []
    for i in range(120):
        qv = -0.80 + (2.05 - (-0.80)) * i / 119.0
        lv = qv * math.log(3.0) - math.log(2.0 ** (1.0 + qv) - 1.0)
        if ly_min <= lv <= ly_max:
            tpts.append(map1(qv, lv))
    d_th = " ".join(f"{'M' if i == 0 else 'L'}{px:.1f},{py_:.1f}" for i, (px, py_) in enumerate(tpts))
    lines.append(f'<path d="{d_th}" fill="none" stroke="#3fb950" stroke-width="2.1"/>')
    for r in lyap:
        px, py_ = map1(r["q"], r["l10"])
        lines.append(f'<circle cx="{px:.1f}" cy="{py_:.1f}" r="3.4" fill="#58a6ff" stroke="#0d1117" stroke-width="0.8"/>')

    lx, ly_box = gx + gw - 172, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly_box-12}" width="172" height="40" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<circle cx="{lx+6}" cy="{ly_box-3}" r="3.4" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{lx+16}" y="{ly_box}">Collatz 10^24 (j=10)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly_box+13}" x2="{lx+14}" y2="{ly_box+13}" stroke="#3fb950" stroke-width="2.1"/>')
    lines.append(f'<text class="leg" x="{lx+16}" y="{ly_box+16}">ln(3^q/(2^(1+q)-1))</text>')

    # ---------- PANEL 2: Terminal-Funnel Precursor Spectrum (4^m - 1)/3 ----------
    x0, y0 = pxs[1], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">B. Terminal Precursor (4^m&#8722;1)/3 (10&#8310;&#8594;10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">m=3 (21) &amp; m=6 (1365) are 0% Garden-of-Eden (0 mod 3)</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    py_min, py_max = -4.0, 0.2

    n_tot = sum(r["samples"] for r in prec)
    pool_m = [
        (2, 5, sum(r["p2"] * r["samples"] for r in prec) / n_tot),
        (3, 21, sum(r["p3"] * r["samples"] for r in prec) / n_tot),
        (4, 85, sum(r["p4"] * r["samples"] for r in prec) / n_tot),
        (5, 341, sum(r["p5"] * r["samples"] for r in prec) / n_tot),
        (6, 1365, sum(r["p6"] * r["samples"] for r in prec) / n_tot),
        (7, 5461, sum(r["p7p"] * r["samples"] for r in prec) / n_tot),
    ]

    for ev in (-4, -3, -2, -1, 0):
        sy = gy + gh - (ev - py_min) / (py_max - py_min) * gh
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">10^{ev}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Penultimate Odd Precursor n_&#123;K&#8722;1&#125; = (4^m&#8722;1)/3</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Probability (log10 scale)</text>')

    slot = gw / len(pool_m)
    for idx, (mv, nval, pv) in enumerate(pool_m):
        cx = gx + (idx + 0.5) * slot
        bw = slot * 0.52
        if pv > 0:
            y_top = gy + gh - (math.log10(pv) - py_min) / (py_max - py_min) * gh
            lines.append(f'<rect x="{cx - bw/2:.1f}" y="{y_top:.1f}" width="{bw:.1f}" height="{gy + gh - y_top:.1f}" fill="#58a6ff"/>')
            lines.append(f'<text class="tick" x="{cx:.1f}" y="{y_top - 4:.1f}" text-anchor="middle" fill="#c9d1d9">{100*pv:.2f}%</text>')
        else:
            lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy + gh - 8:.1f}" text-anchor="middle" fill="#f85149">0 (mod 3)</text>')
        lbl = f"m={mv} ({nval})" if mv < 7 else "m>=7"
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">{lbl}</text>')

    # ---------- PANEL 3: Exact 3n+1 Binary Carry-Chain Markov Measure ----------
    x0, y0 = pxs[2], py
    lines.append(f'<rect class="panel" x="{x0}" y="{y0}" width="{pw}" height="{ph}"/>')
    lines.append(f'<text class="ptitle" x="{x0+14}" y="{y0+22}">C. 3n+1 Binary Carry-Chain Measure (10&#178;&#8308;)</text>')
    lines.append(f'<text class="sub" x="{x0+14}" y="{y0+37}">Exact &#960;=(1/3, 1/6, 1/6, 1/3) &amp; 6.00-bit carry run vs 4.00</text>')

    gx, gy, gw, gh = x0 + 54, y0 + 54, pw - 72, ph - 108
    cy_max = 0.95

    for yv in (0.0, 0.2, 0.4, 0.6, 0.8):
        sy = gy + gh - (yv / cy_max) * gh
        lines.append(f'<line class="grid" x1="{gx}" y1="{sy:.1f}" x2="{gx+gw}" y2="{sy:.1f}"/>')
        lines.append(f'<text class="tick" x="{gx-6}" y="{sy+3:.1f}" text-anchor="end">{yv:.1f}</text>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy}" x2="{gx}" y2="{gy+gh}"/>')
    lines.append(f'<line class="ax" x1="{gx}" y1="{gy+gh}" x2="{gx+gw}" y2="{gy+gh}"/>')
    lines.append(f'<text class="lbl" x="{gx+gw/2:.1f}" y="{gy+gh+32}" text-anchor="middle">Carry Markov Observable (Step j = 20, 11.5M bits)</text>')
    lines.append(f'<text class="lbl" x="{x0+14}" y="{gy+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {x0+14} {gy+gh/2:.1f})">Probability</text>')

    c20 = [r for r in carry if r["step"] == 20][0]
    bars = [
        ("pi(0,0)", c20["p00"], 1.0 / 3.0),
        ("pi(0,1)", c20["p01"], 1.0 / 6.0),
        ("pi(1,0)", c20["p10"], 1.0 / 6.0),
        ("pi(1,1)", c20["p11"], 1.0 / 3.0),
        ("P(c|b=1)", c20["pc1_b1"], 2.0 / 3.0),
        ("P(c'|c)", c20["p_pers"], 5.0 / 6.0),
    ]
    slot3 = gw / len(bars)
    for idx, (lab, emp, ex) in enumerate(bars):
        cx = gx + (idx + 0.5) * slot3
        bw = slot3 * 0.34
        h_emp = (emp / cy_max) * gh
        h_ex = (ex / cy_max) * gh
        lines.append(f'<rect x="{cx - bw - 1:.1f}" y="{gy + gh - h_emp:.1f}" width="{bw:.1f}" height="{h_emp:.1f}" fill="#58a6ff"/>')
        lines.append(f'<rect x="{cx + 1:.1f}" y="{gy + gh - h_ex:.1f}" width="{bw:.1f}" height="{h_ex:.1f}" fill="#3fb950" fill-opacity="0.78"/>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy+gh+14}" text-anchor="middle">{lab}</text>')
        lines.append(f'<text class="tick" x="{cx:.1f}" y="{gy + gh - max(h_emp, h_ex) - 4:.1f}" text-anchor="middle" fill="#c9d1d9">{emp:.3f}</text>')

    lx, ly_box = gx + 10, gy + 14
    lines.append(f'<rect x="{lx-6}" y="{ly_box-12}" width="174" height="40" fill="#0d1117" fill-opacity="0.82" stroke="#30363d" rx="4"/>')
    lines.append(f'<rect x="{lx}" y="{ly_box-9}" width="12" height="9" fill="#58a6ff"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly_box}">Collatz 10^24 (j=20)</text>')
    lines.append(f'<rect x="{lx}" y="{ly_box+7}" width="12" height="9" fill="#3fb950" fill-opacity="0.78"/>')
    lines.append(f'<text class="leg" x="{lx+18}" y="{ly_box+16}">Exact 4-state Markov</text>')

    lines.append("</svg>")
    OUT_SVG.write_text("\n".join(lines), encoding="utf-8")
    ET.parse(OUT_SVG)
    print(f"\nWrote & validated SVG: {OUT_SVG}")


def main():
    lyap, prec, carry = load_data()
    print_report(lyap, prec, carry)
    build_svg(lyap, prec, carry)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Topic 40 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic40_variance_carry_3nm1_raw.csv")
OUT_SVG = Path("data/variance_carry_3nm1.svg")

var_rows = []
carry_row = None
tail_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "STEP_VAR":
            var_rows.append((row["label"], float(row["col1"]), float(row["col2"])))
        elif sec == "CARRY_FRAC":
            carry_row = (int(row["param"]), float(row["col1"]))
        elif sec == "TAIL_3NM1":
            tail_rows.append((int(row["label"][1:]), float(row["col2"]), float(row["col3"])))

xs = [math.log(r) for r, _, _ in tail_rows]
ys = [math.log(p) for _, p, _ in tail_rows]
mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
alpha_3nm1 = -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
print(f"3n-1 Peak-Tail alpha = {alpha_3nm1:.5f}")

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 40: Step-Drift Variance 2(ln 2)^2, Carry-Bit Fraction &amp; 3n-1 Peak Tail</text>',
]

# Panel 1: Step Variance
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Step Variance Var(X_t) vs 0.960906</text>')
for idx, (lbl, v_emp, v_theo) in enumerate(var_rows):
    bx = px1 + 35 + idx * 95
    bw = 55
    bh = (v_emp / 1.1) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{v_emp:.5f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Carry-Bit Fraction
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: 3n+1 Carry-Bit Fraction (10^24)</text>')
lines.append(f'<text x="{px2+20}" y="{py2+95}" fill="#3fb950" font-size="13" font-weight="bold">{carry_row[0]:,} bulk steps (200k odds)</text>')
lines.append(f'<text x="{px2+20}" y="{py2+125}" fill="#e6edf3" font-size="12">Mean Carry Fraction = {carry_row[1]:.6f}</text>')
lines.append(f'<text x="{px2+20}" y="{py2+150}" fill="#8b949e" font-size="12">Random-Bit Reference = 0.500000</text>')

# Panel 3: 3n-1 Peak Tail R * P(M/n > R)
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n-1 R*P(M/n &gt; R) (alpha={alpha_3nm1:.4f})</text>')
for idx, (r_val, p, rp) in enumerate(tail_rows):
    bx = px3 + 22 + idx * 58
    bw = 38
    bh = (rp / 3.0) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{rp:.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">R={r_val}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

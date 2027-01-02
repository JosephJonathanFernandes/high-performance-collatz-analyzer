#!/usr/bin/env python3
"""Topic 43 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic43_parity_quantiles_7n1_raw.csv")
OUT_SVG = Path("data/parity_quantiles_7n1.svg")

acf_rows = []
q_rows = []
g7_row = None

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "PARITY_ACF":
            acf_rows.append((row["label"], float(row["col1"]), float(row["col2"])))
        elif sec == "QUANTILES":
            q_rows.append((row["label"], int(row["col1"]), int(row["col2"]), int(row["col3"]), int(row["col4"]), float(row["col5"])))
        elif sec == "GROWTH_7N1":
            g7_row = (int(row["param"]), float(row["col1"]), float(row["col2"]), float(row["col3"]), float(row["col4"]))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 43: Binary Parity ACF (10^24), Stopping-Time Quantiles &amp; 7n+1 Growth</text>',
]

# Panel 1: Binary Parity ACF
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Binary Parity ACF (10^24)</text>')
for idx, (lbl, rho, p) in enumerate(acf_rows):
    bx = px1 + 25 + idx * 72
    bw = 46
    bh = (rho / 0.015) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{rho:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Quantiles Q10, Q50, Q90
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: (Q90 - Q10) / sqrt(ln N) ~ 16.0</text>')
for idx, (lbl, q10, q50, q90, q99, iqrs) in enumerate(q_rows):
    bx = px2 + 25 + idx * 72
    bw = 46
    bh = (iqrs / 18.0) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{iqrs:.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 3: 7n+1 Growth Rate
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 7n+1 Growth Rate (10^12, K=60)</text>')
lines.append(f'<text x="{px3+20}" y="{py3+85}" fill="#f0883e" font-size="13" font-weight="bold">{g7_row[0]:,} orbits (K=60 steps)</text>')
lines.append(f'<text x="{px3+20}" y="{py3+115}" fill="#e6edf3" font-size="12">Empirical mu7 = {g7_row[1]:+.6f} (theo {g7_row[3]:+.6f})</text>')
lines.append(f'<text x="{px3+20}" y="{py3+140}" fill="#e6edf3" font-size="12">Empirical sd7 = {g7_row[2]:.6f} (theo {g7_row[4]:.6f})</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

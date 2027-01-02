#!/usr/bin/env python3
"""Topic 41 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic41_3adic_decoupling_5n1_raw.csv")
OUT_SVG = Path("data/3adic_decoupling_5n1.svg")

v3_rows = []
dec_row = None
g5_row = None

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "V3_GEOM":
            v3_rows.append((row["label"], float(row["col2"]), float(row["col3"]), float(row["col4"])))
        elif sec == "DECOUPLE":
            dec_row = (int(row["param"]), int(row["col1"]), float(row["col2"]), float(row["col3"]))
        elif sec == "GROWTH_5N1":
            g5_row = (int(row["param"]), float(row["col1"]), float(row["col2"]), float(row["col3"]), float(row["col4"]))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 41: 3-Adic Valuations (10^24), Mod-3 / 2-Adic Decoupling &amp; 5n+1 Growth</text>',
]

# Panel 1: 3-Adic Valuations
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: v3(n-1) vs v3(n+1) at 10^24</text>')
for idx, (lbl, p1, p2, pt) in enumerate(v3_rows):
    bx = px1 + 25 + idx * 72
    bw = 22
    h1 = (p1 / 0.7) * (ph - 40)
    h2 = (p2 / 0.7) * (ph - 40)
    lines.append(f'<rect x="{bx}" y="{py1+ph-h1:.1f}" width="{bw}" height="{h1:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<rect x="{bx+bw+2}" y="{py1+ph-h2:.1f}" width="{bw}" height="{h2:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Mod-3 / 2-Adic Decoupling
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Mod-3 / 2-Adic Decoupling (10^24)</text>')
lines.append(f'<text x="{px2+20}" y="{py2+85}" fill="#3fb950" font-size="13" font-weight="bold">30.50M bulk steps (200k odds)</text>')
lines.append(f'<text x="{px2+20}" y="{py2+115}" fill="#e6edf3" font-size="12">P(v2=1 | n&#8801;1 mod 3) = {dec_row[2]:.6f}</text>')
lines.append(f'<text x="{px2+20}" y="{py2+140}" fill="#e6edf3" font-size="12">P(v2=1 | n&#8801;2 mod 3) = {dec_row[3]:.6f}</text>')
lines.append(f'<text x="{px2+20}" y="{py2+165}" fill="#8b949e" font-size="12">Exact i.i.d. = 0.500000</text>')

# Panel 3: 5n+1 Growth Rate
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 5n+1 Growth Rate (10^12, K=100)</text>')
lines.append(f'<text x="{px3+20}" y="{py3+85}" fill="#f0883e" font-size="13" font-weight="bold">{g5_row[0]:,} orbits (K=100 steps)</text>')
lines.append(f'<text x="{px3+20}" y="{py3+115}" fill="#e6edf3" font-size="12">Empirical mu5 = {g5_row[1]:+.6f} (theo {g5_row[3]:+.6f})</text>')
lines.append(f'<text x="{px3+20}" y="{py3+140}" fill="#e6edf3" font-size="12">Empirical sd5 = {g5_row[2]:.6f} (theo {g5_row[4]:.6f})</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

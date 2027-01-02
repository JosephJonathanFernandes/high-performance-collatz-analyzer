#!/usr/bin/env python3
"""Topic 42 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic42_tree_v2_5nd_raw.csv")
OUT_SVG = Path("data/tree_v2_5nd.svg")

tree_row = None
v2_rows = []
g5_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "REVTREE":
            tree_row = (int(row["param"]), float(row["col2"]), float(row["col3"]), float(row["col4"]))
        elif sec == "EXTREME_V2":
            v2_rows.append((int(row["label"][1:]), float(row["col2"]), float(row["col3"])))
        elif sec == "GROWTH_5ND":
            g5_rows.append((row["label"], float(row["col1"]), float(row["col2"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 42: Reverse-Tree Mod-3 Split, Extreme 2-Adic Contractions (10^24) &amp; 5n+d Universality</text>',
]

# Panel 1: Reverse Tree
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Reverse Tree Mod-3 Split (n &lt;= 10^7)</text>')
for idx, (lbl, val) in enumerate([("0(3) leaf", tree_row[1]), ("1(3)", tree_row[2]), ("2(3)", tree_row[3])]):
    bx = px1 + 35 + idx * 95
    bw = 55
    bh = (val / 0.4) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{val:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Extreme v2 at 10^24
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Extreme v2 (v=8..16) at 10^24</text>')
pts = []
for v, pe, pt in v2_rows:
    x = px2 + (v - 8) / 8.0 * pw
    y = py2 + ph - (math.log2(pe) - (-17)) / 10.0 * ph
    pts.append(f"{x:.1f},{y:.1f}")
lines.append(f'<polyline fill="none" stroke="#3fb950" stroke-width="2.5" points="{" ".join(pts)}"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">v2 in {{8, 10, 12, 14, 16}} (exact 2^-v)</text>')

# Panel 3: 5n+d Growth Rate
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 5n+d Growth Rate mu5 (10^12, K=100)</text>')
for idx, (lbl, mu, sd) in enumerate(g5_rows):
    bx = px3 + 25 + idx * 72
    bw = 46
    bh = (mu / 0.28) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{mu:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

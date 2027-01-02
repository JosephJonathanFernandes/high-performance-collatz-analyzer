#!/usr/bin/env python3
"""Topic 49 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic49_binary_mod3_cv_raw.csv")
OUT_SVG = Path("data/binary_mod3_cv.svg")

bin_rows = []
m3_rows = []
cv_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "BIN_H":
            bin_rows.append((row["label"], float(row["col1"])))
        elif sec == "MOD3_AN1":
            m3_rows.append((row["label"], float(row["col1"]), float(row["col2"]), float(row["col3"])))
        elif sec == "CV_SCALE":
            cv_rows.append((row["label"], float(row["col1"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 49: Binary Parity Entropy (10^24), (3n+1,5n+1,7n+1) Mod-3 Law &amp; Stopping-Time CV</text>',
]

# Panel 1: Binary Entropy
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Binary Entropy H_L/L = 1.000 (10^24)</text>')
for idx, (lbl, hv) in enumerate(bin_rows):
    bx = px1 + 25 + idx * 72
    bw = 46
    bh = (hv / 1.15) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{hv:.5f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Mod-3 Law
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: (3n+1,5n+1,7n+1) Mod-3 Law (10^12)</text>')
for idx, (lbl, p0, p1, p2) in enumerate(m3_rows):
    y_txt = py2 + 65 + idx * 70
    lines.append(f'<text x="{px2+20}" y="{y_txt}" fill="#f0883e" font-size="13" font-weight="bold">{lbl}</text>')
    lines.append(f'<text x="{px2+20}" y="{y_txt+22}" fill="#e6edf3" font-size="12">P(0,1,2 mod 3) = ({p0:.4f}, {p1:.4f}, {p2:.4f})</text>')

# Panel 3: CV(K)
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: Stopping-Time CV(K) (10^6-&gt;10^24)</text>')
for idx, (lbl, cv) in enumerate(cv_rows):
    bx = px3 + 25 + idx * 72
    bw = 46
    bh = (cv / 0.5) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{cv:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

#!/usr/bin/env python3
"""Topic 50 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic50_mgf_skew_benford_raw.csv")
OUT_SVG = Path("data/mgf_skew_benford.svg")

mgf_rows = []
skew_rows = []
ben_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "MGF":
            mgf_rows.append((row["label"], float(row["col1"]), float(row["col2"])))
        elif sec == "SKEW_SCALE":
            skew_rows.append((row["label"], float(row["col1"]), float(row["col2"])))
        elif sec == "BENFORD_AN1":
            ben_rows.append((row["label"], float(row["col1"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 50: 2-Adic MGF E[e^(t*v)] (10^24), Skewness Scaling &amp; (3n+1,5n+1,7n+1) Benford</text>',
]

# Panel 1: MGF
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: 2-Adic MGF E[e^(t*v)] (10^24)</text>')
for idx, (lbl, me, mt) in enumerate(mgf_rows):
    bx = px1 + 22 + idx * 58
    bw = 38
    bh = (me / 5.2) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{me:.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{lbl}</text>')

# Panel 2: Skewness Scaling
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: gamma1 * sqrt(ln N) (10^6-&gt;10^24)</text>')
for idx, (lbl, sk, sks) in enumerate(skew_rows):
    bx = px2 + 25 + idx * 72
    bw = 46
    bh = (sks / 4.5) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{sks:.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 3: Benford TV
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: (3n+1,5n+1,7n+1) Benford TV (10^12)</text>')
for idx, (lbl, tv) in enumerate(ben_rows):
    bx = px3 + 35 + idx * 95
    bw = 55
    bh = (tv / 0.0055) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{tv:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

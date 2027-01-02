#!/usr/bin/env python3
"""Topic 38 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic38_extremes_benford_acf_raw.csv")
OUT_SVG = Path("data/extremes_3nd_benford_acf.svg")

ext_rows = []
ben_rows = []
acf_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "EXTREMES":
            ext_rows.append((row["label"], int(row["col1"]), int(row["col2"]), float(row["col3"]), float(row["col4"])))
        elif sec == "BENFORD_3ND":
            ben_rows.append((row["label"], float(row["col1"])))
        elif sec == "ACF":
            acf_rows.append((row["label"], float(row["col1"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 38: Stopping-Time Extremes (10^6-&gt;10^24), 3n+d Benford Universality &amp; Valuation ACF</text>',
]

# Panel 1: Extremes K_min/lnN and K_max/lnN
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Extremal Envelope K / ln(N)</text>')
exps = [6, 12, 18, 24]
pts_max = " ".join(f"{px1+(e-6)/18*pw:.1f},{py1+ph-(r[4]/16.5)*ph:.1f}" for e, r in zip(exps, ext_rows))
pts_min = " ".join(f"{px1+(e-6)/18*pw:.1f},{py1+ph-(r[3]/16.5)*ph:.1f}" for e, r in zip(exps, ext_rows))
lines.append(f'<polyline fill="none" stroke="#f0883e" stroke-width="2.5" points="{pts_max}"/>')
lines.append(f'<polyline fill="none" stroke="#58a6ff" stroke-width="2.5" points="{pts_min}"/>')
lines.append(f'<text x="{px1+12}" y="{py1+20}" fill="#f0883e" font-size="11">K_max/ln(N) (15.30 -&gt; 9.24)</text>')
lines.append(f'<text x="{px1+12}" y="{py1+36}" fill="#58a6ff" font-size="11">K_min/ln(N) (0.13 -&gt; 1.08)</text>')
lines.append(f'<text x="{px1+pw/2}" y="{py1+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Scale (10^6 to 10^24, 200k odds/scale)</text>')

# Panel 2: 3n+d Benford TV
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: 3n+d Benford TV Distance (10^16)</text>')
for idx, (lbl, tv) in enumerate(ben_rows):
    bx = px2 + 22 + idx * 58
    bw = 38
    bh = (tv / 0.0006) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{tv:.5f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{lbl}</text>')

# Panel 3: ACF(1..5)
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: Valuation ACF rho(tau) at 10^24</text>')
for idx, (lbl, rho) in enumerate(acf_rows):
    bx = px3 + 22 + idx * 58
    bw = 38
    bh = (abs(rho) / 0.035) * (ph - 40)
    by = py3 + 20
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by+bh+14:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{rho:+.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

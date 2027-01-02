#!/usr/bin/env python3
"""Topic 45 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic45_moments_fano_3nmd_raw.csv")
OUT_SVG = Path("data/moments_fano_3nmd.svg")

v2_row = None
fano_rows = []
drift_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "V2_MOMENTS":
            v2_row = (int(row["param"]), float(row["col1"]), float(row["col2"]), float(row["col3"]))
        elif sec == "FANO":
            fano_rows.append((row["label"], float(row["col1"]), float(row["col2"])))
        elif sec == "DRIFT_3NMD":
            drift_rows.append((row["label"], float(row["col1"]), float(row["col2"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 45: 2-Adic Moments (10^24), Wald Fano Factor Var(K)/E[K] &amp; 3n-d Bulk Drift</text>',
]

# Panel 1: V2 Moments
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: 2-Adic Moments at 10^24</text>')
lines.append(f'<text x="{px1+20}" y="{py1+80}" fill="#58a6ff" font-size="13" font-weight="bold">{v2_row[0]:,} bulk steps (200k odds)</text>')
lines.append(f'<text x="{px1+20}" y="{py1+110}" fill="#e6edf3" font-size="12">E[v] = {v2_row[1]:.6f} (exact 2.000000)</text>')
lines.append(f'<text x="{px1+20}" y="{py1+135}" fill="#e6edf3" font-size="12">Var(v) = {v2_row[2]:.6f} (exact 2.000000)</text>')
lines.append(f'<text x="{px1+20}" y="{py1+160}" fill="#3fb950" font-size="12">E[2^-v] = {v2_row[3]:.6f} (exact 1/3)</text>')

# Panel 2: Wald Fano Factor
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Wald Fano Var(K)/E[K] -&gt; 11.6106</text>')
for idx, (lbl, fano, tf) in enumerate(fano_rows):
    bx = px2 + 25 + idx * 72
    bw = 46
    bh = ((fano - 10.0) / 2.0) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{fano:.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 3: 3n-d Bulk Drift
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n-d Bulk Drift (10^12, theo -0.2877)</text>')
for idx, (lbl, mu, tm) in enumerate(drift_rows):
    bx = px3 + 25 + idx * 72
    bw = 46
    bh = (abs(mu) / 0.34) * (ph - 40)
    by = py3 + 20
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by+bh+14:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{mu:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

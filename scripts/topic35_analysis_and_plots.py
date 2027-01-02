#!/usr/bin/env python3
"""Topic 35 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic35_modp_coalescence_3nd_raw.csv")
OUT_SVG = Path("data/modp_coalescence_3nd.svg")

modp_rows = []
coal_rows = []
mod3_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "MODP":
            modp_rows.append((row["label"], int(row["col1"]), float(row["col2"]), float(row["col3"])))
        elif sec == "COALESCE":
            coal_rows.append((row["label"], int(row["col1"]), float(row["col2"]), float(row["col3"])))
        elif sec == "MOD3_3ND":
            mod3_rows.append((row["label"], int(row["col1"]), float(row["col2"]), float(row["col3"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 35: Mod-p Equidistribution (10^24), Orbit Coalescence &amp; 3n+d Mod-3 Flip</text>',
]

# Panel 1: Mod-p z-scores
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Mod-p Uniformity z-Score (30.6M steps)</text>')
y0 = py1 + ph / 2
lines.append(f'<line x1="{px1}" y1="{y0:.1f}" x2="{px1+pw}" y2="{y0:.1f}" stroke="#8b949e" stroke-dasharray="4,4"/>')
for idx, (lbl, df, chi2, z) in enumerate(modp_rows):
    bx = px1 + 30 + idx * 70
    bw = 44
    by = y0 - (z / 3.0) * (ph / 2 - 20)
    bh = abs(by - y0)
    top = min(by, y0)
    lines.append(f'<rect x="{bx}" y="{top:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{top-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">z={z:+.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Coalescence above 10^3
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Bulk Coalescence (&gt;10^3, 50k pairs)</text>')
for idx, (lbl, cnt, frac, mlog) in enumerate(coal_rows):
    bx = px2 + 35 + idx * 95
    bw = 55
    pct = frac * 100.0
    bh = (pct / 0.8) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{pct:.2f}%</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 3: 3n+d Mod-3 Flip
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n+d Mod-3 (1/3, 2/3) Flip (10^16)</text>')
for idx, (lbl, dmod3, p1, p2) in enumerate(mod3_rows):
    bx = px3 + 22 + idx * 58
    bw = 38
    bh = p1 * (ph - 40)
    by = py3 + ph - bh
    col = "#58a6ff" if dmod3 == 1 else "#f0883e"
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{p1:.3f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

#!/usr/bin/env python3
"""Topic 33 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic33_clt_entropy_basin_raw.csv")
OUT_SVG = Path("data/clt_entropy_basin.svg")

clt_rows = []
ent_rows = []
basin_row = None

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "CLT":
            clt_rows.append((
                row["label"], float(row["col1"]), float(row["col2"]),
                float(row["col3"]), float(row["col4"])
            ))
        elif sec == "ENTROPY":
            ent_rows.append((row["label"], int(row["param"]), float(row["col1"]), float(row["col2"])))
        elif sec == "BASIN_3NM1":
            basin_row = (int(row["param"]), int(row["col1"]), int(row["col2"]), int(row["col3"]), int(row["col4"]))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 33: Stopping-Time CLT, 2-Adic Mutual Information &amp; 3n-1 Cycle Basins</text>',
]

# Panel 1: CLT Skewness & Excess Kurtosis across 10^6 -> 10^24
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Stopping-Time Skewness &amp; Kurtosis</text>')

exps = [6, 12, 18, 24]
def map1(e, val):
    x = px1 + (e - 6) / 18.0 * pw
    y = py1 + ph - (val / 0.8) * ph
    return x, y

pts_sk = " ".join(f"{map1(e, r[3])[0]:.1f},{map1(e, r[3])[1]:.1f}" for e, r in zip(exps, clt_rows))
pts_ku = " ".join(f"{map1(e, r[4])[0]:.1f},{map1(e, r[4])[1]:.1f}" for e, r in zip(exps, clt_rows))
lines.append(f'<polyline fill="none" stroke="#58a6ff" stroke-width="2.5" points="{pts_sk}"/>')
lines.append(f'<polyline fill="none" stroke="#f0883e" stroke-width="2.5" points="{pts_ku}"/>')
lines.append(f'<text x="{px1+12}" y="{py1+20}" fill="#58a6ff" font-size="11">Skewness (0.645 -&gt; 0.517)</text>')
lines.append(f'<text x="{px1+12}" y="{py1+36}" fill="#f0883e" font-size="11">Excess Kurtosis (0.417 -&gt; 0.445)</text>')
lines.append(f'<text x="{px1+pw/2}" y="{py1+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Scale (10^6 to 10^24, 200k odds/scale)</text>')

# Panel 2: Mutual Information I(v_t; v_{t+1})
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: 2-Adic Bulk Entropy &amp; Mutual Info</text>')
for idx, (lbl, pairs, hv, imut) in enumerate(ent_rows):
    y_txt = py2 + 70 + idx * 90
    lines.append(f'<text x="{px2+20}" y="{y_txt}" fill="#58a6ff" font-size="13" font-weight="bold">{lbl} ({pairs:,} pairs)</text>')
    lines.append(f'<text x="{px2+20}" y="{y_txt+22}" fill="#e6edf3" font-size="12">H(v) = {hv:.6f} bits (8-bin max ~1.984)</text>')
    lines.append(f'<text x="{px2+20}" y="{y_txt+42}" fill="#3fb950" font-size="12">I(v_t; v_{{t+1}}) = {imut:.6f} bits</text>')
lines.append(f'<text x="{px2+pw/2}" y="{py2+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Exact i.i.d. Geom(1/2) in bulk (I &lt; 3e-6 bits)</text>')

# Panel 3: 3n-1 Cycle Basins
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n-1 Cycle Basins (100k odds at 10^6)</text>')

tot, c1, c5, c17, _ = basin_row
bars = [("Cycle {1}", c1 / tot * 100, "#58a6ff"), ("Cycle {5,7}", c5 / tot * 100, "#f0883e"), ("Cycle {17}", c17 / tot * 100, "#3fb950")]
for idx, (name, pct, col) in enumerate(bars):
    bx = px3 + 35 + idx * 95
    bw = 55
    bh = (pct / 45.0) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="11" text-anchor="middle">{pct:.2f}%</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{name}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

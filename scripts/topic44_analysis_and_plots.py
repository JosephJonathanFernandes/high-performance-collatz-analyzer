#!/usr/bin/env python3
"""Topic 44 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic44_tv_k_ratio_3nm1_raw.csv")
OUT_SVG = Path("data/tv_k_ratio_3nm1.svg")

scale_rows = []
drift_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "SCALE_TV":
            scale_rows.append((row["label"], float(row["col1"]), float(row["col2"]), float(row["col3"])))
        elif sec == "DRIFT_CMP":
            drift_rows.append((row["label"], int(row["param"]), float(row["col1"]), float(row["col2"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 44: 2-Adic TV Convergence, E[K]/ln(N) Scaling &amp; 3n-1 vs 3n+1 Bulk Drift</text>',
]

# Panel 1: TV Distance
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: 2-Adic TV Distance (10^6-&gt;10^24)</text>')
for idx, (lbl, tv, kr, tr) in enumerate(scale_rows):
    bx = px1 + 25 + idx * 72
    bw = 46
    bh = (tv / 0.021) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{tv:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: E[K]/ln(N)
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: E[K]/ln(N) -&gt; 3.47606</text>')
for idx, (lbl, tv, kr, tr) in enumerate(scale_rows):
    bx = px2 + 25 + idx * 72
    bw = 46
    bh = ((kr - 3.3) / 0.45) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{kr:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 3: 3n+1 vs 3n-1 Bulk Drift
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n+1 vs 3n-1 Bulk Drift (10^12)</text>')
for idx, (lbl, steps, mu, theo) in enumerate(drift_rows):
    y_txt = py3 + 90 + idx * 75
    lines.append(f'<text x="{px3+20}" y="{y_txt}" fill="#f0883e" font-size="13" font-weight="bold">{lbl} ({steps:,} bulk steps)</text>')
    lines.append(f'<text x="{px3+20}" y="{y_txt+24}" fill="#e6edf3" font-size="12">mu_step = {mu:.6f} (theo {theo:.6f})</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

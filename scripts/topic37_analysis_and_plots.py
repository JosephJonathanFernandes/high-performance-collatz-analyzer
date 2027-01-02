#!/usr/bin/env python3
"""Topic 37 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic37_benford_runs_glide_raw.csv")
OUT_SVG = Path("data/benford_runs_glide.svg")

benford_rows = []
run_rows = []
glide_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "BENFORD":
            benford_rows.append((int(row["label"][1:]), float(row["col2"]), float(row["col3"])))
        elif sec == "RUNLEN":
            run_rows.append((int(row["label"][1:]), float(row["col2"]), float(row["col3"]), float(row["col4"])))
        elif sec == "GLIDE_3ND":
            glide_rows.append((row["label"], float(row["col2"]), float(row["col3"])))

tv_benford = 0.5 * sum(abs(pe - pt) for _, pe, pt in benford_rows)
print(f"Benford TV distance (30.6M steps at 10^24): {tv_benford:.6f}")

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 37: Benford&#39;s Law (10^24), Up/Down Run-Length Law &amp; 3n+d Glide Universality</text>',
]

# Panel 1: Benford's Law
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Benford&#39;s Law at 10^24 (TV={tv_benford:.5f})</text>')
for idx, (d, pe, pt) in enumerate(benford_rows):
    bx = px1 + 14 + idx * 33
    bw = 22
    bh = (pe / 0.34) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{d}</text>')

# Panel 2: Run-Length Law
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Up/Down Run Lengths (E[L]={run_rows[0][3]:.3f})</text>')
for idx, (L, pe, pt, _) in enumerate(run_rows):
    bx = px2 + 22 + idx * 48
    bw = 32
    bh = (pe / 0.55) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{pe:.3f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">L={L}</text>')

# Panel 3: 3n+d Glide Universality
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n+d Mean Glide E[G(n)] (10^16)</text>')
for idx, (lbl, eg, pg1) in enumerate(glide_rows):
    bx = px3 + 22 + idx * 58
    bw = 38
    bh = (eg / 4.2) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{eg:.2f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

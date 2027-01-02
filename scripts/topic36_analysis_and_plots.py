#!/usr/bin/env python3
"""Topic 36 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic36_glide_survival_3nm1_raw.csv")
OUT_SVG = Path("data/glide_survival_3nm1.svg")

glide_rows = []
surv_rows = []
geom_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "GLIDE":
            glide_rows.append((row["label"], float(row["col1"]), float(row["col2"]), int(row["col3"]), int(row["col4"])))
        elif sec == "SURVIVAL":
            t_val = int(row["label"][1:])
            surv_rows.append((t_val, float(row["col2"])))
        elif sec == "GEOM_3NM1":
            v_val = int(row["label"][1:])
            geom_rows.append((v_val, float(row["col2"]), float(row["col3"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 36: Glide-Time Scale Invariance, 10^24 Survival Tail &amp; 3n-1 Bulk Geom(1/2)</text>',
]

# Panel 1: Glide-Time Summary
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Glide-Time G(n) Scale Invariance</text>')
for idx, (lbl, mg, fg1, p99, mx) in enumerate(glide_rows):
    y_txt = py1 + 65 + idx * 105
    lines.append(f'<text x="{px1+20}" y="{y_txt}" fill="#58a6ff" font-size="13" font-weight="bold">{lbl} (200k odds)</text>')
    lines.append(f'<text x="{px1+20}" y="{y_txt+22}" fill="#e6edf3" font-size="12">E[G(n)] = {mg:.5f} | P(G=1) = {fg1:.5f}</text>')
    lines.append(f'<text x="{px1+20}" y="{y_txt+42}" fill="#3fb950" font-size="12">P99 = {p99} | Max = {mx}</text>')
lines.append(f'<text x="{px1+pw/2}" y="{py1+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Scale-invariant glide distribution (10^16 vs 10^24)</text>')

# Panel 2: 10^24 Survival Tail P(K > T)
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: 10^24 Stopping-Time Survival P(K &gt; T)</text>')
pts_s = []
for t_val, p in surv_rows:
    x = px2 + (t_val - 150) / 200.0 * pw
    lp = math.log10(p)
    y = py2 + ph - (lp - (-2.6)) / 2.6 * ph
    pts_s.append(f"{x:.1f},{y:.1f}")
lines.append(f'<polyline fill="none" stroke="#f0883e" stroke-width="2.5" points="{" ".join(pts_s)}"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Threshold T (150 to 350, log10 P(K &gt; T))</text>')

# Panel 3: 3n-1 Bulk Geom(1/2)
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n-1 Bulk Valuations (8.89M steps)</text>')
for idx, (v_val, p_emp, p_theo) in enumerate(geom_rows):
    bx = px3 + 22 + idx * 48
    bw = 32
    bh = (p_emp / 0.55) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{p_emp:.3f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">v={v_val}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

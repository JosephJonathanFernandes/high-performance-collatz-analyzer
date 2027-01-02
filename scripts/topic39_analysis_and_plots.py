#!/usr/bin/env python3
"""Topic 39 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic39_hamming_clt_mod12_raw.csv")
OUT_SVG = Path("data/hamming_clt_mod12.svg")

ham_row = None
mod12_rows = []
clt_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "HAMMING":
            ham_row = (int(row["param"]), float(row["col1"]), float(row["col2"]), float(row["col3"]))
        elif sec == "MOD12":
            mod12_rows.append((row["label"], float(row["col2"]), float(row["col3"])))
        elif sec == "CLT_3ND":
            clt_rows.append((row["label"], float(row["col1"]), float(row["col2"]), float(row["col3"]), float(row["col4"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 39: Hamming-Weight Drift (10^24), Mod-12 Joint Law &amp; 3n+d Cycle Trapping</text>',
]

# Panel 1: Hamming-Weight Drift
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Hamming-Weight Drift (10^24)</text>')
tot, mdp, sddp, tdp = ham_row
lines.append(f'<text x="{px1+20}" y="{py1+80}" fill="#58a6ff" font-size="13" font-weight="bold">30.6M bulk steps (200k odds)</text>')
lines.append(f'<text x="{px1+20}" y="{py1+110}" fill="#e6edf3" font-size="12">Empirical E[d_pop] = {mdp:.6f} bits/step</text>')
lines.append(f'<text x="{px1+20}" y="{py1+135}" fill="#3fb950" font-size="12">Exact -0.5*log2(4/3) = {tdp:.6f} bits/step</text>')
lines.append(f'<text x="{px1+20}" y="{py1+160}" fill="#8b949e" font-size="12">Step SD = {sddp:.4f} bits</text>')

# Panel 2: Mod-12 Joint Law
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Mod-12 Joint Stationary Law (10^24)</text>')
for idx, (lbl, p_emp, p_theo) in enumerate(mod12_rows):
    bx = px2 + 25 + idx * 72
    bw = 46
    bh = (p_emp / 0.38) * (ph - 40)
    by = py2 + ph - bh
    col = "#58a6ff" if p_theo < 0.25 else "#f0883e"
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{p_emp:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">n&#8801;{lbl[1:]}(12)</text>')

# Panel 3: 3n+d Mean Stopping Time (Cycle Trapping)
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n+d Mean Steps E[K] (10^16, cap=1000)</text>')
for idx, (lbl, mk, sk, skew, kurt) in enumerate(clt_rows):
    bx = px3 + 22 + idx * 58
    bw = 38
    bh = (mk / 780.0) * (ph - 40)
    by = py3 + ph - bh
    col = "#3fb950" if mk < 200 else "#f85149"
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{mk:.0f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

#!/usr/bin/env python3
"""Topic 46 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic46_kl_drift_gap_raw.csv")
OUT_SVG = Path("data/kl_drift_gap_3nm1.svg")

kl_rows = []
m12_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "KL_GAP":
            kl_rows.append((row["label"], float(row["col1"]), float(row["col2"]), float(row["col3"]), float(row["col4"])))
        elif sec == "MOD12_3NM1":
            m12_rows.append((row["label"], float(row["col2"]), float(row["col3"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 46: 2-Adic KL Divergence (10^6-&gt;10^24), Step-vs-Traj Drift Gap &amp; 3n-1 Mod-12 Flip</text>',
]

# Panel 1: KL Divergence
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: 2-Adic KL Divergence (bits)</text>')
for idx, (lbl, kl, ms, mt, gap) in enumerate(kl_rows):
    bx = px1 + 25 + idx * 72
    bw = 46
    bh = (kl / 0.006) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="9" text-anchor="middle">{kl:.1e}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Step-vs-Traj Drift Gap
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: mu_step - mu_traj Gap -&gt; 0</text>')
for idx, (lbl, kl, ms, mt, gap) in enumerate(kl_rows):
    bx = px2 + 25 + idx * 72
    bw = 46
    bh = (gap / 0.08) * (ph - 40)
    by = py2 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#3fb950" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{gap:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py2+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 3: 3n-1 Mod-12 Flip
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n-1 Mod-12 Flip (1/3, 1/6, 1/3, 1/6)</text>')
for idx, (lbl, p_emp, p_theo) in enumerate(m12_rows):
    bx = px3 + 25 + idx * 72
    bw = 46
    bh = (p_emp / 0.38) * (ph - 40)
    by = py3 + ph - bh
    col = "#f0883e" if p_theo > 0.25 else "#58a6ff"
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{p_emp:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">n&#8801;{lbl[1:]}(12)</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

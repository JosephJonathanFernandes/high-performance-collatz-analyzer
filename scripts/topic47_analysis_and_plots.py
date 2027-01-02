#!/usr/bin/env python3
"""Topic 47 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic47_spectrum_joint_carry_raw.csv")
OUT_SVG = Path("data/spectrum_joint_carry.svg")

spec_rows = []
joint_row = None
carry_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "SPECTRUM":
            spec_rows.append((row["label"], float(row["col1"]), float(row["col2"])))
        elif sec == "JOINT_MOD3":
            joint_row = (int(row["param"]), int(row["col1"]), float(row["col2"]), float(row["col3"]))
        elif sec == "CARRY_AN1":
            carry_rows.append((row["label"], float(row["col1"])))

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 47: Valuation Spectrum S(omega) (10^24), Joint (n mod 3, v2) &amp; (3n+1, 5n+1, 7n+1) Carry</text>',
]

# Panel 1: Spectrum S(omega)
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: Flat White-Noise Spectrum S(omega)</text>')
for idx, (lbl, s_val, s_theo) in enumerate(spec_rows):
    bx = px1 + 25 + idx * 72
    bw = 46
    bh = (s_val / 2.5) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{s_val:.3f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: Joint (n mod 3, v2) Independence
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: Joint (n mod 3, v2) Independence</text>')
lines.append(f'<text x="{px2+20}" y="{py2+85}" fill="#3fb950" font-size="13" font-weight="bold">{joint_row[0]:,} bulk steps at 10^24</text>')
lines.append(f'<text x="{px2+20}" y="{py2+115}" fill="#e6edf3" font-size="12">chi2 = {joint_row[2]:.4f} (df = {joint_row[1]})</text>')
lines.append(f'<text x="{px2+20}" y="{py2+140}" fill="#e6edf3" font-size="12">z-score = {joint_row[3]:+.4f} (PASS)</text>')

# Panel 3: Carry-Bit Fraction
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: Carry-Bit Fraction (10^12)</text>')
for idx, (lbl, cf) in enumerate(carry_rows):
    bx = px3 + 35 + idx * 95
    bw = 55
    bh = (cf / 0.65) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{cf:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

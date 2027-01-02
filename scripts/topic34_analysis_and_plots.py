#!/usr/bin/env python3
"""Topic 34 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic34_entropy_3adic_tail_raw.csv")
OUT_SVG = Path("data/entropy_3adic_3nd_tail.svg")

block_h = []
mod3_rows = []
tail_by_d = {}

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "BLOCK_H":
            block_h.append((row["label"], float(row["col1"])))
        elif sec == "MOD3_BULK":
            mod3_rows.append((row["label"], int(row["param"]), float(row["col2"]), float(row["col3"])))
        elif sec == "TAIL_3ND":
            d_lbl = row["label"]
            tail_by_d.setdefault(d_lbl, []).append((int(row["param"]), float(row["col3"]), float(row["col4"])))


def fit_alpha(pts):
    xs = [math.log(r) for r, _, _ in pts]
    ys = [math.log(p) for _, p, _ in pts]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return -slope


alphas = {d: fit_alpha(pts) for d, pts in tail_by_d.items()}
for d, a in alphas.items():
    print(f"Pillar 3 ({d}): alpha={a:.5f}")

W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 34: Block-Entropy Rate h_KS, 3-Adic (1/3, 2/3) Law &amp; 3n+d Peak-Tail Universality</text>',
]

# Panel 1: Block-entropy H(v1..vL)/L
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: 6-Bin Block Entropy H_L / L (10^24)</text>')
for idx, (lbl, hv) in enumerate(block_h):
    bx = px1 + 30 + idx * 70
    bw = 44
    bh = (hv / 2.2) * (ph - 40)
    by = py1 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#58a6ff" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{hv:.4f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py1+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')

# Panel 2: 3-Adic Bulk (1/3, 2/3)
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: 3-Adic Bulk Residue (1/3, 2/3) Law</text>')
for idx, (lbl, tot, p1, p2) in enumerate(mod3_rows):
    y_txt = py2 + 70 + idx * 90
    lines.append(f'<text x="{px2+20}" y="{y_txt}" fill="#58a6ff" font-size="13" font-weight="bold">{lbl} ({tot:,} steps, n%3=0: 0)</text>')
    lines.append(f'<text x="{px2+20}" y="{y_txt+22}" fill="#e6edf3" font-size="12">P(n &#8801; 1 mod 3) = {p1:.6f} (exact 1/3)</text>')
    lines.append(f'<text x="{px2+20}" y="{y_txt+42}" fill="#3fb950" font-size="12">P(n &#8801; 2 mod 3) = {p2:.6f} (exact 2/3)</text>')

# Panel 3: 3n+d Peak-Tail alpha
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: 3n+d Peak-Tail Exponent alpha (10^16)</text>')
for idx, (d_lbl, a) in enumerate(alphas.items()):
    bx = px3 + 22 + idx * 58
    bw = 38
    bh = (a / 1.2) * (ph - 40)
    by = py3 + ph - bh
    lines.append(f'<rect x="{bx}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="#f0883e" opacity="0.88"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{by-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{a:.3f}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="10" text-anchor="middle">{d_lbl}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

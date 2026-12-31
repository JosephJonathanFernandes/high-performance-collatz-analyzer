#!/usr/bin/env python3
"""Topic 32 analysis and 3-panel SVG plot (Python 3.12 stdlib only)."""
import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

RAW = Path("data/topic32_cylinder_martingale_raw.csv")
OUT_SVG = Path("data/cylinder_martingale_phase.svg")

cyl_16, cyl_24 = [], []
tail_16, tail_24 = [], []
phase_rows = []

with RAW.open() as f:
    for row in csv.DictReader(f):
        sec = row["section"]
        if sec == "CYLINDER":
            item = (int(row["param"]), int(row["col1"]), float(row["col2"]), float(row["col3"]))
            if row["label"] == "1e16":
                cyl_16.append(item)
            else:
                cyl_24.append(item)
        elif sec == "PEAK_TAIL":
            item = (int(row["param"]), float(row["col3"]), float(row["col4"]))
            if row["label"] == "1e16":
                tail_16.append(item)
            else:
                tail_24.append(item)
        elif sec == "PHASE":
            phase_rows.append((
                row["label"], int(row["param"]), int(row["col1"]),
                float(row["col2"]), float(row["col3"]), float(row["col4"])
            ))


def linreg(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    intercept = my - slope * mx
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return slope, intercept, r2


s16, i16, r2_16 = linreg([x[0] for x in cyl_16], [x[2] for x in cyl_16])
s24, i24, r2_24 = linreg([x[0] for x in cyl_24], [x[2] for x in cyl_24])
theo_slope = -math.log(2.0) / math.log(4.0 / 3.0)

a16, _, r2_t16 = linreg([math.log(x[0]) for x in tail_16], [math.log(x[1]) for x in tail_16])
a24, _, r2_t24 = linreg([math.log(x[0]) for x in tail_24], [math.log(x[1]) for x in tail_24])

print(f"Pillar 1 (1e16): slope={s16:.5f}, R2={r2_16:.6f} (theo={theo_slope:.5f})")
print(f"Pillar 1 (1e24): slope={s24:.5f}, R2={r2_24:.6f} (theo={theo_slope:.5f})")
print(f"Pillar 2 (1e16): alpha={-a16:.5f}, R2={r2_t16:.6f} (theo=1.00000)")
print(f"Pillar 2 (1e24): alpha={-a24:.5f}, R2={r2_t24:.6f} (theo=1.00000)")
for lbl, term, esc, pesc, mu_e, mu_t in phase_rows:
    print(f"Pillar 3 ({lbl}): term={term}, esc={esc}, p_esc={pesc:.5f}, mu_emp={mu_e:.6f}, mu_theo={mu_t:.6f}")

# Build 3-panel SVG (1200x400)
W, H = 1200, 400
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="background:#0d1117;font-family:system-ui,-apple-system,sans-serif">',
    '<text x="600" y="28" fill="#e6edf3" font-size="16" font-weight="bold" text-anchor="middle">Topic 32: 2-Adic Cylinder Law, Martingale Peak Tail (alpha=1) &amp; (3n+1, 5n+1, 7n+1) Phase Transition</text>',
]

# Panel 1: Cylinder E[K-8 | s8=s]
px1, py1, pw, ph = 60, 60, 320, 280
lines.append(f'<rect x="{px1}" y="{py1}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px1+pw/2}" y="{py1-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 1: E[K-8 | s8=s] (slope={s24:.3f}, theo={theo_slope:.3f})</text>')

s_min, s_max = 10, 24
k_min, k_max = 100, 215
def map1(s, k):
    x = px1 + (s - s_min) / (s_max - s_min) * pw
    y = py1 + ph - (k - k_min) / (k_max - k_min) * ph
    return x, y

pts16 = " ".join(f"{map1(s, k)[0]:.1f},{map1(s, k)[1]:.1f}" for s, _, k, _ in cyl_16)
pts24 = " ".join(f"{map1(s, k)[0]:.1f},{map1(s, k)[1]:.1f}" for s, _, k, _ in cyl_24)
lines.append(f'<polyline fill="none" stroke="#58a6ff" stroke-width="2" points="{pts16}"/>')
lines.append(f'<polyline fill="none" stroke="#f0883e" stroke-width="2" points="{pts24}"/>')
lines.append(f'<text x="{px1+12}" y="{py1+20}" fill="#58a6ff" font-size="11">10^16 (slope={s16:.3f})</text>')
lines.append(f'<text x="{px1+12}" y="{py1+36}" fill="#f0883e" font-size="11">10^24 (slope={s24:.3f})</text>')
lines.append(f'<text x="{px1+pw/2}" y="{py1+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Initial 8-step valuation sum s8</text>')

# Panel 2: Martingale Peak Tail R * P(M(n)/n > R)
px2, py2 = 440, 60
lines.append(f'<rect x="{px2}" y="{py2}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px2+pw/2}" y="{py2-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 2: R * P(M(n)/n &gt; R) (alpha={-a24:.4f})</text>')

lr_min, lr_max = math.log10(5), math.log10(1000)
rp_min, rp_max = 2.0, 3.0
def map2(r, rp):
    x = px2 + (math.log10(r) - lr_min) / (lr_max - lr_min) * pw
    y = py2 + ph - (rp - rp_min) / (rp_max - rp_min) * ph
    return x, y

pts_t16 = " ".join(f"{map2(r, rp)[0]:.1f},{map2(r, rp)[1]:.1f}" for r, _, rp in tail_16)
pts_t24 = " ".join(f"{map2(r, rp)[0]:.1f},{map2(r, rp)[1]:.1f}" for r, _, rp in tail_24)
lines.append(f'<polyline fill="none" stroke="#58a6ff" stroke-width="2" points="{pts_t16}"/>')
lines.append(f'<polyline fill="none" stroke="#f0883e" stroke-width="2" points="{pts_t24}"/>')
lines.append(f'<text x="{px2+12}" y="{py2+20}" fill="#58a6ff" font-size="11">10^16 (alpha={-a16:.4f})</text>')
lines.append(f'<text x="{px2+12}" y="{py2+36}" fill="#f0883e" font-size="11">10^24 (alpha={-a24:.4f})</text>')
lines.append(f'<text x="{px2+pw/2}" y="{py2+ph+22}" fill="#8b949e" font-size="11" text-anchor="middle">Peak ratio threshold R (log10 scale, 5..1000)</text>')

# Panel 3: Phase Transition mu_emp vs ln(a/4)
px3, py3 = 820, 60
lines.append(f'<rect x="{px3}" y="{py3}" width="{pw}" height="{ph}" fill="#161b22" stroke="#30363d"/>')
lines.append(f'<text x="{px3+pw/2}" y="{py3-10}" fill="#c9d1d9" font-size="12" font-weight="bold" text-anchor="middle">Pillar 3: (3n+1, 5n+1, 7n+1) Drift at 10^12</text>')

mu_min, mu_max = -0.4, 0.7
y0 = py3 + ph - (0.0 - mu_min) / (mu_max - mu_min) * ph
lines.append(f'<line x1="{px3}" y1="{y0:.1f}" x2="{px3+pw}" y2="{y0:.1f}" stroke="#8b949e" stroke-dasharray="4,4"/>')

colors = ["#3fb950", "#f85149", "#d29922"]
for idx, (lbl, term, esc, pesc, mu_e, mu_t) in enumerate(phase_rows):
    bx = px3 + 45 + idx * 95
    bw = 50
    by = py3 + ph - (mu_e - mu_min) / (mu_max - mu_min) * ph
    bh = abs(by - y0)
    top = min(by, y0)
    lines.append(f'<rect x="{bx}" y="{top:.1f}" width="{bw}" height="{bh:.1f}" fill="{colors[idx]}" opacity="0.85"/>')
    lines.append(f'<text x="{bx+bw/2}" y="{py3+ph+22}" fill="#c9d1d9" font-size="11" text-anchor="middle">{lbl}</text>')
    lines.append(f'<text x="{bx+bw/2}" y="{top-6:.1f}" fill="#e6edf3" font-size="10" text-anchor="middle">{mu_e:+.3f}</text>')

lines.append('</svg>')
OUT_SVG.write_text("\n".join(lines))
ET.parse(OUT_SVG)
print("SVG XML VALID:", OUT_SVG)

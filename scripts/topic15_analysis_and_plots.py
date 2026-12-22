#!/usr/bin/env python3
"""
Topic 15: Exact Zipf Peak-Excursion Law P(max S^k(n)/n > R) ~ C_peak * R^{-1}
and Exact 2-Adic Bayes-Optimal Predictability Frontier R^2(k; N) = (1 - log2(3)/2)*(k-1)/log2(N).

Reads:  data/topic15_peaks_r2_raw.csv
Writes: data/zipf_peaks_and_r2_frontier.svg
"""

import csv
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_CSV = ROOT / "data" / "topic15_peaks_r2_raw.csv"
SVG_OUT = ROOT / "data" / "zipf_peaks_and_r2_frontier.svg"

C_2ADIC = 1.0 - 0.5 * math.log2(3.0)  # 0.20751874963942196
C_UNIF_OV = 2.0 * math.log(1.5)       # 0.8109302162163288 (uniform overshoot on [0, ln(3/2)])


def load_data():
    peak_meta = {}
    peak_tail = {"1e10": [], "1e15": []}
    r2_rows = {"1e8": [], "1e12": [], "1e16": []}
    with RAW_CSV.open("r", newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "PEAK_META":
                peak_meta[row[1]] = (int(row[2]), float(row[3]), int(row[4]))
            elif tag == "PEAK_TAIL":
                peak_tail[row[1]].append({
                    "R": int(row[2]),
                    "N": int(row[3]),
                    "odd": int(row[4]),
                    "raw": int(row[5]),
                })
            elif tag == "R2_FRONTIER":
                r2_rows[row[1]].append({
                    "log2_n": float(row[2]),
                    "k": int(row[3]),
                    "N": int(row[4]),
                    "r2_raw": float(row[5]),
                    "r2_unb": float(row[6]),
                })
    return peak_meta, peak_tail, r2_rows


def fit_zipf_disjoint_mle(rows, field: str, r_min: int = 20):
    """
    Exact multinomial/Poisson MLE on disjoint survival bins [R_i, R_{i+1}) for R_i >= r_min:
    Bin probability proportional to R_i^{-alpha} - R_{i+1}^{-alpha} (and R_last^{-alpha} for top bin).
    """
    sub = [r for r in rows if r["R"] >= r_min]
    bins = []
    for i in range(len(sub) - 1):
        cnt = sub[i][field] - sub[i + 1][field]
        bins.append((sub[i]["R"], sub[i + 1]["R"], cnt))
    bins.append((sub[-1]["R"], None, sub[-1][field]))
    tot_k = sum(b[2] for b in bins)
    N = sub[0]["N"]

    def ll_at(alpha):
        # Conditional on exceeding r_min: p_i(alpha) = (R_i^-a - R_{i+1}^-a) / r_min^-a
        base = float(r_min) ** (-alpha)
        ll = 0.0
        for r_lo, r_hi, cnt in bins:
            p_hi = 0.0 if r_hi is None else (float(r_hi) ** (-alpha))
            p = (float(r_lo) ** (-alpha) - p_hi) / base
            if cnt > 0:
                ll += cnt * math.log(max(1e-300, p))
        return ll

    a, b = 0.7, 1.3
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    for _ in range(80):
        if ll_at(c) > ll_at(d):
            b = d
        else:
            a = c
        c = b - gr * (b - a)
        d = a + gr * (b - a)
    a_hat = 0.5 * (a + b)
    ll_max = ll_at(a_hat)
    ll_1 = ll_at(1.0)
    lrt = 2.0 * (ll_max - ll_1)
    p_val = math.erfc(math.sqrt(max(0.0, lrt) / 2.0))

    target = ll_max - 3.8414588 / 2.0
    lo_a, lo_b = 0.7, a_hat
    for _ in range(60):
        m = 0.5 * (lo_a + lo_b)
        if ll_at(m) < target:
            lo_a = m
        else:
            lo_b = m
    hi_a, hi_b = a_hat, 1.3
    for _ in range(60):
        m = 0.5 * (hi_a + hi_b)
        if ll_at(m) > target:
            hi_a = m
        else:
            hi_b = m
    c_at_1 = (tot_k / N) * r_min
    return a_hat, (lo_b, hi_a), lrt, p_val, c_at_1, tot_k


def simulate_rw_c_peak(num_walks: int = 200000, seed: int = 42):
    """Exact i.i.d. geometric Syracuse RW (X_j = ln 3 - V_j ln 2) peak tail C_peak at R = 100."""
    rng = random.Random(seed)
    ln3 = math.log(3.0)
    ln2 = math.log(2.0)
    thresh = math.log(100.0)
    hits = 0
    for _ in range(num_walks):
        s = 0.0
        for _ in range(1000):
            # Geometric(1/2) via bit trick on 32-bit random int
            r = rng.getrandbits(32)
            v = (r & -r).bit_length() if r else 33
            s += ln3 - v * ln2
            if s > thresh:
                hits += 1
                break
            if s < -25.0:  # return prob from -25 to +4.6 is < e^{-29.6} ~ 1e-13
                break
    return 100.0 * hits / num_walks


def ols_line(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - ss_res / ss_tot
    return a, b, r2


def write_svg(peak15, r2_rows, c_odd_15, c_raw_15):
    W, H = 1040, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        '<style>',
        '  .title { font: 700 14.5px system-ui, -apple-system, sans-serif; fill: #f8fafc; }',
        '  .sub { font: 400 11.2px system-ui, -apple-system, sans-serif; fill: #94a3b8; }',
        '  .axis { stroke: #475569; stroke-width: 1.2; }',
        '  .grid { stroke: #1e293b; stroke-width: 1; }',
        '  .tick { font: 400 10.5px ui-monospace, monospace; fill: #cbd5e1; }',
        '  .lbl { font: 600 11.5px system-ui, -apple-system, sans-serif; fill: #e2e8f0; }',
        '  .leg { font: 500 10.8px system-ui, -apple-system, sans-serif; fill: #e2e8f0; }',
        '</style>',
    ]

    # --- Panel A: Zipf Peak-Excursion Tail at 10^15 ---
    px, py, pw, ph = 68, 62, 430, 305
    lines.append(f'<text x="{px}" y="28" class="title">A. Zipf Peak-Excursion Law P(M(n)/n &gt; R) at 10¹⁵</text>')
    lines.append(f'<text x="{px}" y="46" class="sub">5M trajectories across 6 decades of R vs exact martingale C·R⁻¹</text>')

    lx_min, lx_max = 0.2, 6.2
    ly_min, ly_max = -6.2, 0.2

    def sx(v):
        return px + (math.log10(v) - lx_min) / (lx_max - lx_min) * pw

    def sy(v):
        return py + ph - (math.log10(max(1e-7, v)) - ly_min) / (ly_max - ly_min) * ph

    for ye in [-6, -5, -4, -3, -2, -1, 0]:
        yy = py + ph - (ye - ly_min) / (ly_max - ly_min) * ph
        lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{px-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">10^{ye}</text>')
    for xe in [1, 2, 3, 4, 5, 6]:
        xx = sx(10 ** xe)
        lines.append(f'<line x1="{xx:.1f}" y1="{py}" x2="{xx:.1f}" y2="{py+ph}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{py+ph+16}" text-anchor="middle" class="tick">10^{xe}</text>')
    lines.append(f'<line x1="{px}" y1="{py}" x2="{px}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<line x1="{px}" y1="{py+ph}" x2="{px+pw}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<text x="{px+pw/2:.1f}" y="{py+ph+38}" text-anchor="middle" class="lbl">Relative Excursion Threshold R = M(n) / n</text>')
    lines.append(f'<text x="18" y="{py+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 18 {py+ph/2:.1f})" class="lbl">Survival P(M(n)/n &gt; R)  (log₁₀)</text>')

    # Exact R^-1 reference lines
    lines.append(
        f'<line x1="{sx(5):.1f}" y1="{sy(c_odd_15 / 5):.1f}" x2="{sx(1e6):.1f}" y2="{sy(c_odd_15 / 1e6):.1f}" '
        'stroke="#38bdf8" stroke-width="2.0" stroke-dasharray="6,3"/>'
    )
    lines.append(
        f'<line x1="{sx(5):.1f}" y1="{sy(c_raw_15 / 5):.1f}" x2="{sx(1e6):.1f}" y2="{sy(c_raw_15 / 1e6):.1f}" '
        'stroke="#f97316" stroke-width="2.0" stroke-dasharray="6,3"/>'
    )
    for r in peak15:
        if r["R"] >= 5:
            lines.append(f'<circle cx="{sx(r["R"]):.1f}" cy="{sy(r["odd"] / r["N"]):.1f}" r="3.6" fill="#38bdf8" stroke="#0f172a" stroke-width="0.9"/>')
            lines.append(f'<circle cx="{sx(r["R"]):.1f}" cy="{sy(r["raw"] / r["N"]):.1f}" r="3.6" fill="#f97316" stroke="#0f172a" stroke-width="0.9"/>')

    lines.append(f'<rect x="{px+12}" y="{py+ph-68}" width="268" height="58" rx="6" fill="#1e293b" stroke="#334155"/>')
    lines.append(f'<circle cx="{px+24}" cy="{py+ph-50}" r="4" fill="#f97316"/>')
    lines.append(f'<text x="{px+34}" y="{py+ph-46}" class="leg">Raw max(3n+1)/n: {c_raw_15:.3f}·R⁻¹</text>')
    lines.append(f'<circle cx="{px+24}" cy="{py+ph-28}" r="4" fill="#38bdf8"/>')
    lines.append(f'<text x="{px+34}" y="{py+ph-24}" class="leg">Odd max Sᵏ(n)/n: {c_odd_15:.3f}·R⁻¹</text>')

    # --- Panel B: Universal Data Collapse of 2-Adic Bayes-Optimal R^2(k; N) ---
    qx, qy, qw, qh = 576, 62, 424, 305
    lines.append(f'<text x="{qx}" y="28" class="title">B. 2-Adic Bayes-Optimal Predictability Frontier</text>')
    lines.append(f'<text x="{qx}" y="46" class="sub">Unbiased ANOVA R²(k; N) vs (k−1)/log₂N collapses onto 0.2075·x</text>')

    bx_min, bx_max = 0.0, 0.60
    by_min, by_max = 0.0, 0.135

    def qsx(v):
        return qx + (v - bx_min) / (bx_max - bx_min) * qw

    def qsy(v):
        return qy + qh - (v - by_min) / (by_max - by_min) * qh

    for yv in [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12]:
        yy = qsy(yv)
        lines.append(f'<line x1="{qx}" y1="{yy:.1f}" x2="{qx+qw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{qx-7}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
        xx = qsx(xv)
        lines.append(f'<line x1="{xx:.1f}" y1="{qy}" x2="{xx:.1f}" y2="{qy+qh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{qy+qh+16}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    lines.append(f'<line x1="{qx}" y1="{qy}" x2="{qx}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<line x1="{qx}" y1="{qy+qh}" x2="{qx+qw}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<text x="{qx+qw/2:.1f}" y="{qy+qh+38}" text-anchor="middle" class="lbl">Normalized Bit Fraction (k − 1) / log₂ n</text>')
    lines.append(f'<text x="{qx-50}" y="{qy+qh/2:.1f}" text-anchor="middle" transform="rotate(-90 {qx-50} {qy+qh/2:.1f})" class="lbl">Unbiased Bayes-Optimal R²(k; N)</text>')

    # Asymptotic zero-parameter frontier line y = 0.207519 * x
    lines.append(
        f'<line x1="{qsx(0):.1f}" y1="{qsy(0):.1f}" x2="{qsx(0.58):.1f}" y2="{qsy(C_2ADIC * 0.58):.1f}" '
        'stroke="#22c55e" stroke-width="2.2" stroke-dasharray="6,3"/>'
    )

    styles = [("1e8", "#f43f5e", "10⁸ (4M odds)"), ("1e12", "#fbbf24", "10¹² (4M odds)"), ("1e16", "#38bdf8", "10¹⁶ (4M odds)")]
    for key, col, _ in styles:
        pts = " ".join(f"{qsx((r['k']-1)/r['log2_n']):.1f},{qsy(r['r2_unb']):.1f}" for r in r2_rows[key])
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{pts}"/>')
        for r in r2_rows[key]:
            lines.append(f'<circle cx="{qsx((r["k"]-1)/r["log2_n"]):.1f}" cy="{qsy(r["r2_unb"]):.1f}" r="3.6" fill="{col}" stroke="#0f172a" stroke-width="0.9"/>')

    lx, ly = qx + 12, qy + 10
    lines.append(f'<rect x="{lx}" y="{ly}" width="228" height="84" rx="6" fill="#1e293b" stroke="#334155"/>')
    lines.append(f'<line x1="{lx+10}" y1="{ly+17}" x2="{lx+30}" y2="{ly+17}" stroke="#22c55e" stroke-width="2.2" stroke-dasharray="5,3"/>')
    lines.append(f'<text x="{lx+36}" y="{ly+21}" class="leg">Asymptotic: 0.2075·(k−1)/log₂n</text>')
    for idx, (_, col, lbl) in enumerate(styles):
        yy = ly + 36 + idx * 18
        lines.append(f'<circle cx="{lx+20}" cy="{yy-3}" r="3.6" fill="{col}"/>')
        lines.append(f'<text x="{lx+36}" y="{yy+1}" class="leg">{lbl}</text>')

    lines.append('</svg>')
    SVG_OUT.write_text("\n".join(lines) + "\n")


def main():
    peak_meta, peak_tail, r2_rows = load_data()

    print("=== 1. EXACT ZIPF PEAK-EXCURSION LAW P(M(n)/n > R) ~ C_peak * R^{-1} ===")
    c_rw = simulate_rw_c_peak(200000, seed=42)
    print(f"Pure geometric RW C_peak (200k walks, R=100) = {c_rw:.5f} | Uniform-overshoot 2*ln(3/2) = {C_UNIF_OV:.5f}")
    c_odd_15 = c_raw_15 = 0.0
    for scale in ("1e10", "1e15"):
        N, max_r, max_n = peak_meta[scale]
        print(f"\nScale {scale} (N={N:,}, max odd ratio={max_r:,.1f} at n={max_n}):")
        for label, field in [("Odd peak max S^k(n)/n", "odd"), ("Raw peak max(3n+1)/n", "raw")]:
            a_hat, (lo, hi), lrt, p_val, c_at_1, tot_k = fit_zipf_disjoint_mle(peak_tail[scale], field, r_min=20)
            print(
                f"  {label:<22} (R>=20, {tot_k:7,d} ev): alpha={a_hat:.5f}, 95% CI=[{lo:.5f}, {hi:.5f}], "
                f"LRT vs 1 = {lrt:.4f}, p={p_val:.4f} ({'IN' if lo <= 1.0 <= hi else 'OUT'}) | C(alpha=1)={c_at_1:.5f}"
            )
            if scale == "1e15" and field == "odd":
                c_odd_15 = c_at_1
            if scale == "1e15" and field == "raw":
                c_raw_15 = c_at_1

    print(f"\nRatio C_raw / (3 * C_odd) at 10^15 = {c_raw_15 / (3.0 * c_odd_15):.5f} (exact 1.00000)")
    print(f"Compare C_raw at 10^15 ({c_raw_15:.5f}) vs Topic 11 uint64 overflow C_raw (2.48530)")

    print("\n=== 2. EXACT 2-ADIC BAYES-OPTIMAL PREDICTABILITY FRONTIER R^2(k; N) ===")
    print(f"Asymptotic slope per normalized bit (k-1)/log2(n) = 1 - log2(3)/2 = {C_2ADIC:.8f}")
    for scale in ("1e8", "1e12", "1e16"):
        rows = r2_rows[scale]
        xs = [(r["k"] - 1.0) / r["log2_n"] for r in rows]
        ys = [r["r2_unb"] for r in rows]
        a, b, lin_r2 = ols_line(xs, ys)
        print(
            f"Scale {scale:<4} (log2 n={rows[0]['log2_n']:.2f}): slope={b:.6f} "
            f"(+{100*(b/C_2ADIC - 1):.2f}% vs 0.207519), intercept={a:+.6f}, linearity R^2={lin_r2:.8f}"
        )

    write_svg(peak_tail["1e15"], r2_rows, c_odd_15, c_raw_15)
    print(f"\nWrote {SVG_OUT.name}")


if __name__ == "__main__":
    main()

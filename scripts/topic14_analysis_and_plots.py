#!/usr/bin/env python3
"""
Topic 14: Exact Terras-Everett Glide Distribution (DP + Cramér Tail rho = 0.946505)
and Multi-Base Benford 1st Fourier-Mode Contraction Law lambda_1(B).

Reads:  data/topic14_glide_benford_raw.csv
Writes: data/glide_and_benford_fourier.svg
"""

import cmath
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_CSV = ROOT / "data" / "topic14_glide_benford_raw.csv"
SVG_OUT = ROOT / "data" / "glide_and_benford_fourier.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
LOG2_3 = LN3 / LN2

# Exact Cramér glide decay rate rho_glide = inf_{theta >= 0} 3^theta / (2^(theta+1) - 1)
U_MIN = LN3 / (LN3 - LN2)
TH_MIN = math.log(U_MIN) / LN2 - 1.0
RHO_GLIDE = (3.0 ** TH_MIN) / (U_MIN - 1.0)


def exact_terras_glide_dp(max_k: int = 400):
    """
    Exact DP for the Terras-Everett Syracuse glide distribution:
    tau = min{k >= 1 : W_k > k * log2(3)}, where W_k = sum_{j=1}^k V_j, V_j ~ Geom(1/2).
    """
    # State at step k-1: active probability mass on integer sum w <= floor((k-1)*log2(3))
    dp = {0: 1.0}
    p_tau = [0.0] * (max_k + 1)
    for k in range(1, max_k + 1):
        thresh = int(math.floor(k * LOG2_3))  # survives iff W_k <= thresh; stops iff W_k >= thresh + 1
        nxt = {}
        hit_prob = 0.0
        for w, prob in dp.items():
            if prob < 1e-300:
                continue
            # V >= 1 with P(V = v) = 2^{-v}
            # Survives if w + v <= thresh => v in 1 .. thresh - w
            max_v_surv = thresh - w
            if max_v_surv <= 0:
                hit_prob += prob
            else:
                for v in range(1, max_v_surv + 1):
                    pv = prob * (2.0 ** (-v))
                    nw = w + v
                    nxt[nw] = nxt.get(nw, 0.0) + pv
                # Stops if v >= max_v_surv + 1, prob = 2^{-max_v_surv}
                hit_prob += prob * (2.0 ** (-max_v_surv))
        p_tau[k] = hit_prob
        dp = nxt
    return p_tau


def lambda1_exact(base: int) -> float:
    z = 2.0 * cmath.exp(2j * math.pi * math.log(2.0) / math.log(base)) - 1.0
    return 1.0 / abs(z)


def load_data():
    glides = {}
    fourier = {}
    bulk = {}
    with RAW_CSV.open("r", newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "GLIDE":
                glides[row[1]] = {
                    "count": int(row[2]),
                    "max_tau": int(row[3]),
                    "max_tau_n": int(row[4]),
                    "hist": [0] + [int(x) for x in row[5:125]],  # 1..120
                    "tail": int(row[125]),
                }
            elif tag == "BENF_FOURIER":
                fourier[int(row[1])] = [float(x) for x in row[2:]]
            elif tag == "BENF_BULK":
                bulk[int(row[1])] = (int(row[2]), [int(x) for x in row[3:]])
    return glides, fourier, bulk


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx


def write_svg(p_exact, g15, fourier):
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

    # --- Panel A: Terras-Everett Glide Survival Tail P(tau > k) ---
    px, py, pw, ph = 68, 62, 430, 305
    lines.append(f'<text x="{px}" y="28" class="title">A. Terras–Everett Glide Tail P(τ &gt; k) at 10¹⁵</text>')
    lines.append(f'<text x="{px}" y="46" class="sub">2M real 128-bit trajectories vs exact DP &amp; Cramér slope ρ = 0.9465</text>')

    x_min, x_max = 0.0, 100.0
    ly_min, ly_max = -4.2, 0.0

    def sx(v):
        return px + (v - x_min) / (x_max - x_min) * pw

    def sy(v):
        lv = math.log10(max(1e-5, v))
        return py + ph - (lv - ly_min) / (ly_max - ly_min) * ph

    for ye in [0, -1, -2, -3, -4]:
        yy = py + ph - (ye - ly_min) / (ly_max - ly_min) * ph
        lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{px-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">10^{ye}</text>')
    for xv in [0, 20, 40, 60, 80, 100]:
        xx = sx(xv)
        lines.append(f'<line x1="{xx:.1f}" y1="{py}" x2="{xx:.1f}" y2="{py+ph}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{py+ph+16}" text-anchor="middle" class="tick">{xv}</text>')
    lines.append(f'<line x1="{px}" y1="{py}" x2="{px}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<line x1="{px}" y1="{py+ph}" x2="{px+pw}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<text x="{px+pw/2:.1f}" y="{py+ph+38}" text-anchor="middle" class="lbl">Glide Odd Steps k</text>')
    lines.append(f'<text x="18" y="{py+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 18 {py+ph/2:.1f})" class="lbl">Survival P(τ &gt; k)  (log₁₀)</text>')

    # Exact DP survival curve
    dp_surv = [1.0] * 101
    rem = 1.0
    for k in range(1, 101):
        rem -= p_exact[k]
        dp_surv[k] = max(1e-6, rem)

    # Empirical survival curve at 10^15
    emp_surv = [1.0] * 101
    cnt = g15["count"]
    cum = 0
    for k in range(1, 101):
        cum += g15["hist"][k]
        emp_surv[k] = max(1e-6, (cnt - cum) / cnt)

    pts_dp = " ".join(f"{sx(k):.1f},{sy(dp_surv[k]):.1f}" for k in range(1, 101))
    pts_emp = " ".join(f"{sx(k):.1f},{sy(emp_surv[k]):.1f}" for k in range(1, 101))
    lines.append(f'<polyline fill="none" stroke="#22c55e" stroke-width="2.6" points="{pts_dp}"/>')
    lines.append(f'<polyline fill="none" stroke="#38bdf8" stroke-width="1.8" stroke-dasharray="4,3" points="{pts_emp}"/>')

    # Cramér slope reference line anchored at k=30
    c_ref = dp_surv[30] / (RHO_GLIDE ** 30)
    lines.append(
        f'<line x1="{sx(15):.1f}" y1="{sy(c_ref * RHO_GLIDE**15):.1f}" '
        f'x2="{sx(95):.1f}" y2="{sy(c_ref * RHO_GLIDE**95):.1f}" '
        'stroke="#f97316" stroke-width="1.6" stroke-dasharray="6,4"/>'
    )

    # Legend Panel A
    lines.append(f'<rect x="{px+14}" y="{py+ph-82}" width="248" height="72" rx="6" fill="#1e293b" stroke="#334155"/>')
    lines.append(f'<line x1="{px+24}" y1="{py+ph-64}" x2="{px+44}" y2="{py+ph-64}" stroke="#22c55e" stroke-width="2.5"/>')
    lines.append(f'<text x="{px+50}" y="{py+ph-60}" class="leg">Exact Terras–Everett DP</text>')
    lines.append(f'<line x1="{px+24}" y1="{py+ph-45}" x2="{px+44}" y2="{py+ph-45}" stroke="#38bdf8" stroke-width="2.0" stroke-dasharray="4,3"/>')
    lines.append(f'<text x="{px+50}" y="{py+ph-41}" class="leg">Real Collatz at 10¹⁵ (2M odds)</text>')
    lines.append(f'<line x1="{px+24}" y1="{py+ph-26}" x2="{px+44}" y2="{py+ph-26}" stroke="#f97316" stroke-width="1.8" stroke-dasharray="6,4"/>')
    lines.append(f'<text x="{px+50}" y="{py+ph-22}" class="leg">Cramér slope ρ = 0.9465ᵏ</text>')

    # --- Panel B: Multi-Base Benford 1st Fourier-Mode Contraction ---
    qx, qy, qw, qh = 576, 62, 424, 305
    lines.append(f'<text x="{qx}" y="28" class="title">B. Multi-Base Benford Fourier Contraction</text>')
    lines.append(f'<text x="{qx}" y="46" class="sub">Normalized |F₁⁽ᴮ⁾(k)/F₁⁽ᴮ⁾(0)| vs exact eigenvalue λ₁(B)ᵏ</text>')

    bx_min, bx_max = 0.0, 5.2
    bly_min, bly_max = -2.6, 0.05

    def qsx(v):
        return qx + (v - bx_min) / (bx_max - bx_min) * qw

    def qsy(v):
        lv = math.log10(max(1e-4, v))
        return qy + qh - (lv - bly_min) / (bly_max - bly_min) * qh

    for ye in [0.0, -0.5, -1.0, -1.5, -2.0, -2.5]:
        yy = qy + qh - (ye - bly_min) / (bly_max - bly_min) * qh
        lines.append(f'<line x1="{qx}" y1="{yy:.1f}" x2="{qx+qw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{qx-7}" y="{yy+4:.1f}" text-anchor="end" class="tick">10^{ye:.1f}</text>')
    for xv in [0, 1, 2, 3, 4, 5]:
        xx = qsx(xv)
        lines.append(f'<line x1="{xx:.1f}" y1="{qy}" x2="{xx:.1f}" y2="{qy+qh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{qy+qh+16}" text-anchor="middle" class="tick">{xv}</text>')
    lines.append(f'<line x1="{qx}" y1="{qy}" x2="{qx}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<line x1="{qx}" y1="{qy+qh}" x2="{qx+qw}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<text x="{qx+qw/2:.1f}" y="{qy+qh+38}" text-anchor="middle" class="lbl">Syracuse Odd Step k</text>')
    lines.append(f'<text x="{qx-50}" y="{qy+qh/2:.1f}" text-anchor="middle" transform="rotate(-90 {qx-50} {qy+qh/2:.1f})" class="lbl">Normalized |F₁(k)/F₁(0)|  (log₁₀)</text>')

    base_styles = [
        (4, "#22c55e", "Base 4  (λ₁=1/3=0.333)"),
        (3, "#38bdf8", "Base 3  (λ₁=0.360)"),
        (8, "#a855f7", "Base 8  (λ₁=1/√7=0.378)"),
        (10, "#fbbf24", "Base 10 (λ₁=0.400)"),
        (16, "#f43f5e", "Base 16 (λ₁=1/√5=0.447)"),
    ]
    for B, col, _ in base_styles:
        lam = lambda1_exact(B)
        # Theory line
        lines.append(
            f'<line x1="{qsx(0):.1f}" y1="{qsy(1.0):.1f}" x2="{qsx(5):.1f}" y2="{qsy(lam**5):.1f}" '
            f'stroke="{col}" stroke-width="1.8" stroke-dasharray="5,3"/>'
        )
        # Empirical points k=0..5
        f0 = fourier[B][0]
        for k in range(0, 6):
            ratio = fourier[B][k] / f0
            lines.append(f'<circle cx="{qsx(k):.1f}" cy="{qsy(ratio):.1f}" r="3.8" fill="{col}" stroke="#0f172a" stroke-width="1"/>')

    # Legend Panel B
    lx, ly = qx + 12, qy + qh - 108
    lines.append(f'<rect x="{lx}" y="{ly}" width="212" height="98" rx="6" fill="#1e293b" stroke="#334155"/>')
    for idx, (_, col, txt) in enumerate(base_styles):
        yy = ly + 17 + idx * 18
        lines.append(f'<circle cx="{lx+14}" cy="{yy-3}" r="3.6" fill="{col}"/>')
        lines.append(f'<text x="{lx+26}" y="{yy+1}" class="leg">{txt}</text>')

    lines.append('</svg>')
    SVG_OUT.write_text("\n".join(lines) + "\n")


def main():
    glides, fourier, bulk = load_data()
    p_exact = exact_terras_glide_dp(400)

    # Exact DP mean and variance of glide tau
    mean_dp = sum(k * p_exact[k] for k in range(1, 401))
    var_dp = sum(((k - mean_dp) ** 2) * p_exact[k] for k in range(1, 401))

    print("=== 1. EXACT TERRAS-EVERETT GLIDE DISTRIBUTION (DP vs 6M REAL TRAJECTORIES) ===")
    print(f"Exact DP theory: E[tau] = {mean_dp:.6f}, Var(tau) = {var_dp:.4f}, Cramér rho = {RHO_GLIDE:.8f}")
    print(f"Exact small-k: P(1)={p_exact[1]:.6f}, P(2)={p_exact[2]:.6f}, P(3)={p_exact[3]:.6f}, P(4)={p_exact[4]:.6f}, P(5)={p_exact[5]:.6f}")

    for label in ("1e6", "1e10", "1e15"):
        g = glides[label]
        cnt = g["count"]
        # TV over bins 1..120 + tail
        tv = 0.0
        for k in range(1, 121):
            tv += 0.5 * abs(g["hist"][k] / cnt - p_exact[k])
        tail_dp = sum(p_exact[k] for k in range(121, 401))
        tv += 0.5 * abs(g["tail"] / cnt - tail_dp)

        # Truncated mean/var on 1..120 (compared to DP truncated on 1..120)
        mean_emp = sum(k * g["hist"][k] for k in range(1, 121)) / cnt + 140.0 * g["tail"] / cnt
        var_emp = sum(((k - mean_emp) ** 2) * g["hist"][k] for k in range(1, 121)) / cnt + ((140.0 - mean_emp) ** 2) * g["tail"] / cnt

        # Tail exponential fit on k = 25..75
        ks = list(range(25, 76))
        cum = 0
        surv = {}
        for k in range(1, 121):
            cum += g["hist"][k]
            surv[k] = (cnt - cum) / cnt
        slope = ols_slope(ks, [math.log(surv[k]) for k in ks])
        rho_emp = math.exp(slope)
        print(
            f"{label:<5}: TV={tv:.6f}, E[tau]={mean_emp:.4f} (th {mean_dp:.4f}), "
            f"Var(tau)={var_emp:.2f} (th {var_dp:.2f}), tail rho={rho_emp:.6f} (th {RHO_GLIDE:.6f}), max_tau={g['max_tau']}"
        )

    print("\n=== 2. MULTI-BASE BENFORD 1ST FOURIER-MODE CONTRACTION (k = 0..5 at 10^15) ===")
    print(f"{'Base':>4} {'exact λ₁':>10} {'emp λ₁(k=0..5)':>15} {'rel err':>9} | {'step 1/0':>9} {'step 2/1':>9} {'step 3/2':>9} | {'Bulk TV':>8}")
    for B in (4, 3, 8, 10, 16):
        lam_th = lambda1_exact(B)
        fs = fourier[B]
        ks = [0, 1, 2, 3, 4, 5]
        lam_emp = math.exp(ols_slope(ks, [math.log(fs[k]) for k in ks]))
        rel = (lam_emp / lam_th - 1.0) * 100.0
        # Bulk Benford TV
        tot_b, digs = bulk[B]
        tv_b = 0.0
        for d in range(1, B):
            p_emp = digs[d - 1] / tot_b
            p_ben = math.log(1.0 + 1.0 / d) / math.log(B)
            tv_b += 0.5 * abs(p_emp - p_ben)
        print(
            f"{B:4d} {lam_th:10.6f} {lam_emp:15.6f} {rel:+8.2f}% | "
            f"{fs[1]/fs[0]:9.5f} {fs[2]/fs[1]:9.5f} {fs[3]/fs[2]:9.5f} | {tv_b:8.5f}"
        )

    write_svg(p_exact, glides["1e15"], fourier)
    print(f"\nWrote {SVG_OUT.name}")


if __name__ == "__main__":
    main()

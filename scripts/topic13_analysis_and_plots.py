#!/usr/bin/env python3
"""
Topic 13: Tao's Exact 3-Adic Syracuse Stationary Measure (mod 3..243),
3n - 1 Three-Basin Invariance & Cumulant Equivalence, and 5n + 1
Supercritical Cramér-Lundberg Capture Scaling (theta* = -0.34908136).

Reads:  data/topic13_3adic_crandall_raw.csv
Writes: data/three_adic_and_crandall.svg
"""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_CSV = ROOT / "data" / "topic13_3adic_crandall_raw.csv"
SVG_OUT = ROOT / "data" / "three_adic_and_crandall.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
M_DRIFT = LN3 - 2.0 * LN2
TH_K1 = 1.0 / (-M_DRIFT)
TH_K2 = 2.0 * (LN2 ** 2) / ((-M_DRIFT) ** 3)
TH_K3_GEOM = 3.0 * (2.0 * LN2 ** 2) ** 2 / ((-M_DRIFT) ** 5) - 6.0 * (LN2 ** 3) / ((-M_DRIFT) ** 4)


def solve_theta5() -> float:
    lo, hi = -0.999999, -1e-9
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if 5.0 ** mid - (2.0 ** (mid + 1.0) - 1.0) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


THETA5_EXACT = solve_theta5()


def exact_3adic_stationary(mod: int):
    """Exact stationary distribution of X_{j+1} = (3*X_j + 1) * 2^{-V_j} (mod 3^m), V_j ~ Geom(1/2)."""
    # Period of 2 mod 3^m is phi(3^m) = 2 * 3^(m-1)
    phi = (2 * mod) // 3
    inv2 = pow(2, -1, mod)
    # Precompute weights w[k] = sum_{v >= 1, v == k mod phi} 2^{-v} for k = 0..phi-1
    # For r in 1..phi: sum_{t>=0} 2^{-(r + t*phi)} = 2^{-r} / (1 - 2^{-phi})
    denom = 1.0 - (2.0 ** (-phi))
    inv2_pows = [1] * phi
    for r in range(1, phi):
        inv2_pows[r] = (inv2_pows[r - 1] * inv2) % mod
    w = [(2.0 ** (-r)) / denom for r in range(1, phi + 1)]
    mults = [(inv2_pows[r % phi], w[r - 1]) for r in range(1, phi + 1)]

    # Power iteration from uniform on Z/mod Z (converges in exactly m steps!)
    p = [1.0 / mod] * mod
    for _ in range(12):
        nxt = [0.0] * mod
        for x, px in enumerate(p):
            if px == 0.0:
                continue
            y = (3 * x + 1) % mod
            for mult, wt in mults:
                nxt[(y * mult) % mod] += px * wt
        p = nxt
    return p


def tv_and_kl(emp_counts, pi):
    tot = sum(emp_counts)
    tv = 0.0
    kl = 0.0
    for c, q in zip(emp_counts, pi):
        p = c / tot
        tv += 0.5 * abs(p - q)
        if p > 0.0 and q > 0.0:
            kl += p * math.log(p / q)
    return tv, kl


def fold_hist(hist243, mod):
    out = [0] * mod
    for r, c in enumerate(hist243):
        out[r % mod] += c
    return out


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    s2 = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys)) / (n - 2)
    se_b = math.sqrt(s2 / sxx)
    t_crit = 2.7764451  # df = 4
    return b, se_b, (b - t_crit * se_b, b + t_crit * se_b)


def fit_poisson_5np1(rows, field: str):
    """Exact Poisson MLE for count_i ~ Poisson(N_i * C * n_i^theta)."""
    def ll_at(theta):
        tot_k = sum(r[field] for r in rows)
        denom = sum(r["count"] * (r["mean_n"] ** theta) for r in rows)
        C = tot_k / denom
        ll = 0.0
        for r in rows:
            lam = r["count"] * C * (r["mean_n"] ** theta)
            k = r[field]
            ll += k * math.log(lam) - lam - math.lgamma(k + 1)
        return ll, C

    a, b = -0.8, -0.05
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    for _ in range(80):
        if ll_at(c)[0] > ll_at(d)[0]:
            b = d
        else:
            a = c
        c = b - gr * (b - a)
        d = a + gr * (b - a)
    th_hat = 0.5 * (a + b)
    ll_max, c_hat = ll_at(th_hat)
    ll_th, c_th = ll_at(THETA5_EXACT)
    lrt = 2.0 * (ll_max - ll_th)
    p_val = math.erfc(math.sqrt(max(0.0, lrt) / 2.0))

    target = ll_max - 3.8414588 / 2.0
    lo_a, lo_b = -0.8, th_hat
    for _ in range(60):
        m = 0.5 * (lo_a + lo_b)
        if ll_at(m)[0] < target:
            lo_a = m
        else:
            lo_b = m
    hi_a, hi_b = th_hat, -0.05
    for _ in range(60):
        m = 0.5 * (hi_a + hi_b)
        if ll_at(m)[0] > target:
            hi_a = m
        else:
            hi_b = m
    return th_hat, c_hat, (lo_b, hi_a), lrt, p_val, c_th


def load_data():
    bulk243 = None
    relax27 = {}
    threenm1 = []
    fivenp1 = []
    with RAW_CSV.open("r", newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "THREEADIC_BULK":
                bulk243 = [int(x) for x in row[2:]]
            elif tag == "THREEADIC_RELAX":
                k = int(row[1])
                relax27[k] = [int(x) for x in row[3:]]
            elif tag == "THREENM1":
                threenm1.append({
                    "label": row[1],
                    "ln_n": float(row[2]),
                    "count": int(row[3]),
                    "b1": int(row[4]),
                    "b5": int(row[5]),
                    "b17": int(row[6]),
                    "other": int(row[7]),
                    "mean_K": float(row[8]),
                    "k2": float(row[9]),
                    "k3": float(row[10]),
                })
            elif tag == "FIVENP1":
                lo, hi = int(row[2]), int(row[3])
                fivenp1.append({
                    "label": row[1],
                    "lo": lo,
                    "hi": hi,
                    "mean_n": 0.5 * (lo + hi),
                    "ln_n": float(row[4]),
                    "count": int(row[5]),
                    "cap": int(row[6]),
                    "c1": int(row[7]),
                    "c13": int(row[8]),
                    "c17": int(row[9]),
                    "le100": int(row[10]),
                    "esc": int(row[11]),
                    "to": int(row[12]),
                })
    return bulk243, relax27, threenm1, fivenp1


def write_svg(hist27, pi27, fivenp1, c_cap_exact, c_100_exact):
    W, H = 1040, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        '<style>',
        '  .title { font: 700 14.5px system-ui, -apple-system, sans-serif; fill: #f8fafc; }',
        '  .sub { font: 400 11.2px system-ui, -apple-system, sans-serif; fill: #94a3b8; }',
        '  .axis { stroke: #475569; stroke-width: 1.2; }',
        '  .grid { stroke: #1e293b; stroke-width: 1; }',
        '  .tick { font: 400 10px ui-monospace, monospace; fill: #cbd5e1; }',
        '  .lbl { font: 600 11.5px system-ui, -apple-system, sans-serif; fill: #e2e8f0; }',
        '  .leg { font: 500 10.8px system-ui, -apple-system, sans-serif; fill: #e2e8f0; }',
        '</style>',
    ]

    # --- Panel A: Tao's 3-adic stationary measure mod 27 ---
    px, py, pw, ph = 64, 62, 440, 305
    lines.append(f'<text x="{px}" y="28" class="title">A. Tao’s 3-Adic Stationary Measure π₃ (mod 27)</text>')
    lines.append(f'<text x="{px}" y="46" class="sub">18 coprime residues: 90.2M real bulk steps vs exact Markov chain (29× peak at −1)</text>')

    coprime = [r for r in range(27) if r % 3 != 0]
    tot27 = sum(hist27)
    y_max = 0.20

    def sy(v):
        return py + ph - (v / y_max) * ph

    for yv in [0.0, 0.04, 0.08, 0.12, 0.16, 0.20]:
        yy = sy(yv)
        lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{px-7}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    lines.append(f'<line x1="{px}" y1="{py}" x2="{px}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<line x1="{px}" y1="{py+ph}" x2="{px+pw}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<text x="{px+pw/2:.1f}" y="{py+ph+38}" text-anchor="middle" class="lbl">Residue r mod 27  (r ≢ 0 mod 3)</text>')
    lines.append(f'<text x="16" y="{py+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 16 {py+ph/2:.1f})" class="lbl">Stationary Probability π₃(r)</text>')

    slot = pw / len(coprime)
    bw = slot * 0.62
    for i, r in enumerate(coprime):
        cx = px + (i + 0.5) * slot
        emp = hist27[r] / tot27
        th = pi27[r]
        ye = sy(emp)
        yt = sy(th)
        col = "#f97316" if r == 26 else "#38bdf8"
        lines.append(f'<rect x="{cx-bw/2:.1f}" y="{ye:.1f}" width="{bw:.1f}" height="{py+ph-ye:.1f}" fill="{col}" rx="2"/>')
        lines.append(f'<circle cx="{cx:.1f}" cy="{yt:.1f}" r="3.4" fill="#22c55e" stroke="#0f172a" stroke-width="1"/>')
        lines.append(f'<text x="{cx:.1f}" y="{py+ph+15}" text-anchor="middle" class="tick">{r}</text>')

    # Legend Panel A
    lines.append(f'<rect x="{px+12}" y="{py+10}" width="236" height="54" rx="6" fill="#1e293b" stroke="#334155"/>')
    lines.append(f'<rect x="{px+22}" y="{py+21}" width="12" height="10" fill="#38bdf8" rx="2"/>')
    lines.append(f'<text x="{px+40}" y="{py+30}" class="leg">Real Collatz bulk (n &gt; 10⁴)</text>')
    lines.append(f'<circle cx="{px+28}" cy="{py+46}" r="3.8" fill="#22c55e"/>')
    lines.append(f'<text x="{px+40}" y="{py+50}" class="leg">Exact Markov π₃ (k=6 TV=0.0013)</text>')

    # --- Panel B: 5n+1 Cramér-Lundberg Capture Power Law ---
    qx, qy, qw, qh = 576, 62, 424, 305
    lines.append(f'<text x="{qx}" y="28" class="title">B. 5n+1 Supercritical Capture Law (θ* = −0.3491)</text>')
    lines.append(f'<text x="{qx}" y="46" class="sub">Power-law decay of cycle capture &amp; min(nₖ) ≤ 100 across 10⁴ → 10⁹</text>')

    lx_min, lx_max = 3.8, 9.5
    ly_min, ly_max = -3.6, -0.8

    def qsx(v):
        return qx + (math.log10(v) - lx_min) / (lx_max - lx_min) * qw

    def qsy(v):
        return qy + qh - (math.log10(v) - ly_min) / (ly_max - ly_min) * qh

    for ye in [-3.5, -3.0, -2.5, -2.0, -1.5, -1.0]:
        yy = qy + qh - (ye - ly_min) / (ly_max - ly_min) * qh
        lines.append(f'<line x1="{qx}" y1="{yy:.1f}" x2="{qx+qw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{qx-7}" y="{yy+4:.1f}" text-anchor="end" class="tick">10^{ye:.1f}</text>')
    for xe in [4, 5, 6, 7, 8, 9]:
        xx = qsx(10 ** xe)
        lines.append(f'<line x1="{xx:.1f}" y1="{qy}" x2="{xx:.1f}" y2="{qy+qh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{qy+qh+16}" text-anchor="middle" class="tick">10^{xe}</text>')
    lines.append(f'<line x1="{qx}" y1="{qy}" x2="{qx}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<line x1="{qx}" y1="{qy+qh}" x2="{qx+qw}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<text x="{qx+qw/2:.1f}" y="{qy+qh+38}" text-anchor="middle" class="lbl">Starting Scale n₀</text>')
    lines.append(f'<text x="{qx-50}" y="{qy+qh/2:.1f}" text-anchor="middle" transform="rotate(-90 {qx-50} {qy+qh/2:.1f})" class="lbl">Probability (log₁₀ scale)</text>')

    # Exact Cramér-Lundberg theory lines with slope theta* = -0.34908136
    x1, x2 = 1.2e4, 2.0e9
    lines.append(
        f'<line x1="{qsx(x1):.1f}" y1="{qsy(c_100_exact * x1**THETA5_EXACT):.1f}" '
        f'x2="{qsx(x2):.1f}" y2="{qsy(c_100_exact * x2**THETA5_EXACT):.1f}" '
        'stroke="#22c55e" stroke-width="2.0" stroke-dasharray="6,3"/>'
    )
    lines.append(
        f'<line x1="{qsx(x1):.1f}" y1="{qsy(c_cap_exact * x1**THETA5_EXACT):.1f}" '
        f'x2="{qsx(x2):.1f}" y2="{qsy(c_cap_exact * x2**THETA5_EXACT):.1f}" '
        'stroke="#f97316" stroke-width="2.0" stroke-dasharray="6,3"/>'
    )

    for r in fivenp1:
        p100 = r["le100"] / r["count"]
        pcap = r["cap"] / r["count"]
        lines.append(f'<circle cx="{qsx(r["mean_n"]):.1f}" cy="{qsy(p100):.1f}" r="4.3" fill="#22c55e" stroke="#0f172a" stroke-width="1"/>')
        lines.append(f'<circle cx="{qsx(r["mean_n"]):.1f}" cy="{qsy(pcap):.1f}" r="4.3" fill="#f97316" stroke="#0f172a" stroke-width="1"/>')

    # Legend Panel B
    lines.append(f'<rect x="{qx+12}" y="{qy+qh-68}" width="268" height="58" rx="6" fill="#1e293b" stroke="#334155"/>')
    lines.append(f'<circle cx="{qx+24}" cy="{qy+qh-50}" r="4" fill="#22c55e"/>')
    lines.append(f'<text x="{qx+34}" y="{qy+qh-46}" class="leg">P(min nₖ ≤ 100) vs C·n^(−0.3491)</text>')
    lines.append(f'<circle cx="{qx+24}" cy="{qy+qh-28}" r="4" fill="#f97316"/>')
    lines.append(f'<text x="{qx+34}" y="{qy+qh-24}" class="leg">P(cycle capture) vs C·n^(−0.3491)</text>')

    lines.append('</svg>')
    SVG_OUT.write_text("\n".join(lines) + "\n")


def main():
    bulk243, relax27, threenm1, fivenp1 = load_data()
    tot_bulk = sum(bulk243)

    print(f"=== 1. TAO'S EXACT 3-ADIC SYRACUSE STATIONARY MEASURE ({tot_bulk:,} BULK STEPS AT 10^15) ===")
    print(f"{'Mod 3^m':>8} {'Coprime':>8} {'TV(emp,pi)':>12} {'KL(emp||pi)':>13} {'max(pi)':>10} {'min_cop(pi)':>12} {'max/min':>9}")
    pi27 = None
    for m in (1, 2, 3, 4, 5):
        mod = 3 ** m
        pi = exact_3adic_stationary(mod)
        if mod == 27:
            pi27 = pi
        h = fold_hist(bulk243, mod)
        tv, kl = tv_and_kl(h, pi)
        cop = [pi[r] for r in range(mod) if r % 3 != 0]
        print(f"{mod:8d} {len(cop):8d} {tv:12.6f} {kl:13.8f} {max(cop):10.6f} {min(cop):12.6f} {max(cop)/min(cop):8.2f}x")

    print("\n=== 1b. EXACT m-STEP 3-ADIC RELAXATION (mod 27, m = 3) ===")
    for k in sorted(relax27.keys()):
        tv, kl = tv_and_kl(relax27[k], pi27)
        print(f"step k={k}: TV(emp_k, pi_3) = {tv:.6f}, KL = {kl:.8f}")

    print("\n=== 2. 3n - 1 THREE-BASIN INVARIANCE & BULK CUMULANTS (10^6 -> 10^16) ===")
    print(f"{'Scale':<6} {'ln(n)':>7} {'P({1})':>8} {'P({5,7})':>9} {'P({17..})':>10} {'E[K]':>8} {'Var(K)':>9} {'k3(K)':>10}")
    for r in threenm1:
        N = r["count"]
        print(
            f"{r['label']:<6} {r['ln_n']:7.3f} {r['b1']/N:8.4f} {r['b5']/N:9.4f} {r['b17']/N:10.4f} "
            f"{r['mean_K']:8.3f} {r['k2']:9.2f} {r['k3']:10.1f}"
        )
    xs = [r["ln_n"] for r in threenm1]
    for name, ys, th in [
        ("d(k1)/d(ln n)", [r["mean_K"] for r in threenm1], TH_K1),
        ("d(k2)/d(ln n)", [r["k2"] for r in threenm1], TH_K2),
        ("d(k3)/d(ln n)", [r["k3"] for r in threenm1], TH_K3_GEOM),
    ]:
        b, se, (lo, hi) = ols_slope(xs, ys)
        print(f"{name:<15}: slope={b:10.4f} (SE={se:7.4f}), 95% CI=[{lo:10.4f}, {hi:10.4f}] | Geom={th:10.4f} ({'IN' if lo <= th <= hi else 'OUT'})")

    print(f"\n=== 3. 5n + 1 SUPERCRITICAL CRAMÉR-LUNDBERG CAPTURE LAW (exact theta* = {THETA5_EXACT:.8f}) ===")
    print(f"{'Scale':<6} {'N':>8} {'cap':>6} {'P(cap)':>10} {'le100':>6} {'P(<=100)':>10} {'esc':>8}")
    for r in fivenp1:
        print(
            f"{r['label']:<6} {r['count']:8d} {r['cap']:6d} {r['cap']/r['count']:10.6f} "
            f"{r['le100']:6d} {r['le100']/r['count']:10.6f} {r['esc']:8d}"
        )
    for label, field in [("Cycle capture {1,13,17}", "cap"), ("Downward hit <= 100", "le100")]:
        th_hat, c_hat, (lo, hi), lrt, p_val, c_th = fit_poisson_5np1(fivenp1, field)
        tot_ev = sum(r[field] for r in fivenp1)
        print(
            f"{label:<25} ({tot_ev:5d} events): theta_hat={th_hat:.5f}, 95% CI=[{lo:.5f}, {hi:.5f}] | "
            f"LRT vs {THETA5_EXACT:.5f} = {lrt:.4f}, p = {p_val:.4f} ({'IN' if lo <= THETA5_EXACT <= hi else 'OUT'})"
        )
        if field == "cap":
            c_cap_exact = c_th
        else:
            c_100_exact = c_th

    hist27 = fold_hist(bulk243, 27)
    write_svg(hist27, pi27, fivenp1, c_cap_exact, c_100_exact)
    print(f"\nWrote {SVG_OUT.name}")


if __name__ == "__main__":
    main()

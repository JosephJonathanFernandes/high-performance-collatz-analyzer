#!/usr/bin/env python3
"""
Topic 16: Williams 3D Bessel-Bridge Entropic Repulsion, Terminal-Funnel
Variance Collapse, and Crandall Phase-Transition Universality (a = 3, 5, 7, 9).

Reads:  data/topic16_bessel_crandall_raw.csv
Writes: data/bessel3_bridge_and_crandall.svg
"""

import csv
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_CSV = ROOT / "data" / "topic16_bessel_crandall_raw.csv"
SVG_OUT = ROOT / "data" / "bessel3_bridge_and_crandall.svg"

LN2 = math.log(2.0)
LN3 = math.log(3.0)
ABS_M = 2.0 * LN2 - LN3
SIGMA = math.sqrt(2.0) * LN2
D_BRIDGE = (2.0 * LN2 * LN2) / ABS_M  # 3.3401665236...

# Exact Brownian-bridge limits
TH_SUP_M = math.sqrt(math.pi / 8.0)
TH_KS_M = math.sqrt(math.pi / 2.0) * LN2
TH_ARG_M = 0.5
TH_OCC_M = 0.5
TH_AREA_V = 1.0 / 12.0
TH_MID_V = 0.25


def solve_crandall_theta(a: float) -> float:
    """Solve a^theta = 2^(theta + 1) - 1 for the non-trivial real root theta*(a)."""
    if abs(a - 4.0) < 1e-12:
        return 0.0
    if a < 4.0:
        # Root in (0, inf); at a=3 it is exactly 1
        lo, hi = 1e-9, 50.0
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if (a ** mid) - (2.0 ** (mid + 1.0) - 1.0) < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    # a > 4: root in (-1, 0)
    lo, hi = -0.9999999, -1e-9
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if (a ** mid) - (2.0 ** (mid + 1.0) - 1.0) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load_data():
    funcs = {}
    profs = {}
    funnel = []
    crandall = {7: [], 9: []}
    with RAW_CSV.open("r", newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            tag = row[0]
            if tag == "BRIDGE_FUNC":
                key = (row[1], row[2])
                funcs[key] = {
                    "mode": row[1],
                    "label": row[2],
                    "M": int(row[3]),
                    "N": int(row[4]),
                    "mean_x": float(row[5]),
                    "mean_ov": float(row[6]),
                    "sup_m": float(row[7]),
                    "sup_v": float(row[8]),
                    "ks_m": float(row[9]),
                    "ks_v": float(row[10]),
                    "arg_m": float(row[11]),
                    "arg_v": float(row[12]),
                    "occ_m": float(row[13]),
                    "occ_v": float(row[14]),
                    "area_m": float(row[15]),
                    "area_v": float(row[16]),
                }
            elif tag == "BRIDGE_PROF":
                key = (row[1], row[2])
                profs.setdefault(key, []).append({
                    "t": float(row[4]),
                    "mean_Z": float(row[5]),
                    "var_Z": float(row[6]),
                    "mean_B": float(row[7]),
                })
            elif tag == "TERMINAL_FUNNEL":
                funnel.append({
                    "r": int(row[1]),
                    "count": int(row[2]),
                    "mean_ln": float(row[3]),
                    "var_ln": float(row[4]),
                    "excess": float(row[5]),
                    "uniq": int(row[6]),
                    "top1_node": int(row[7]),
                    "top1_frac": float(row[8]),
                    "top3_frac": float(row[9]),
                })
            elif tag == "CRANDALL":
                a = int(row[1])
                lo, hi = int(row[3]), int(row[4])
                crandall[a].append({
                    "label": row[2],
                    "lo": lo,
                    "hi": hi,
                    "mean_n": 0.5 * (lo + hi),
                    "ln_n": float(row[6]),
                    "count": int(row[5]),
                    "hit_le1000": int(row[7]),
                    "hit_le100": int(row[8]),
                    "hit_1": int(row[9]),
                    "escaped": int(row[10]),
                    "timeout": int(row[11]),
                })
    return funcs, profs, funnel, crandall


def exact_bessel3_bridge_mc(x_val: float, ts, n_draws: int = 100000, seed: int = 1600):
    """Exact Williams 3D Bessel-bridge marginal E[Z(t)] and Var(Z(t)) at fixed K = x/|m|."""
    rng = random.Random(seed)
    sc = math.sqrt(D_BRIDGE * x_val)
    k_eff = x_val / ABS_M
    means = []
    vars_ = []
    gauss = rng.gauss
    sqrt = math.sqrt
    for t in ts:
        st = SIGMA * sqrt(k_eff * t * (1.0 - t))
        st2 = st * st
        base = (1.0 - t) * x_val
        s1 = 0.0
        s2 = 0.0
        for _ in range(n_draws):
            z1 = gauss(0.0, 1.0)
            z2 = gauss(0.0, 1.0)
            z3 = gauss(0.0, 1.0)
            dx = base + st * z1
            r3 = sqrt(dx * dx + st2 * (z2 * z2 + z3 * z3))
            b_val = (r3 - base) / sc
            s1 += b_val
            s2 += b_val * b_val
        m = s1 / n_draws
        v = (s2 / n_draws) - m * m
        means.append(m)
        vars_.append(v)
    return means, vars_


def ols_line(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    s2 = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys)) / (n - 2)
    se_a = math.sqrt(s2 * (1.0 / n + (mx * mx) / sxx))
    # Exact t_{0.975, df=3} = 3.182446305 for n = 5
    t_crit = 3.1824463 if n == 5 else 2.7764451
    return a, b, se_a, (a - t_crit * se_a, a + t_crit * se_a)


def fit_poisson_crandall(rows, field: str, theta_exact: float):
    """Exact Poisson MLE for count_i ~ Poisson(N_i * C * mean_n_i^theta)."""
    tot_k = sum(r[field] for r in rows)
    if tot_k == 0:
        return None

    def ll_at(theta):
        denom = sum(r["count"] * (r["mean_n"] ** theta) for r in rows)
        C = tot_k / denom
        ll = 0.0
        for r in rows:
            lam = r["count"] * C * (r["mean_n"] ** theta)
            k = r[field]
            ll += k * math.log(max(1e-300, lam)) - lam - math.lgamma(k + 1)
        return ll, C

    a_lo, a_hi = -1.5, 0.2
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = a_hi - gr * (a_hi - a_lo)
    d = a_lo + gr * (a_hi - a_lo)
    for _ in range(90):
        if ll_at(c)[0] > ll_at(d)[0]:
            a_hi = d
        else:
            a_lo = c
        c = a_hi - gr * (a_hi - a_lo)
        d = a_lo + gr * (a_hi - a_lo)
    th_hat = 0.5 * (a_lo + a_hi)
    ll_max, c_hat = ll_at(th_hat)
    ll_th, c_th = ll_at(theta_exact)
    lrt = 2.0 * (ll_max - ll_th)
    p_val = math.erfc(math.sqrt(max(0.0, lrt) / 2.0))

    target = ll_max - 3.8414588 / 2.0
    lo_a, lo_b = -1.5, th_hat
    for _ in range(60):
        m = 0.5 * (lo_a + lo_b)
        if ll_at(m)[0] < target:
            lo_a = m
        else:
            lo_b = m
    hi_a, hi_b = th_hat, 0.2
    for _ in range(60):
        m = 0.5 * (hi_a + hi_b)
        if ll_at(m)[0] > target:
            hi_a = m
        else:
            hi_b = m
    return th_hat, c_hat, (lo_b, hi_a), lrt, p_val, c_th, tot_k


def write_svg(ts, bessel_means, bulk16, full16, crandall_pts):
    W, H = 1040, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        '<style>',
        '  .title { font: 700 14.5px system-ui, -apple-system, sans-serif; fill: #f8fafc; }',
        '  .sub { font: 400 11.1px system-ui, -apple-system, sans-serif; fill: #94a3b8; }',
        '  .axis { stroke: #475569; stroke-width: 1.2; }',
        '  .grid { stroke: #1e293b; stroke-width: 1; }',
        '  .tick { font: 400 10.5px ui-monospace, monospace; fill: #cbd5e1; }',
        '  .lbl { font: 600 11.5px system-ui, -apple-system, sans-serif; fill: #e2e8f0; }',
        '  .leg { font: 500 10.5px system-ui, -apple-system, sans-serif; fill: #e2e8f0; }',
        '</style>',
    ]

    # --- Panel A: Williams 3D Bessel-Bridge Entropic Repulsion at 10^16 ---
    px, py, pw, ph = 66, 62, 434, 305
    lines.append(f'<text x="{px}" y="28" class="title">A. 3D Bessel-Bridge Repulsion &amp; Terminal Spike (10¹⁶)</text>')
    lines.append(f'<text x="{px}" y="46" class="sub">Mean bridge E[Zₙ(t)] across 300k orbits: M=10⁶ vs M=1 vs Williams BES(3)</text>')

    x_min, x_max = 0.0, 1.0
    y_min, y_max = 0.0, 0.42

    def sx(v):
        return px + (v - x_min) / (x_max - x_min) * pw

    def sy(v):
        return py + ph - (v - y_min) / (y_max - y_min) * ph

    for yv in [0.0, 0.1, 0.2, 0.3, 0.4]:
        yy = sy(yv)
        lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{px-8}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for xv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        xx = sx(xv)
        lines.append(f'<line x1="{xx:.1f}" y1="{py}" x2="{xx:.1f}" y2="{py+ph}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{py+ph+16}" text-anchor="middle" class="tick">{xv:.1f}</text>')
    lines.append(f'<line x1="{px}" y1="{py}" x2="{px}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<line x1="{px}" y1="{py+ph}" x2="{px+pw}" y2="{py+ph}" class="axis"/>')
    lines.append(f'<text x="{px+pw/2:.1f}" y="{py+ph+38}" text-anchor="middle" class="lbl">Normalized Stopping-Time Fraction t = j / K</text>')
    lines.append(f'<text x="18" y="{py+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 18 {py+ph/2:.1f})" class="lbl">Mean Normalized Bridge E[Zₙ(t)]</text>')

    # Build curves anchored at (0,0) and (1,0)
    bess_pts = [(0.0, 0.0)] + list(zip(ts, bessel_means)) + [(1.0, 0.0)]
    bulk_pts = [(0.0, 0.0)] + [(r["t"], r["mean_Z"]) for r in bulk16] + [(1.0, 0.0)]
    full_pts = [(0.0, 0.0)] + [(r["t"], r["mean_Z"]) for r in full16] + [(1.0, 0.0)]

    lines.append(f'<polyline fill="none" stroke="#22c55e" stroke-width="2.2" stroke-dasharray="6,3" points="{" ".join(f"{sx(t):.1f},{sy(v):.1f}" for t, v in bess_pts)}"/>')
    lines.append(f'<polyline fill="none" stroke="#38bdf8" stroke-width="2.2" points="{" ".join(f"{sx(t):.1f},{sy(v):.1f}" for t, v in bulk_pts)}"/>')
    lines.append(f'<polyline fill="none" stroke="#f97316" stroke-width="2.2" points="{" ".join(f"{sx(t):.1f},{sy(v):.1f}" for t, v in full_pts)}"/>')
    for r in bulk16:
        lines.append(f'<circle cx="{sx(r["t"]):.1f}" cy="{sy(r["mean_Z"]):.1f}" r="3.1" fill="#38bdf8" stroke="#0f172a" stroke-width="0.8"/>')
    for r in full16:
        lines.append(f'<circle cx="{sx(r["t"]):.1f}" cy="{sy(r["mean_Z"]):.1f}" r="3.1" fill="#f97316" stroke="#0f172a" stroke-width="0.8"/>')

    # Annotate t = 0.90 terminal spike & variance collapse
    r90_full = next(r for r in full16 if abs(r["t"] - 0.90) < 1e-6)
    r90_bulk = next(r for r in bulk16 if abs(r["t"] - 0.90) < 1e-6)
    var_ratio = r90_bulk["var_Z"] / r90_full["var_Z"]
    lines.append(
        f'<text x="{sx(0.88)-6:.1f}" y="{sy(r90_full["mean_Z"])-10:.1f}" text-anchor="end" class="tick" fill="#fdba74">'
        f't=0.90 spike ({r90_full["mean_Z"]:.3f}, {var_ratio:.1f}× var drop)</text>'
    )

    lines.append(f'<rect x="{px+12}" y="{py+10}" width="248" height="72" rx="6" fill="#1e293b" stroke="#334155"/>')
    for idx, (col, dash, lbl) in enumerate([
        ("#22c55e", 'stroke-dasharray="5,3"', "Williams 3D Bessel (M=10⁶ x=23.4)"),
        ("#38bdf8", "", "Bulk-stopped Collatz (M=10⁶)"),
        ("#f97316", "", "Full Collatz (M=1, terminal funnel)"),
    ]):
        yy = ly = py + 26 + idx * 19
        lines.append(f'<line x1="{px+22}" y1="{yy}" x2="{px+42}" y2="{yy}" stroke="{col}" stroke-width="2.2" {dash}/>')
        lines.append(f'<text x="{px+48}" y="{yy+4}" class="leg">{lbl}</text>')

    # --- Panel B: Unified Crandall Phase Transition theta*(a) ---
    qx, qy, qw, qh = 576, 62, 424, 305
    lines.append(f'<text x="{qx}" y="28" class="title">B. Crandall Phase Transition θ*(a) for an+1 Maps</text>')
    lines.append(f'<text x="{qx}" y="46" class="sub">Exact root of a^θ = 2^(θ+1) − 1 vs Poisson MLEs (a = 3, 5, 7, 9)</text>')

    ax_min, ax_max = 2.5, 10.5
    ty_min, ty_max = -1.0, 1.35

    def qsx(v):
        return qx + (v - ax_min) / (ax_max - ax_min) * qw

    def qsy(v):
        return qy + qh - (v - ty_min) / (ty_max - ty_min) * qh

    for yv in [-0.8, -0.4, 0.0, 0.4, 0.8, 1.2]:
        yy = qsy(yv)
        cls = "axis" if abs(yv) < 1e-9 else "grid"
        lines.append(f'<line x1="{qx}" y1="{yy:.1f}" x2="{qx+qw}" y2="{yy:.1f}" class="{cls}"/>')
        lines.append(f'<text x="{qx-7}" y="{yy+4:.1f}" text-anchor="end" class="tick">{yv:+.1f}</text>')
    for xv in [3, 4, 5, 6, 7, 8, 9, 10]:
        xx = qsx(xv)
        lines.append(f'<line x1="{xx:.1f}" y1="{qy}" x2="{xx:.1f}" y2="{qy+qh}" class="grid"/>')
        lines.append(f'<text x="{xx:.1f}" y="{qy+qh+16}" text-anchor="middle" class="tick">{xv}</text>')
    lines.append(f'<line x1="{qx}" y1="{qy}" x2="{qx}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<line x1="{qx}" y1="{qy+qh}" x2="{qx+qw}" y2="{qy+qh}" class="axis"/>')
    lines.append(f'<text x="{qx+qw/2:.1f}" y="{qy+qh+38}" text-anchor="middle" class="lbl">Multiplier a in Sₐ(n) = (an + 1) / 2^v₂</text>')
    lines.append(f'<text x="{qx-50}" y="{qy+qh/2:.1f}" text-anchor="middle" transform="rotate(-90 {qx-50} {qy+qh/2:.1f})" class="lbl">Martingale Exponent θ*(a)</text>')

    # Critical boundary a_c = 4
    lines.append(f'<line x1="{qsx(4.0):.1f}" y1="{qy}" x2="{qsx(4.0):.1f}" y2="{qy+qh}" stroke="#f43f5e" stroke-width="1.4" stroke-dasharray="5,4"/>')
    lines.append(f'<text x="{qsx(4.0)+5:.1f}" y="{qy+16}" class="tick" fill="#fda4af">aᶜ = 4 (critical)</text>')
    lines.append(f'<text x="{qx+10}" y="{qsy(1.22):.1f}" class="tick" fill="#86efac">Subcritical</text>')
    lines.append(f'<text x="{qx+qw-10}" y="{qsy(-0.92):.1f}" text-anchor="end" class="tick" fill="#fbbf24">Supercritical</text>')

    # Exact curve
    c_pts = []
    for i in range(161):
        av = 2.75 + i * (7.55 / 160.0)
        th = solve_crandall_theta(av)
        if ty_min <= th <= ty_max:
            c_pts.append(f"{qsx(av):.1f},{qsy(th):.1f}")
    lines.append(f'<polyline fill="none" stroke="#38bdf8" stroke-width="2.4" points="{" ".join(c_pts)}"/>')

    # Empirical points with 95% CI bars
    for a_val, est, lo, hi, lbl in crandall_pts:
        xx = qsx(a_val)
        yy = qsy(est)
        ylo = qsy(lo)
        yhi = qsy(hi)
        lines.append(f'<line x1="{xx:.1f}" y1="{ylo:.1f}" x2="{xx:.1f}" y2="{yhi:.1f}" stroke="#fbbf24" stroke-width="2.0"/>')
        lines.append(f'<line x1="{xx-4:.1f}" y1="{ylo:.1f}" x2="{xx+4:.1f}" y2="{ylo:.1f}" stroke="#fbbf24" stroke-width="1.6"/>')
        lines.append(f'<line x1="{xx-4:.1f}" y1="{yhi:.1f}" x2="{xx+4:.1f}" y2="{yhi:.1f}" stroke="#fbbf24" stroke-width="1.6"/>')
        lines.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.5" fill="#fbbf24" stroke="#0f172a" stroke-width="1.2"/>')
        dy = -10 if a_val == 3 else (18 if a_val == 5 else -14)
        if a_val == 9:
            dy = -18
        anchor = "start" if a_val == 3 else "middle"
        dx = 8 if a_val == 3 else 0
        lines.append(f'<text x="{xx+dx:.1f}" y="{yy+dy:.1f}" text-anchor="{anchor}" class="tick" fill="#fde68a">{lbl}</text>')

    # Legend Panel B
    lx, ly = qx + qw - 236, qy + 10
    lines.append(f'<rect x="{lx}" y="{ly}" width="226" height="52" rx="6" fill="#1e293b" stroke="#334155"/>')
    lines.append(f'<line x1="{lx+10}" y1="{ly+18}" x2="{lx+30}" y2="{ly+18}" stroke="#38bdf8" stroke-width="2.4"/>')
    lines.append(f'<text x="{lx+36}" y="{ly+22}" class="leg">Exact a^θ = 2^(θ+1) − 1</text>')
    lines.append(f'<circle cx="{lx+20}" cy="{ly+38}" r="4.0" fill="#fbbf24"/>')
    lines.append(f'<text x="{lx+36}" y="{ly+42}" class="leg">Poisson MLE &amp; 95% CI</text>')

    lines.append('</svg>')
    SVG_OUT.write_text("\n".join(lines) + "\n")


def main():
    funcs, profs, funnel, crandall = load_data()

    x16 = funcs[("bulk", "1e16")]["mean_x"]
    x17 = funcs[("bulk", "1e17")]["mean_x"]
    bulk16 = profs[("bulk", "1e16")]
    bulk17 = profs[("bulk", "1e17")]
    full16 = profs[("full", "1e16")]
    ts = [r["t"] for r in bulk16]

    print(f"=== 1. WILLIAMS 3D BESSEL-BRIDGE PROFILE (10^16 BULK x={x16:.4f} & 10^17 BULK x={x17:.4f}) ===")
    bessel_m, bessel_v = exact_bessel3_bridge_mc(x16, ts, n_draws=100000, seed=1600)
    print(f"D_bridge = {D_BRIDGE:.8f}, sqrt(D/x16) = {math.sqrt(D_BRIDGE / x16):.6f}")
    print(f"{'t':>4} | {'BES3_m':>8} {'B16_m':>8} {'ramp_m':>8} {'B16_Bnats':>10} {'D*t':>8} | {'BES3_v':>8} {'B16_v':>8} {'F16_m':>8} {'F16_v':>8} {'t(1-t)':>8}")
    for i, t in enumerate(ts):
        ramp_m = t * math.sqrt(D_BRIDGE / x16)
        r16 = bulk16[i]
        f16 = full16[i]
        print(
            f"{t:4.2f} | {bessel_m[i]:+8.4f} {r16['mean_Z']:+8.4f} {ramp_m:+8.4f} {r16['mean_B']:+10.4f} {D_BRIDGE*t:8.4f} | "
            f"{bessel_v[i]:8.4f} {r16['var_Z']:8.4f} {f16['mean_Z']:+8.4f} {f16['var_Z']:8.4f} {t*(1-t):8.4f}"
        )

    max_abs_err_16 = max(abs(bulk16[i]["mean_Z"] - bessel_m[i]) for i in range(len(ts)))
    print(f"\nMax |E[Z_bulk_1e16(t)] - E[BES3(t)]| across t=0.05..0.95: {max_abs_err_16:.5f}")
    print(f"10^17 bulk midpoint (t=0.50): mean_Z={bulk17[9]['mean_Z']:+.5f}, mean_B={bulk17[9]['mean_B']:+.5f} (D/2={D_BRIDGE/2:.5f}), var_Z={bulk17[9]['var_Z']:.5f} (0.25)")
    print(f"10^16 t=0.90 terminal spike: bulk={bulk16[17]['mean_Z']:+.5f} (var={bulk16[17]['var_Z']:.5f}) vs full={full16[17]['mean_Z']:+.5f} (var={full16[17]['var_Z']:.5f}), var_ratio={bulk16[17]['var_Z']/full16[17]['var_Z']:.2f}x")

    print("\n=== 2. BULK-STOPPED (M=10^6, 1e10..1e17) PATH FUNCTIONALS & 1/sqrt(x) EXTRAPOLATION ===")
    bulk_keys = [("bulk", k) for k in ("1e10", "1e12", "1e14", "1e16", "1e17")]
    inv_sx = [1.0 / math.sqrt(funcs[k]["mean_x"]) for k in bulk_keys]
    print(f"{'Scale':<6} {'mean_x':>7} {'E[ov]':>7} {'sup_m':>8} {'ks_m':>8} {'arg_m':>8} {'occ_m':>8} {'area_v':>8} {'var_0.5':>8}")
    for k in bulk_keys:
        f = funcs[k]
        v05 = profs[k][9]["var_Z"]
        print(
            f"{k[1]:<6} {f['mean_x']:7.3f} {f['mean_ov']:7.4f} {f['sup_m']:8.4f} {f['ks_m']:8.4f} "
            f"{f['arg_m']:8.4f} {f['occ_m']:8.4f} {f['area_v']:8.4f} {v05:8.4f}"
        )
    print("\n1/sqrt(x) OLS extrapolations (df=3, t_crit=3.1824):")
    for name, ys, th in [
        ("sup_m", [funcs[k]["sup_m"] for k in bulk_keys], TH_SUP_M),
        ("ks_m", [funcs[k]["ks_m"] for k in bulk_keys], TH_KS_M),
        ("arg_m", [funcs[k]["arg_m"] for k in bulk_keys], TH_ARG_M),
        ("occ_m", [funcs[k]["occ_m"] for k in bulk_keys], TH_OCC_M),
        ("area_v", [funcs[k]["area_v"] for k in bulk_keys], TH_AREA_V),
        ("var_Z(0.50)", [profs[k][9]["var_Z"] for k in bulk_keys], TH_MID_V),
    ]:
        a, b, se_a, (lo, hi) = ols_line(inv_sx, ys)
        print(f"  {name:<12}: a={a:8.5f} (SE={se_a:.5f}), 95% CI=[{lo:8.5f}, {hi:8.5f}] | BB={th:8.5f} ({'IN' if lo <= th <= hi else 'OUT'})")

    print("\n=== 3. ARITHMETIC TERMINAL FUNNEL PROFILE (10^16, 300k ORBITS WITH K >= 25) ===")
    print(f"{'r':>2} {'mean_ln':>8} {'var_ln':>8} {'excess':>8} {'uniq':>6} {'top1':>8} {'top1_%':>8} {'top3_%':>8}")
    for row in funnel:
        if row["r"] <= 12:
            print(
                f"{row['r']:2d} {row['mean_ln']:8.4f} {row['var_ln']:8.4f} {row['excess']:+8.4f} "
                f"{row['uniq']:6d} {row['top1_node']:8d} {100*row['top1_frac']:7.2f}% {100*row['top3_frac']:7.2f}%"
            )
        else:
            print(f"{row['r']:2d} {row['mean_ln']:8.4f} {row['var_ln']:8.4f} {row['excess']:+8.4f}      -        -        -        -")

    print("\n=== 4. CRANDALL SUPERCRITICAL PHASE-TRANSITION UNIVERSALITY (a = 7, 9) ===")
    mle_summary = {}
    for a_val in (7, 9):
        th_ex = solve_crandall_theta(float(a_val))
        rows = crandall[a_val]
        print(f"\n--- {a_val}n + 1 (exact theta* = {th_ex:.10f}, decade factor = {10**th_ex:.6f}) ---")
        print(f"{'Scale':<5} {'N':>7} {'<=1000':>7} {'<=100':>6} {'hit_1':>6} {'esc':>7} {'to':>3}")
        for r in rows:
            print(f"{r['label']:<5} {r['count']:7d} {r['hit_le1000']:7d} {r['hit_le100']:6d} {r['hit_1']:6d} {r['escaped']:7d} {r['timeout']:3d}")
        fields = ["hit_le1000", "hit_le100", "hit_1"] if a_val == 7 else ["hit_le1000", "hit_le100"]
        for subset_name, sub_rows in [("1e4..1e8", rows), ("1e5..1e8", rows[1:])]:
            for field in fields:
                res = fit_poisson_crandall(sub_rows, field, th_ex)
                if res is None:
                    continue
                th_hat, c_hat, (lo, hi), lrt, p_val, c_th, tot_k = res
                in_flag = "IN" if lo <= th_ex <= hi else "OUT"
                print(
                    f"  [{subset_name}] {field:<10} ({tot_k:5d} ev): theta_hat={th_hat:+.5f}, "
                    f"95% CI=[{lo:+.5f}, {hi:+.5f}], LRT={lrt:.4f}, p={p_val:.4f} ({in_flag})"
                )
                if subset_name == "1e5..1e8" and field == "hit_le1000":
                    mle_summary[a_val] = (th_hat, lo, hi, p_val, th_ex, tot_k)

    print("\n=== 5. UNIFIED 4-MAP CRANDALL PHASE-TRANSITION TABLE (a = 3, 5, 7, 9) ===")
    crandall_pts = [
        (3, 0.99987, 0.99542, 1.00433, "3n+1 (+1.000)"),
        (5, -0.34803, -0.35531, -0.34077, "5n+1 (−0.348)"),
        (7, mle_summary[7][0], mle_summary[7][1], mle_summary[7][2], f"7n+1 ({mle_summary[7][0]:+.3f})"),
        (9, mle_summary[9][0], mle_summary[9][1], mle_summary[9][2], f"9n+1 ({mle_summary[9][0]:+.3f})"),
    ]
    for a_val, est, lo, hi, _ in crandall_pts:
        th_ex = solve_crandall_theta(float(a_val))
        print(f"  a={a_val}: exact={th_ex:+.6f}, MLE={est:+.5f}, 95% CI=[{lo:+.5f}, {hi:+.5f}] ({'IN' if lo <= th_ex <= hi else 'OUT'})")

    write_svg(ts, bessel_m, bulk16, full16, crandall_pts)
    print(f"\nWrote {SVG_OUT.name}")


if __name__ == "__main__":
    main()

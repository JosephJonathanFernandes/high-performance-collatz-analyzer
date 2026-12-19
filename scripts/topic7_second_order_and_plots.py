#!/usr/bin/env python3
"""
Topic 7 Research Script:
  1. Direct comparison of REAL exact 128-bit Collatz disjoint shells (1M -> 100B)
     against:
       (a) Continuous Inverse Gaussian benchmark: ln(3/4) - sigma^2 / x
       (b) Pure discrete Syracuse RW: X_j = ln(3) - V_j*ln(2), V_j ~ Geom(1/2)
       (c) Perturbed Syracuse RW: adds exact +ln(1 + 1/(3*e^pos)) at every step
     Tests whether the remaining gap between pure RW and real Collatz trajectories
     is explained by the +1 perturbation or residual arithmetic correlation.
  2. Fits the second-order O(1/x^2) term of E[S_tau / tau] - (ln(3/4) - sigma^2 / x).
  3. Generates two zero-dependency, publication-grade vector SVG figures:
       - data/disjoint_shell_scaling.svg
       - data/renewal_cancellation.svg

Pure Python 3 stdlib (deterministic RNG seed).
"""

import csv
import math
import random

LN2 = math.log(2.0)
LN3 = math.log(3.0)
M_DRIFT = math.log(3.0 / 4.0)
SIGMA2 = 2.0 * LN2 * LN2
CSV_PATH = "data/csv/exact_drift_decomposition_100000000000.csv"


def simpson_avg_inv_ln(a, b, r=1, steps=2000):
    ua, ub = math.log(a), math.log(b)
    if steps % 2 == 1:
        steps += 1
    du = (ub - ua) / steps
    total = 0.0
    for i in range(steps + 1):
        u = ua + i * du
        w = 1.0 if (i == 0 or i == steps) else (4.0 if i % 2 == 1 else 2.0)
        total += w * (u ** (-r)) * math.exp(u - ub)
    return ((du / 3.0) * total) / (1.0 - a / b)


def load_disjoint_shells():
    rows = []
    with open(CSV_PATH) as f:
        for r in csv.DictReader(f):
            rows.append({
                "limit": int(r["limit"]),
                "odd_count": int(r["odd_count"]),
                "mu": float(r["mu"]),
                "mean_neg_ln_over_K": float(r["mean_neg_ln_over_K"]),
                "mean_eps_over_K": float(r["mean_eps_over_K"]),
                "mean_K": float(r["mean_K"]),
                "mean_V": float(r["mean_V"]),
                "mean_inv_K": float(r["mean_inv_K"]),
            })
    shells = []
    for i in range(1, len(rows)):
        p, c = rows[i - 1], rows[i]
        dn = c["odd_count"] - p["odd_count"]
        def dm(k):
            return (c["odd_count"] * c[k] - p["odd_count"] * p[k]) / dn
        mk, mv = dm("mean_K"), dm("mean_V")
        # Exact expected ln(n) over uniform [lo, hi]
        lo, hi = p["limit"], c["limit"]
        mean_ln = (hi * (math.log(hi) - 1.0) - lo * (math.log(lo) - 1.0)) / (hi - lo)
        shells.append({
            "lo": lo,
            "hi": hi,
            "mean_ln": mean_ln,
            "mu_traj": dm("mu"),
            "mu_step": (mk * LN3 - mv * LN2) / mk,
            "mean_K": mk,
            "mean_eps_over_K": dm("mean_eps_over_K"),
            "avg_inv1": simpson_avg_inv_ln(lo, hi, 1),
            "avg_inv2": simpson_avg_inv_ln(lo, hi, 2),
            "avg_inv3": simpson_avg_inv_ln(lo, hi, 3),
        })
    return shells


def simulate_rw_at_x(x, trials, rng, perturbed=False):
    sum_tau = 0.0
    sum_neg_x_tau = 0.0
    sum_S_tau = 0.0
    sum_eps_tau = 0.0
    getbits = rng.getrandbits
    log1p = math.log1p
    exp = math.exp
    for _ in range(trials):
        pos = x
        tau = 0
        eps = 0.0
        while pos > 0.0:
            v = 1
            while getbits(1) == 0:
                v += 1
            if perturbed:
                # Exact Syracuse +1 perturbation when pos is not huge
                dp = log1p(1.0 / (3.0 * exp(pos))) if pos < 35.0 else 0.0
                eps += dp
                pos += (LN3 - v * LN2) + dp
            else:
                pos += LN3 - v * LN2
            tau += 1
        sum_tau += tau
        sum_neg_x_tau += -x / tau
        # Log-drift sum excluding +1 perturbation is (pos - x - eps)
        sum_S_tau += (pos - x - eps) / tau
        sum_eps_tau += eps / tau
    return {
        "x": x,
        "e_tau": sum_tau / trials,
        "e_neg_x_tau": sum_neg_x_tau / trials,
        "e_S_tau": sum_S_tau / trials,
        "e_eps_tau": sum_eps_tau / trials,
    }


def write_disjoint_shell_svg(shells, out_path):
    W, H = 820, 440
    ML, MR, MT, MB = 78, 30, 48, 56
    PW, PH = W - ML - MR, H - MT - MB

    xs = [s["mean_ln"] for s in shells]
    x_min, x_max = 14.5, 27.6
    y_min, y_max = -0.360, -0.278

    def sx(x):
        return ML + (x - x_min) / (x_max - x_min) * PW

    def sy(y):
        return MT + (y_max - y) / (y_max - y_min) * PH

    # Pinned 3-param Model C curve (from docs/DISJOINT_SHELLS_AND_RENEWAL.md)
    b1, b2, b3 = -0.859997, -1.785088, -15.666141
    curve_pts = []
    for k in range(120):
        x = 15.0 + k * (27.2 - 15.0) / 119.0
        y = M_DRIFT + b1 / x + b2 / (x * x) + b3 / (x ** 3)
        curve_pts.append(f"{sx(x):.1f},{sy(y):.1f}")

    traj_pts = " ".join(f"{sx(s['mean_ln']):.1f},{sy(s['mu_traj']):.1f}" for s in shells)
    step_pts = " ".join(f"{sx(s['mean_ln']):.1f},{sy(s['mu_step']):.1f}" for s in shells)

    # Pre-registered 500B point & PI (ln(5e11) = 26.938)
    x500 = math.log(5e11)
    y500, y500_lo, y500_hi = -0.32454050, -0.32480000, -0.32428100

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,Helvetica,Arial,sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{ML + PW/2:.1f}" y="26" text-anchor="middle" font-size="15" font-weight="600" fill="#1f2328">Disjoint-Shell Collatz Drift Scaling (1M to 100B, Exact 128-Bit)</text>',
    ]

    # Grid lines
    for yv in [-0.36, -0.35, -0.34, -0.33, -0.32, -0.31, -0.30, -0.29, -0.28]:
        yy = sy(yv)
        svg.append(f'<line x1="{ML}" y1="{yy:.1f}" x2="{ML+PW}" y2="{yy:.1f}" stroke="#eaeef2" stroke-width="1"/>')
        svg.append(f'<text x="{ML-8}" y="{yy+4:.1f}" text-anchor="end" font-size="11" fill="#57606a">{yv:.2f}</text>')

    for xv in [15, 17, 19, 21, 23, 25, 27]:
        xx = sx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{MT}" x2="{xx:.1f}" y2="{MT+PH}" stroke="#eaeef2" stroke-width="1"/>')
        svg.append(f'<text x="{xx:.1f}" y="{MT+PH+18}" text-anchor="middle" font-size="11" fill="#57606a">{xv}</text>')

    # Axes
    svg.append(f'<rect x="{ML}" y="{MT}" width="{PW}" height="{PH}" fill="none" stroke="#8c959f" stroke-width="1"/>')
    svg.append(f'<text x="{ML + PW/2:.1f}" y="{H-14}" text-anchor="middle" font-size="12" fill="#24292f">Shell mean ln(n)</text>')
    svg.append(f'<text x="20" y="{MT + PH/2:.1f}" text-anchor="middle" font-size="12" fill="#24292f" transform="rotate(-90 20 {MT + PH/2:.1f})">Logarithmic drift per odd step</text>')

    # ln(3/4) heuristic line
    y_h = sy(M_DRIFT)
    svg.append(f'<line x1="{ML}" y1="{y_h:.1f}" x2="{ML+PW}" y2="{y_h:.1f}" stroke="#1a7f37" stroke-width="1.6" stroke-dasharray="6,4"/>')
    svg.append(f'<text x="{ML+8}" y="{y_h-6:.1f}" font-size="10.5" fill="#1a7f37">ln(3/4) = -0.28768 heuristic</text>')

    # Model C pinned curve
    svg.append(f'<polyline points="{" ".join(curve_pts)}" fill="none" stroke="#0969da" stroke-width="1.8" stroke-dasharray="3,3"/>')

    # Data series: mu_step and mu_traj
    svg.append(f'<polyline points="{step_pts}" fill="none" stroke="#9a6700" stroke-width="2"/>')
    for s in shells:
        svg.append(f'<circle cx="{sx(s["mean_ln"]):.1f}" cy="{sy(s["mu_step"]):.1f}" r="3.4" fill="#9a6700"/>')

    svg.append(f'<polyline points="{traj_pts}" fill="none" stroke="#cf222e" stroke-width="2"/>')
    for s in shells:
        svg.append(f'<circle cx="{sx(s["mean_ln"]):.1f}" cy="{sy(s["mu_traj"]):.1f}" r="3.4" fill="#cf222e"/>')

    # Pre-registered 500B point & PI bar
    svg.append(f'<line x1="{sx(x500):.1f}" y1="{sy(y500_lo):.1f}" x2="{sx(x500):.1f}" y2="{sy(y500_hi):.1f}" stroke="#8250df" stroke-width="2.2"/>')
    svg.append(f'<circle cx="{sx(x500):.1f}" cy="{sy(y500):.1f}" r="4.2" fill="#8250df"/>')
    svg.append(f'<text x="{sx(x500)-6:.1f}" y="{sy(y500)-8:.1f}" text-anchor="end" font-size="10" fill="#8250df">500B pending</text>')

    # Legend box
    lx, ly = ML + 18, MT + PH - 96
    svg.extend([
        f'<rect x="{lx}" y="{ly}" width="265" height="82" rx="6" fill="#f6f8fa" stroke="#d0d7de"/>',
        f'<line x1="{lx+10}" y1="{ly+18}" x2="{lx+30}" y2="{ly+18}" stroke="#9a6700" stroke-width="2"/><circle cx="{lx+20}" cy="{ly+18}" r="3" fill="#9a6700"/>',
        f'<text x="{lx+38}" y="{ly+22}" font-size="11" fill="#24292f">Pooled per-step &#956;_step (slower than ln(3/4))</text>',
        f'<line x1="{lx+10}" y1="{ly+38}" x2="{lx+30}" y2="{ly+38}" stroke="#cf222e" stroke-width="2"/><circle cx="{lx+20}" cy="{ly+38}" r="3" fill="#cf222e"/>',
        f'<text x="{lx+38}" y="{ly+42}" font-size="11" fill="#24292f">Per-trajectory &#956;_traj (13 disjoint shells)</text>',
        f'<line x1="{lx+10}" y1="{ly+58}" x2="{lx+30}" y2="{ly+58}" stroke="#0969da" stroke-width="1.8" stroke-dasharray="3,3"/>',
        f'<text x="{lx+38}" y="{ly+62}" font-size="11" fill="#24292f">Model C (pinned ln(3/4), 3-term li basis)</text>',
        '</svg>',
    ])
    with open(out_path, "w") as f:
        f.write("\n".join(svg) + "\n")


def write_renewal_svg(rw_pure, rw_pert, real_shells, out_path):
    W, H = 820, 440
    ML, MR, MT, MB = 78, 30, 48, 56
    PW, PH = W - ML - MR, H - MT - MB

    x_min, x_max = 9.0, 31.0
    y_min, y_max = -0.398, -0.305

    def sx(x):
        return ML + (x - x_min) / (x_max - x_min) * PW

    def sy(y):
        return MT + (y_max - y) / (y_max - y_min) * PH

    ig_pts = " ".join(
        f"{sx(9.5 + k*21.0/119):.1f},{sy(M_DRIFT - SIGMA2/(9.5 + k*21.0/119)):.1f}"
        for k in range(120)
    )
    negx_pts = " ".join(f"{sx(r['x']):.1f},{sy(r['e_neg_x_tau']):.1f}" for r in rw_pure)
    pure_pts = " ".join(f"{sx(r['x']):.1f},{sy(r['e_S_tau']):.1f}" for r in rw_pure)
    pert_pts = " ".join(f"{sx(r['x']):.1f},{sy(r['e_S_tau']):.1f}" for r in rw_pert)

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,Helvetica,Arial,sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{ML + PW/2:.1f}" y="26" text-anchor="middle" font-size="15" font-weight="600" fill="#1f2328">Exact Renewal Overshoot Cancellation &amp; Real Collatz Shells</text>',
    ]

    for yv in [-0.39, -0.38, -0.37, -0.36, -0.35, -0.34, -0.33, -0.32, -0.31]:
        yy = sy(yv)
        svg.append(f'<line x1="{ML}" y1="{yy:.1f}" x2="{ML+PW}" y2="{yy:.1f}" stroke="#eaeef2" stroke-width="1"/>')
        svg.append(f'<text x="{ML-8}" y="{yy+4:.1f}" text-anchor="end" font-size="11" fill="#57606a">{yv:.2f}</text>')

    for xv in [10, 15, 20, 25, 30]:
        xx = sx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{MT}" x2="{xx:.1f}" y2="{MT+PH}" stroke="#eaeef2" stroke-width="1"/>')
        svg.append(f'<text x="{xx:.1f}" y="{MT+PH+18}" text-anchor="middle" font-size="11" fill="#57606a">{xv}</text>')

    svg.append(f'<rect x="{ML}" y="{MT}" width="{PW}" height="{PH}" fill="none" stroke="#8c959f" stroke-width="1"/>')
    svg.append(f'<text x="{ML + PW/2:.1f}" y="{H-14}" text-anchor="middle" font-size="12" fill="#24292f">x = ln(n)</text>')
    svg.append(f'<text x="20" y="{MT + PH/2:.1f}" text-anchor="middle" font-size="12" fill="#24292f" transform="rotate(-90 20 {MT + PH/2:.1f})">Expected drift per odd step</text>')

    svg.append(f'<polyline points="{ig_pts}" fill="none" stroke="#1a7f37" stroke-width="2" stroke-dasharray="6,4"/>')
    svg.append(f'<polyline points="{negx_pts}" fill="none" stroke="#8c959f" stroke-width="1.6" stroke-dasharray="2,3"/>')
    svg.append(f'<polyline points="{pure_pts}" fill="none" stroke="#0969da" stroke-width="2"/>')
    svg.append(f'<polyline points="{pert_pts}" fill="none" stroke="#8250df" stroke-width="2"/>')
    for r in rw_pure:
        svg.append(f'<circle cx="{sx(r["x"]):.1f}" cy="{sy(r["e_S_tau"]):.1f}" r="3.4" fill="#0969da"/>')
    for r in rw_pert:
        svg.append(f'<rect x="{sx(r["x"])-3:.1f}" y="{sy(r["e_S_tau"])-3:.1f}" width="6" height="6" fill="#8250df"/>')
    for s in real_shells:
        svg.append(f'<circle cx="{sx(s["mean_ln"]):.1f}" cy="{sy(s["mu_traj"]):.1f}" r="3.4" fill="#cf222e"/>')

    lx, ly = ML + 18, MT + 14
    svg.extend([
        f'<rect x="{lx}" y="{ly}" width="310" height="106" rx="6" fill="#f6f8fa" stroke="#d0d7de"/>',
        f'<line x1="{lx+10}" y1="{ly+18}" x2="{lx+30}" y2="{ly+18}" stroke="#1a7f37" stroke-width="2" stroke-dasharray="6,4"/>',
        f'<text x="{lx+38}" y="{ly+22}" font-size="11" fill="#24292f">Zero-param IG: ln(3/4) - 2(ln 2)^2 / x</text>',
        f'<line x1="{lx+10}" y1="{ly+38}" x2="{lx+30}" y2="{ly+38}" stroke="#8c959f" stroke-width="1.6" stroke-dasharray="2,3"/>',
        f'<text x="{lx+38}" y="{ly+42}" font-size="11" fill="#24292f">E[-x/&#964;] alone (overshoot NOT cancelled)</text>',
        f'<line x1="{lx+10}" y1="{ly+58}" x2="{lx+30}" y2="{ly+58}" stroke="#0969da" stroke-width="2"/><circle cx="{lx+20}" cy="{ly+58}" r="3" fill="#0969da"/>',
        f'<text x="{lx+38}" y="{ly+62}" font-size="11" fill="#24292f">Pure discrete Syracuse RW E[S/&#964;]</text>',
        f'<line x1="{lx+10}" y1="{ly+78}" x2="{lx+30}" y2="{ly+78}" stroke="#8250df" stroke-width="2"/><rect x="{lx+17}" y="{ly+75}" width="6" height="6" fill="#8250df"/>',
        f'<text x="{lx+38}" y="{ly+82}" font-size="11" fill="#24292f">Perturbed Syracuse RW (+1 shift included)</text>',
        f'<circle cx="{lx+20}" cy="{ly+97}" r="3.4" fill="#cf222e"/>',
        f'<text x="{lx+38}" y="{ly+100}" font-size="11" fill="#24292f">Real exact 128-bit Collatz disjoint shells</text>',
        '</svg>',
    ])
    with open(out_path, "w") as f:
        f.write("\n".join(svg) + "\n")


def main():
    shells = load_disjoint_shells()
    rng_pure = random.Random(20261219)
    rng_pert = random.Random(20261219)
    x_grid = [10.0, 12.0, 15.0, 20.0, 25.0, 30.0]
    trials = 50000

    print("=" * 90)
    print("TOPIC 7: PURE VS PERTURBED (+1 SHIFT) SYRACUSE RW & SECOND-ORDER O(1/x^2) TEST")
    print("=" * 90)
    print(f"Trials per x: {trials:,} (deterministic seed=20261219)\n")
    hdr = f"{'x=ln(n)':>7} | {'IG m-s2/x':>10} | {'Pure RW':>10} | {'Pert RW':>10} | {'eps/tau':>9} | {'Pure-IG':>9} | {'x^2*(P-IG)':>10}"
    print(hdr)
    print("-" * len(hdr))
    rw_pure, rw_pert = [], []
    for x in x_grid:
        rp = simulate_rw_at_x(x, trials, rng_pure, perturbed=False)
        rq = simulate_rw_at_x(x, trials, rng_pert, perturbed=True)
        rw_pure.append(rp)
        rw_pert.append(rq)
        ig = M_DRIFT - SIGMA2 / x
        diff = rp["e_S_tau"] - ig
        print(
            f"{x:7.1f} | {ig:10.6f} | {rp['e_S_tau']:10.6f} | {rq['e_S_tau']:10.6f} | "
            f"{rq['e_eps_tau']:9.6f} | {diff:+9.6f} | {x*x*diff:+10.4f}"
        )

    # Compare directly against the real 128-bit Collatz disjoint shell (50B, 100B]
    last = shells[-1]
    rp_25 = next(r for r in rw_pure if r["x"] == 25.0)
    rq_25 = next(r for r in rw_pert if r["x"] == 25.0)
    ig_25 = M_DRIFT - SIGMA2 / last["mean_ln"]
    print("\nDirect comparison at shell (50B, 100B] (mean ln(n) = %.4f):" % last["mean_ln"])
    print(f"  Zero-param IG (ln(3/4) - s2/x)    : {ig_25:.6f}")
    print(f"  Pure discrete RW (x=25.0)         : {rp_25['e_S_tau']:.6f}")
    print(f"  Perturbed (+1) RW (x=25.0)        : {rq_25['e_S_tau']:.6f}  (eps/tau = {rq_25['e_eps_tau']:.6f})")
    print(f"  Real 128-bit Collatz (50B, 100B]  : {last['mu_traj']:.6f}  (eps/K   = {last['mean_eps_over_K']:.6f})")
    print(f"  Gap (Real - Pure RW)              : {last['mu_traj'] - rp_25['e_S_tau']:+.6f}")
    print(f"  Gap (Real - Perturbed RW)         : {last['mu_traj'] - rq_25['e_S_tau']:+.6f}")

    write_disjoint_shell_svg(shells, "data/disjoint_shell_scaling.svg")
    write_renewal_svg(rw_pure, rw_pert, shells, "data/renewal_cancellation.svg")
    print("\nWrote SVG plots: data/disjoint_shell_scaling.svg, data/renewal_cancellation.svg")


if __name__ == "__main__":
    main()

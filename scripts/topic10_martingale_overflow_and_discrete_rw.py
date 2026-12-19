#!/usr/bin/env python3
"""
Topic 10 Research Script:
  Part A — Exact Cramér–Lundberg Martingale Overflow Scaling Law (theta* = 1):
    For the Syracuse random walk X_j = ln(3) - V_j*ln(2), V_j ~ Geom(1/2),
    E[exp(theta * X_j)] = 3^theta / (2^{theta+1} - 1) equals 1 IDENTICALLY at theta* = 1.
    Thus M_k = exp(S_k) is an exact martingale, predicting:
      P(max n_k > 2^64 | n_0 = n) ~ C_CL * (n / 2^64)^{theta*},  theta* = 1.
    We test this zero-free-parameter exponent against the 1,417 observed uint64_t
    overflows across all 22 strictly disjoint exact 128-bit shells (1M -> 500B)
    via exact Poisson MLE, profile-likelihood 95% CI, Pearson chi-squared test,
    and pre-registered overflow count predictions for 1T and 2T.

  Part B — Integer-Floor Discrete Syracuse Random Walk (Resolving Topic 7's eps/K Gap):
    In Topic 7, the continuous +1-perturbed RW gave E[eps/tau] = 0.00810 at x=25
    vs real Collatz E[eps/K] = 0.00193 because continuous pos approached 0 (e^pos ~ 1).
    Here we enforce the exact odd-integer state floor n_j >= 3 (stopping at n <= 1)
    and compare E[eps/K], E[mu_traj], and E[mu_step] directly against exact 128-bit
    Collatz shells (1M -> 500B).

  Part C — Generates vector SVG plot: data/martingale_overflow_scaling.svg

Pure Python 3 stdlib (deterministic RNG seed).
"""

import csv
import math
import random

LN2 = math.log(2.0)
LN3 = math.log(3.0)
M_DRIFT = math.log(3.0 / 4.0)
U64_MAX = float((1 << 64) - 1)
CSV_500B = "data/csv/exact_drift_decomposition_500000000000.csv"


def load_shells():
    rows = []
    with open(CSV_500B) as f:
        for r in csv.DictReader(f):
            rows.append({
                "limit": int(r["limit"]),
                "odd_count": int(r["odd_count"]),
                "mu": float(r["mu"]),
                "mean_eps_over_K": float(r["mean_eps_over_K"]),
                "mean_K": float(r["mean_K"]),
                "mean_V": float(r["mean_V"]),
                "u64_overflows": int(r["u64_overflows"]),
            })
    shells = []
    for i in range(1, len(rows)):
        p, c = rows[i - 1], rows[i]
        lo, hi = p["limit"], c["limit"]
        dn = c["odd_count"] - p["odd_count"]
        ov = c["u64_overflows"] - p["u64_overflows"]
        dm = lambda k: (c["odd_count"] * c[k] - p["odd_count"] * p[k]) / dn
        mk, mv = dm("mean_K"), dm("mean_V")
        shells.append({
            "lo": lo, "hi": hi, "odd_count": dn, "ov": ov,
            "mid": 0.5 * (lo + hi),
            "mu_traj": dm("mu"),
            "mu_step": (mk * LN3 - mv * LN2) / mk,
            "mean_eps_over_K": dm("mean_eps_over_K"),
            "mean_K": mk,
        })
    return rows, shells


def shell_exposure(lo, hi, theta):
    """Exact integral of 0.5 * (t / U64_MAX)^theta dt over [lo, hi]."""
    a = lo / U64_MAX
    b = hi / U64_MAX
    tp1 = theta + 1.0
    return 0.5 * U64_MAX * (b ** tp1 - a ** tp1) / tp1


def poisson_profile_ll(shells, theta):
    """For fixed theta, closed-form MLE C_hat(theta) and Poisson log-likelihood."""
    exps = [shell_exposure(s["lo"], s["hi"], theta) for s in shells]
    tot_y = sum(s["ov"] for s in shells)
    tot_e = sum(exps)
    c_hat = tot_y / tot_e
    ll = 0.0
    for s, e in zip(shells, exps):
        lam = c_hat * e
        y = s["ov"]
        if y > 0:
            ll += y * math.log(lam) - lam - math.lgamma(y + 1)
        else:
            ll += -lam
    return ll, c_hat, exps


def analyze_martingale_overflows(rows, shells):
    print("=" * 88)
    print("PART A: CRAMÉR–LUNDBERG MARTINGALE OVERFLOW SCALING LAW (EXACT THEORY theta* = 1)")
    print("=" * 88)
    # Verify exact MGF identity phi(1) = 1
    phi_1 = (3.0 ** 1.0) / (2.0 ** 2.0 - 1.0)
    print(f"Exact MGF identity: phi(theta) = 3^theta / (2^(theta+1) - 1) -> phi(1) = {phi_1:.12f}\n")

    # Grid search + golden-section refinement for Poisson MLE theta_hat across ALL 22 disjoint shells
    best_th, best_ll = 1.0, -1e300
    for k in range(500, 1800):
        th = k / 1000.0
        ll, _, _ = poisson_profile_ll(shells, th)
        if ll > best_ll:
            best_ll, best_th = ll, th

    # Refine around best_th
    lo_g, hi_g = best_th - 0.005, best_th + 0.005
    for _ in range(60):
        m1 = lo_g + (hi_g - lo_g) / 3.0
        m2 = hi_g - (hi_g - lo_g) / 3.0
        if poisson_profile_ll(shells, m1)[0] < poisson_profile_ll(shells, m2)[0]:
            lo_g = m1
        else:
            hi_g = m2
    theta_mle = 0.5 * (lo_g + hi_g)
    ll_mle, c_mle, exps_mle = poisson_profile_ll(shells, theta_mle)

    # Profile likelihood 95% CI: ll(theta) >= ll_mle - 0.5 * chi2_{1, 0.95} (1.920729)
    thresh = ll_mle - 1.92072941
    # Bisect left and right bounds
    a_l, b_l = 0.5, theta_mle
    for _ in range(60):
        mid = 0.5 * (a_l + b_l)
        if poisson_profile_ll(shells, mid)[0] >= thresh:
            b_l = mid
        else:
            a_l = mid
    ci_lo = 0.5 * (a_l + b_l)

    a_r, b_r = theta_mle, 1.8
    for _ in range(60):
        mid = 0.5 * (a_r + b_r)
        if poisson_profile_ll(shells, mid)[0] >= thresh:
            a_r = mid
        else:
            b_r = mid
    ci_hi = 0.5 * (a_r + b_r)

    # Evaluate exact martingale null H0: theta = 1.0
    ll_1, c_1, exps_1 = poisson_profile_ll(shells, 1.0)
    lrt_stat = 2.0 * (ll_mle - ll_1)
    # For 1 df chi-squared, p = erfc(sqrt(stat / 2))
    p_lrt = math.erfc(math.sqrt(max(0.0, lrt_stat) / 2.0))

    # Pearson chi-squared across the 11 active shells (20B..500B) where expected > 1
    active = [(s, c_1 * e) for s, e in zip(shells, exps_1) if s["hi"] > 20_000_000_000]
    chi2_p = sum(((s["ov"] - lam) ** 2) / lam for s, lam in active)
    df_p = len(active) - 1  # 1 estimated parameter C_1

    print(f"All 22 disjoint shells (1M -> 500B, total observed uint64 overflows = {rows[-1]['u64_overflows']:,}):")
    print(f"  Poisson MLE exponent theta_hat  : {theta_mle:.5f}")
    print(f"  Profile-likelihood 95% CI       : [{ci_lo:.5f}, {ci_hi:.5f}]  | includes theta*=1? {ci_lo <= 1.0 <= ci_hi}")
    print(f"  Likelihood-ratio test (H0:th=1) : LRT = {lrt_stat:.4f} (1 df), p = {p_lrt:.4f}")
    print(f"  Martingale constant C_CL (th=1) : {c_1:.5f}  (strict Doob upper bound <= 1.0)")
    print(f"  Active-shell Pearson chi^2      : {chi2_p:.2f} on {df_p} df (dispersion = {chi2_p/df_p:.2f})")

    # Also check asymptotic regime N >= 100B (9 shells, 1,381 overflows — excluding low-N (20B,100B] threshold onset)
    hi_shells = [s for s in shells if s["lo"] >= 100_000_000_000]
    best_th_hi, best_ll_hi = 1.0, -1e300
    for k in range(500, 1800):
        th = k / 1000.0
        ll, _, _ = poisson_profile_ll(hi_shells, th)
        if ll > best_ll_hi:
            best_ll_hi, best_th_hi = ll, th
    ll_hi_mle, c_hi_mle, _ = poisson_profile_ll(hi_shells, best_th_hi)
    ll_hi_1, c_hi_1, _ = poisson_profile_ll(hi_shells, 1.0)
    lrt_hi = 2.0 * (ll_hi_mle - ll_hi_1)
    p_lrt_hi = math.erfc(math.sqrt(max(0.0, lrt_hi) / 2.0))
    th_hi = ll_hi_mle - 1.92072941
    al, bl = 0.5, best_th_hi
    for _ in range(50):
        m = 0.5 * (al + bl)
        if poisson_profile_ll(hi_shells, m)[0] >= th_hi:
            bl = m
        else:
            al = m
    ar, br = best_th_hi, 1.8
    for _ in range(50):
        m = 0.5 * (ar + br)
        if poisson_profile_ll(hi_shells, m)[0] >= th_hi:
            ar = m
        else:
            br = m
    print(f"\nAsymptotic sub-range N >= 100B (9 shells, {sum(s['ov'] for s in hi_shells):,} overflows):")
    print(f"  Poisson MLE exponent theta_hat  : {best_th_hi:.5f}")
    print(f"  Profile-likelihood 95% CI       : [{0.5*(al+bl):.5f}, {0.5*(ar+br):.5f}]  | includes theta*=1? {0.5*(al+bl) <= 1.0 <= 0.5*(ar+br)}")
    print(f"  Likelihood-ratio test (H0:th=1) : LRT = {lrt_hi:.4f} (1 df), p = {p_lrt_hi:.4f}, C_CL = {c_hi_1:.5f}\n")

    print(f"{'Shell (lo, hi]':>17} | {'Obs ovf':>8} | {'Exp (th=1)':>10} | {'Rate (x1e-9)':>12} | {'C_eff=Rate*B/mid':>16}")
    print("-" * 76)
    for s, e in zip(shells, exps_1):
        if s["hi"] <= 20_000_000_000:
            continue
        lam = c_1 * e
        rate = s["ov"] / s["odd_count"]
        c_eff = rate * U64_MAX / s["mid"]
        lbl = f"({s['lo']//10**9}B,{s['hi']//10**9}B]"
        print(f"{lbl:>17} | {s['ov']:>8d} | {lam:>10.2f} | {rate*1e9:>12.4f} | {c_eff:>16.5f}")

    # Pre-registered overflow count predictions for 1T and 2T under theta* = 1
    e_500_1t = shell_exposure(500_000_000_000, 1_000_000_000_000, 1.0)
    e_500_2t = shell_exposure(500_000_000_000, 2_000_000_000_000, 1.0)
    tot_1t = rows[-1]["u64_overflows"] + c_1 * e_500_1t
    tot_2t = rows[-1]["u64_overflows"] + c_1 * e_500_2t
    print(f"\nMartingale (theta*=1, C_CL={c_1:.4f}) cumulative uint64 overflow forecasts:")
    print(f"  At 1T (500B->1T adds ~{c_1*e_500_1t:,.0f}): cumulative ~ {tot_1t:,.0f} overflows")
    print(f"  At 2T (500B->2T adds ~{c_1*e_500_2t:,.0f}): cumulative ~ {tot_2t:,.0f} overflows")
    return theta_mle, (ci_lo, ci_hi), c_1, exps_1


def analyze_integer_floor_rw(shells):
    print("\n" + "=" * 88)
    print("PART B: EXACT ODD-INTEGER FLOOR DISCRETE SYRACUSE RW (RESOLVING TOPIC 7 eps/K GAP)")
    print("=" * 88)
    rng = random.Random(20261219)
    getbits = rng.getrandbits
    log1p = math.log1p

    def run_int_rw(n_start, trials):
        s_mu, s_eps_k, s_K, s_V = 0.0, 0.0, 0.0, 0.0
        for _ in range(trials):
            cur = n_start
            K = 0
            V = 0
            eps = 0.0
            while cur > 1:
                eps += log1p(1.0 / (3.0 * cur))
                v = 1
                while getbits(1) == 0:
                    v += 1
                # Exact odd-integer floor step: keep cur odd >= 1
                nxt = (3 * cur + 1) >> v
                if nxt <= 1:
                    cur = 1
                else:
                    cur = nxt | 1  # project to nearest odd >= 3
                K += 1
                V += v
            mu_n = (K * LN3 - V * LN2) / K
            s_mu += mu_n
            s_eps_k += eps / K
            s_K += K
            s_V += V
        return {
            "mu_traj": s_mu / trials,
            "mu_step": (s_K * LN3 - s_V * LN2) / s_K,
            "eps_over_K": s_eps_k / trials,
            "mean_K": s_K / trials,
        }

    # Compare at 4 exact shell midpoints: (1M,10M], (500M,1B], (50B,100B], (470B,500B]
    targets = [
        ("(1M,10M]", 0),
        ("(500M,1B]", 5),
        ("(50B,100B]", 12),
        ("(470B,500B]", 21),
    ]
    trials = 40000
    print(f"Trials per shell midpoint: {trials:,} (exact odd-integer floor cur >= 3, seed=20261219)\n")
    hdr = (
        f"{'Shell':>12} | {'IntRW mu_tr':>11} | {'Real mu_tr':>11} | {'Diff':>9} | "
        f"{'IntRW eps/K':>11} | {'Real eps/K':>10} | {'IntRW mu_st':>11} | {'Real mu_st':>10}"
    )
    print(hdr)
    print("-" * len(hdr))
    for lbl, idx in targets:
        s = shells[idx]
        n0 = int(s["mid"]) | 1
        res = run_int_rw(n0, trials)
        print(
            f"{lbl:>12} | {res['mu_traj']:>11.6f} | {s['mu_traj']:>11.6f} | {res['mu_traj']-s['mu_traj']:>+9.6f} | "
            f"{res['eps_over_K']:>11.6f} | {s['mean_eps_over_K']:>10.6f} | {res['mu_step']:>11.6f} | {s['mu_step']:>10.6f}"
        )


def write_martingale_svg(shells, c_1, theta_mle, ci, out_path):
    W, H = 820, 440
    ML, MR, MT, MB = 78, 30, 48, 56
    PW, PH = W - ML - MR, H - MT - MB

    active = [s for s in shells if s["hi"] > 20_000_000_000]
    x_min, x_max = 0.0, 520.0  # shell midpoint in Billions
    y_min, y_max = 0.0, 14.0   # overflow rate per 10^9 odd integers

    sx = lambda x: ML + (x - x_min) / (x_max - x_min) * PW
    sy = lambda y: MT + (y_max - y) / (y_max - y_min) * PH

    # Martingale line: rate(n) = C_CL * (n / U64_MAX) * 1e9
    y_end = c_1 * (510e9 / U64_MAX) * 1e9

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,Helvetica,Arial,sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        f'<text x="{ML + PW/2:.1f}" y="26" text-anchor="middle" font-size="15" font-weight="600" fill="#1f2328">Martingale Scaling of uint64 Overflows (1,417 Exact Events, 20B to 500B)</text>',
    ]
    for yv in [0, 2, 4, 6, 8, 10, 12, 14]:
        yy = sy(yv)
        svg.append(f'<line x1="{ML}" y1="{yy:.1f}" x2="{ML+PW}" y2="{yy:.1f}" stroke="#eaeef2" stroke-width="1"/>')
        svg.append(f'<text x="{ML-8}" y="{yy+4:.1f}" text-anchor="end" font-size="11" fill="#57606a">{yv}</text>')
    for xv in [0, 100, 200, 300, 400, 500]:
        xx = sx(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{MT}" x2="{xx:.1f}" y2="{MT+PH}" stroke="#eaeef2" stroke-width="1"/>')
        svg.append(f'<text x="{xx:.1f}" y="{MT+PH+18}" text-anchor="middle" font-size="11" fill="#57606a">{xv}B</text>')

    svg.append(f'<rect x="{ML}" y="{MT}" width="{PW}" height="{PH}" fill="none" stroke="#8c959f" stroke-width="1"/>')
    svg.append(f'<text x="{ML + PW/2:.1f}" y="{H-14}" text-anchor="middle" font-size="12" fill="#24292f">Disjoint shell midpoint n</text>')
    svg.append(f'<text x="20" y="{MT + PH/2:.1f}" text-anchor="middle" font-size="12" fill="#24292f" transform="rotate(-90 20 {MT + PH/2:.1f})">uint64 overflow rate (per 10^9 odd integers)</text>')

    # Exact theta*=1 linear martingale curve
    svg.append(f'<line x1="{sx(0):.1f}" y1="{sy(0):.1f}" x2="{sx(510):.1f}" y2="{sy(y_end):.1f}" stroke="#0969da" stroke-width="2.2" stroke-dasharray="6,4"/>')

    # Observed shell rates with Poisson +/- 1.96*sqrt(ov)/odd_count error bars
    for s in active:
        xb = s["mid"] / 1e9
        rate = (s["ov"] / s["odd_count"]) * 1e9
        se = (math.sqrt(max(1, s["ov"])) / s["odd_count"]) * 1e9
        lo_y = max(0.0, rate - 1.96 * se)
        hi_y = min(y_max, rate + 1.96 * se)
        svg.append(f'<line x1="{sx(xb):.1f}" y1="{sy(lo_y):.1f}" x2="{sx(xb):.1f}" y2="{sy(hi_y):.1f}" stroke="#cf222e" stroke-width="1.5"/>')
        svg.append(f'<circle cx="{sx(xb):.1f}" cy="{sy(rate):.1f}" r="3.8" fill="#cf222e"/>')

    lx, ly = ML + 18, MT + 16
    svg.extend([
        f'<rect x="{lx}" y="{ly}" width="355" height="68" rx="6" fill="#f6f8fa" stroke="#d0d7de"/>',
        f'<line x1="{lx+10}" y1="{ly+20}" x2="{lx+30}" y2="{ly+20}" stroke="#0969da" stroke-width="2.2" stroke-dasharray="6,4"/>',
        f'<text x="{lx+38}" y="{ly+24}" font-size="11" fill="#24292f">Exact martingale (&#952;* = 1): C_CL = {c_1:.4f} (linear in n/2^64)</text>',
        f'<circle cx="{lx+20}" cy="{ly+44}" r="3.8" fill="#cf222e"/>',
        f'<text x="{lx+38}" y="{ly+48}" font-size="11" fill="#24292f">11 disjoint shells (&#177;95% Poisson CI), MLE &#952; = {theta_mle:.3f} [{ci[0]:.3f}, {ci[1]:.3f}]</text>',
        '</svg>',
    ])
    with open(out_path, "w") as f:
        f.write("\n".join(svg) + "\n")


def main():
    rows, shells = load_shells()
    theta_mle, ci, c_1, _ = analyze_martingale_overflows(rows, shells)
    analyze_integer_floor_rw(shells)
    write_martingale_svg(shells, c_1, theta_mle, ci, "data/martingale_overflow_scaling.svg")
    print("\nWrote SVG plot: data/martingale_overflow_scaling.svg")


if __name__ == "__main__":
    main()

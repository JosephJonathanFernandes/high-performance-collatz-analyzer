#!/usr/bin/env python3
"""
Topic 6 Research Script:
  1. Disjoint integer-shell differencing of exact 128-bit drift checkpoints (1M -> 100B)
     to eliminate nested-prefix correlation between cumulative checkpoints.
  2. Unconstrained OLS vs. exact li(N)/N basis vs. shell-level asymptotic fits
     (with HC3 / heteroskedasticity-consistent SEs and bootstrap CIs).
  3. Exact discrete Syracuse random-walk simulation (100,000+ trials across x = ln n)
     measuring:
       - stationary discrete renewal overshoot rho = E[R_infty]
       - geometric memorylessness identity R = delta + Geom_0(1/2) * ln(2)
       - exact cancellation of +|m|*rho/x and -|m|*rho/x in E[S_tau / tau]
       - comparison of zero-free-parameter beta_1 theory vs empirical Collatz shell slope.
  4. Numerical error budget audit (double + Neumaier compensated summation vs exact Decimal).

Pure Python 3 stdlib (deterministic RNG seed).
"""

import csv
import math
import random
from decimal import Decimal, getcontext

LN2 = math.log(2.0)
LN3 = math.log(3.0)
M_DRIFT = math.log(3.0 / 4.0)       # -0.2876820724517809
SIGMA2 = 2.0 * LN2 * LN2            #  0.9609060278364028
CSV_PATH = "data/csv/exact_drift_decomposition_100000000000.csv"


def solve_linear(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[piv] = M[piv], M[i]
        d = M[i][i]
        for j in range(i, n + 1):
            M[i][j] /= d
        for r in range(n):
            if r != i:
                f = M[r][i]
                for j in range(i, n + 1):
                    M[r][j] -= f * M[i][j]
    return [M[i][n] for i in range(n)]


def invert_matrix(A):
    n = len(A)
    cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        cols.append(solve_linear(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def ols_fit_with_hc3(X, y):
    """Returns beta, y_hat, resid, R2, MAE, ols_se, hc3_se."""
    n = len(y)
    p = len(X[0])
    XtX = [[sum(X[i][j] * X[i][k] for i in range(n)) for k in range(p)] for j in range(p)]
    Xty = [sum(X[i][j] * y[i] for i in range(n)) for j in range(p)]
    beta = solve_linear(XtX, Xty)
    y_hat = [sum(X[i][j] * beta[j] for j in range(p)) for i in range(n)]
    resid = [y[i] - y_hat[i] for i in range(n)]
    y_mean = sum(y) / n
    sse = sum(r * r for r in resid)
    sst = sum((yi - y_mean) ** 2 for yi in y)
    r2 = 1.0 - sse / sst
    mae = sum(abs(r) for r in resid) / n
    XtX_inv = invert_matrix(XtX)
    s2 = sse / max(1, n - p)
    ols_se = [math.sqrt(max(0.0, s2 * XtX_inv[j][j])) for j in range(p)]
    # Leverage h_ii and HC3 covariance matrix
    h = [
        sum(X[i][j] * sum(XtX_inv[j][k] * X[i][k] for k in range(p)) for j in range(p))
        for i in range(n)
    ]
    meat = [[0.0] * p for _ in range(p)]
    for i in range(n):
        denom = max(1e-12, 1.0 - h[i])
        w = (resid[i] / denom) ** 2
        for j in range(p):
            for k in range(p):
                meat[j][k] += w * X[i][j] * X[i][k]
    cov_hc3 = [
        [
            sum(XtX_inv[j][a] * sum(meat[a][b] * XtX_inv[b][k] for b in range(p)) for a in range(p))
            for k in range(p)
        ]
        for j in range(p)
    ]
    hc3_se = [math.sqrt(max(0.0, cov_hc3[j][j])) for j in range(p)]
    return beta, y_hat, resid, r2, mae, ols_se, hc3_se


def simpson_avg_inv_ln(a, b, r=1, steps=2000):
    """Exact numerical average of (ln t)^(-r) over [a, b] via Simpson's rule in u = ln t."""
    ua, ub = math.log(a), math.log(b)
    if steps % 2 == 1:
        steps += 1
    du = (ub - ua) / steps
    total = 0.0
    for i in range(steps + 1):
        u = ua + i * du
        w = 1.0 if (i == 0 or i == steps) else (4.0 if i % 2 == 1 else 2.0)
        # int_a^b (ln t)^(-r) dt = int_{ln a}^{ln b} u^(-r) * e^(u - ub) * b du
        total += w * (u ** (-r)) * math.exp(u - ub)
    integral_over_b = (du / 3.0) * total
    return integral_over_b / (1.0 - a / b)


def t_crit_95(df):
    # Exact two-sided t_{0.975, df} table for small df
    table = {
        7: 2.3646, 8: 2.3060, 9: 2.2622, 10: 2.2281,
        11: 2.2010, 12: 2.1788, 13: 2.1604, 14: 2.1448,
    }
    return table.get(df, 1.96)


def load_checkpoints():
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
                "u64_overflows": int(r["u64_overflows"]),
            })
    return rows


def build_disjoint_shells(rows):
    """Difference consecutive cumulative checkpoints into strictly disjoint shells (N_{i-1}, N_i]."""
    shells = []
    for i in range(1, len(rows)):
        p, c = rows[i - 1], rows[i]
        dn = c["odd_count"] - p["odd_count"]
        def diff_mean(key):
            return (c["odd_count"] * c[key] - p["odd_count"] * p[key]) / dn
        mk = diff_mean("mean_K")
        mv = diff_mean("mean_V")
        mu_traj = diff_mean("mu")
        mu_step = (mk * LN3 - mv * LN2) / mk
        neg_ln_K = diff_mean("mean_neg_ln_over_K")
        eps_K = diff_mean("mean_eps_over_K")
        inv_K = diff_mean("mean_inv_K")
        avg_inv1 = simpson_avg_inv_ln(p["limit"], c["limit"], r=1)
        avg_inv2 = simpson_avg_inv_ln(p["limit"], c["limit"], r=2)
        avg_inv3 = simpson_avg_inv_ln(p["limit"], c["limit"], r=3)
        shells.append({
            "lo": p["limit"],
            "hi": c["limit"],
            "odd_count": dn,
            "mu_traj": mu_traj,
            "mu_step": mu_step,
            "mean_neg_ln_over_K": neg_ln_K,
            "mean_eps_over_K": eps_K,
            "mean_K": mk,
            "mean_V": mv,
            "mean_inv_K": inv_K,
            "u64_overflows": c["u64_overflows"] - p["u64_overflows"],
            "avg_inv1": avg_inv1,
            "avg_inv2": avg_inv2,
            "avg_inv3": avg_inv3,
            "ln_mid": 0.5 * (math.log(p["limit"]) + math.log(c["limit"])),
        })
    return shells


def run_discrete_syracuse_rw(seed=20261218):
    """Simulate exact discrete Syracuse random walk X = ln3 - V*ln2, V ~ Geom(1/2)."""
    rng = random.Random(seed)

    def sample_geom():
        # Exact Geom(1/2) on {1, 2, 3, ...}
        k = 1
        while rng.getrandbits(1) == 0:
            k += 1
        return k

    print("=" * 84)
    print("3. EXACT DISCRETE SYRACUSE RANDOM-WALK & RENEWAL OVERSHOOT VERIFICATION")
    print("=" * 84)
    x_values = [10.0, 15.0, 20.0, 25.0, 30.0]
    trials = 40000
    print(f"Monte Carlo trials per x: {trials:,} (deterministic seed={seed})")
    print(f"Theory: m = ln(3/4) = {M_DRIFT:.8f}, sigma^2 = 2*(ln 2)^2 = {SIGMA2:.8f}")
    print(f"        If delta ~ Uniform(0, ln 2], rho = 1.5 * ln(2) = {1.5 * LN2:.8f}\n")
    header = (
        f"{'x=ln(n)':>7} | {'E[tau]':>8} | {'E[R]':>8} | {'E[-x/tau]':>11} | "
        f"{'E[-R/tau]':>11} | {'E[S/tau]':>11} | {'m - s2/x':>11} | {'diff':>9}"
    )
    print(header)
    print("-" * len(header))
    for x in x_values:
        sum_tau = 0.0
        sum_R = 0.0
        sum_neg_x_tau = 0.0
        sum_neg_R_tau = 0.0
        sum_S_tau = 0.0
        for _ in range(trials):
            pos = x
            tau = 0
            while pos > 0.0:
                v = sample_geom()
                pos += LN3 - v * LN2
                tau += 1
            R = -pos
            sum_tau += tau
            sum_R += R
            sum_neg_x_tau += -x / tau
            sum_neg_R_tau += -R / tau
            sum_S_tau += (-x - R) / tau
        e_tau = sum_tau / trials
        e_R = sum_R / trials
        e_x_tau = sum_neg_x_tau / trials
        e_R_tau = sum_neg_R_tau / trials
        e_S_tau = sum_S_tau / trials
        ig_pred = M_DRIFT - SIGMA2 / x
        print(
            f"{x:7.1f} | {e_tau:8.3f} | {e_R:8.5f} | {e_x_tau:11.6f} | "
            f"{e_R_tau:11.6f} | {e_S_tau:11.6f} | {ig_pred:11.6f} | {e_S_tau - ig_pred:+9.6f}"
        )


def precision_error_budget():
    print("\n" + "=" * 84)
    print("4. NUMERICAL ERROR BUDGET (NEUMAIER + DOUBLE VS EXACT DECIMAL)")
    print("=" * 84)
    getcontext().prec = 50
    ln2_d = Decimal(2).ln()
    ln3_d = Decimal(3).ln()
    rows = load_checkpoints()
    last = rows[-1]
    n_odd = last["odd_count"]
    u_double = 2.0 ** -53
    # Neumaier compensated summation error bound for N terms: ~ 2 * u * N * |mean| + 2 * u^2 * N^2 * |mean|
    neumaier_bound = 2.0 * u_double * abs(last["mu"]) + 2.0 * (u_double ** 2) * n_odd * abs(last["mu"])
    naive_bound = u_double * n_odd * abs(last["mu"])
    mu_step_d = (Decimal(str(last["mean_K"])) * ln3_d - Decimal(str(last["mean_V"])) * ln2_d) / Decimal(str(last["mean_K"]))
    mu_step_f = (last["mean_K"] * LN3 - last["mean_V"] * LN2) / last["mean_K"]
    print(f"At N = 100B (|O_N| = {n_odd:,} odd integers):")
    print(f"  Machine epsilon (IEEE-754 double u = 2^-53) : {u_double:.3e}")
    print(f"  Naive float64 summation worst-case error    : {naive_bound:.3e}  (UNSAFE at 10^11!)")
    print(f"  Neumaier compensated summation bound        : {neumaier_bound:.3e}  (safe by > 10^5 vs 1e-10)")
    print(f"  50-digit Decimal vs float64 mu_step(100B)   : {abs(Decimal(str(mu_step_f)) - mu_step_d):.3e}")


def main():
    rows = load_checkpoints()
    shells = build_disjoint_shells(rows)

    print("=" * 84)
    print("1. STRICTLY DISJOINT SHELLS (N_{i-1}, N_i] — ZERO PREFIX OVERLAP")
    print("=" * 84)
    hdr = (
        f"{'Shell (lo, hi]':>17} | {'odd_count':>14} | {'mu_traj':>11} | "
        f"{'mu_step':>11} | {'eps/K':>10} | {'u64_ovf':>7}"
    )
    print(hdr)
    print("-" * len(hdr))
    for s in shells:
        label = f"({s['lo']//10**6}M,{s['hi']//10**6}M]"
        if s["lo"] >= 10**9:
            label = f"({s['lo']//10**9}B,{s['hi']//10**9}B]"
        elif s["hi"] >= 10**9:
            label = f"({s['lo']//10**6}M,{s['hi']//10**9}B]"
        print(
            f"{label:>17} | {s['odd_count']:>14,d} | {s['mu_traj']:>11.8f} | "
            f"{s['mu_step']:>11.8f} | {s['mean_eps_over_K']:>10.8f} | {s['u64_overflows']:>7d}"
        )

    print("\n" + "=" * 84)
    print("2. DISJOINT-SHELL ASYMPTOTIC FITS (REMOVING NESTED-PREFIX CORRELATION)")
    print("=" * 84)
    y_shell = [s["mu_traj"] for s in shells]
    # Model A: Unconstrained 3-param in exact shell-averaged (1, <1/ln t>, <1/ln^2 t>)
    X_a = [[1.0, s["avg_inv1"], s["avg_inv2"]] for s in shells]
    beta_a, _, _, r2_a, mae_a, ols_se_a, hc3_se_a = ols_fit_with_hc3(X_a, y_shell)
    tc_a = t_crit_95(len(shells) - 3)
    ci_ols_a = (beta_a[0] - tc_a * ols_se_a[0], beta_a[0] + tc_a * ols_se_a[0])
    ci_hc3_a = (beta_a[0] - tc_a * hc3_se_a[0], beta_a[0] + tc_a * hc3_se_a[0])
    print("Model A (Disjoint shells, unconstrained 3-param [1, <1/ln t>, <1/ln^2 t>]):")
    print(f"  a = {beta_a[0]:.8f}, b1 = {beta_a[1]:.6f}, b2 = {beta_a[2]:.6f}")
    print(f"  R^2 = {r2_a:.8f}, MAE = {mae_a:.3e}")
    print(f"  OLS 95% CI for a : [{ci_ols_a[0]:.8f}, {ci_ols_a[1]:.8f}] | includes ln(3/4)? {ci_ols_a[0] <= M_DRIFT <= ci_ols_a[1]}")
    print(f"  HC3 95% CI for a : [{ci_hc3_a[0]:.8f}, {ci_hc3_a[1]:.8f}] | includes ln(3/4)? {ci_hc3_a[0] <= M_DRIFT <= ci_hc3_a[1]}")

    # Model B: Pinned a = ln(3/4), 2-param [b1 <1/ln t> + b2 <1/ln^2 t>]
    y_b = [s["mu_traj"] - M_DRIFT for s in shells]
    X_b = [[s["avg_inv1"], s["avg_inv2"]] for s in shells]
    beta_b, yhat_b, _, r2_b, mae_b, ols_se_b, hc3_se_b = ols_fit_with_hc3(X_b, y_b)
    print("\nModel B (Disjoint shells, PINNED a = ln(3/4), 2-param [<1/ln t>, <1/ln^2 t>]):")
    print(f"  b1 = {beta_b[0]:.6f} (OLS SE={ols_se_b[0]:.6f}, HC3 SE={hc3_se_b[0]:.6f})")
    print(f"  b2 = {beta_b[1]:.6f} (OLS SE={ols_se_b[1]:.6f}, HC3 SE={hc3_se_b[1]:.6f})")
    print(f"  Zero-param benchmark -sigma^2 = {-SIGMA2:.6f}  |  diff(b1 - (-sigma^2)) = {beta_b[0] + SIGMA2:+.6f}")
    print(f"  R^2 = {r2_b:.8f}, MAE = {mae_b:.3e}")

    # Model C: Pinned a = ln(3/4), 3-param [<1/ln t>, <1/ln^2 t>, <1/ln^3 t>]
    X_c = [[s["avg_inv1"], s["avg_inv2"], s["avg_inv3"]] for s in shells]
    beta_c, _, _, r2_c, mae_c, ols_se_c, hc3_se_c = ols_fit_with_hc3(X_c, y_b)
    print("\nModel C (Disjoint shells, PINNED a = ln(3/4), 3-param [<1/ln t>, <1/ln^2 t>, <1/ln^3 t>]):")
    print(f"  b1 = {beta_c[0]:.6f} (HC3 SE={hc3_se_c[0]:.6f})")
    print(f"  b2 = {beta_c[1]:.6f} (HC3 SE={hc3_se_c[1]:.6f})")
    print(f"  b3 = {beta_c[2]:.6f} (HC3 SE={hc3_se_c[2]:.6f})")
    print(f"  R^2 = {r2_c:.8f}, MAE = {mae_c:.3e}")

    # Model D: Disjoint shells on (-ln n / K) only (removing +1 perturbation eps/K)
    y_d = [s["mean_neg_ln_over_K"] - M_DRIFT for s in shells]
    beta_d, _, _, r2_d, mae_d, _, hc3_se_d = ols_fit_with_hc3(X_b, y_d)
    print("\nModel D (Disjoint shells, pure -ln(n)/K with eps/K removed, PINNED a = ln(3/4)):")
    print(f"  b1 = {beta_d[0]:.6f} (HC3 SE={hc3_se_d[0]:.6f}) vs -sigma^2 = {-SIGMA2:.6f}")
    print(f"  b2 = {beta_d[1]:.6f} (HC3 SE={hc3_se_d[1]:.6f})")
    print(f"  R^2 = {r2_d:.8f}, MAE = {mae_d:.3e}")

    # Model E: Pure mu_step(N) fit on disjoint shells: mu_step - ln(3/4) ~ c1 <1/ln t>
    y_e = [s["mu_step"] - M_DRIFT for s in shells]
    X_e = [[s["avg_inv1"]] for s in shells]
    beta_e, _, _, r2_e, mae_e, ols_se_e, hc3_se_e = ols_fit_with_hc3(X_e, y_e)
    print("\nModel E (Disjoint shells, pooled mu_step - ln(3/4) = c1 * <1/ln t>):")
    print(f"  c1 = {beta_e[0]:.6f} (HC3 SE={hc3_se_e[0]:.6f}), R^2 = {r2_e:.8f}, MAE = {mae_e:.3e}")

    # Shell-based 500B forecast check (informational ONLY; does NOT overwrite June 2026 frozen record!)
    avg1_500 = simpson_avg_inv_ln(10**11, 5 * 10**11, r=1)
    avg2_500 = simpson_avg_inv_ln(10**11, 5 * 10**11, r=2)
    avg3_500 = simpson_avg_inv_ln(10**11, 5 * 10**11, r=3)
    mu_100b = rows[-1]["mu"]
    n100 = rows[-1]["odd_count"]
    n500 = (5 * 10**11 - 1) // 2
    shell_b = M_DRIFT + beta_b[0] * avg1_500 + beta_b[1] * avg2_500
    shell_c = M_DRIFT + beta_c[0] * avg1_500 + beta_c[1] * avg2_500 + beta_c[2] * avg3_500
    cum_b = (n100 * mu_100b + (n500 - n100) * shell_b) / n500
    cum_c = (n100 * mu_100b + (n500 - n100) * shell_c) / n500
    print("\nInformational 500B comparison (does NOT alter frozen June 2026 Record #5 = -0.32454050):")
    print(f"  Disjoint-shell Model B (pinned ln(3/4), 2-param) -> mu_traj(500B) = {cum_b:.8f}")
    print(f"  Disjoint-shell Model C (pinned ln(3/4), 3-param) -> mu_traj(500B) = {cum_c:.8f}")

    # Bootstrap CI on disjoint shells (Model A)
    rng = random.Random(42)
    boots = []
    n_s = len(shells)
    for _ in range(10000):
        idx = [rng.randrange(n_s) for _ in range(n_s)]
        if len(set(idx)) < 4:
            continue
        Xb = [X_a[i] for i in idx]
        yb = [y_shell[i] for i in idx]
        try:
            bb, _, _, _, _, _, _ = ols_fit_with_hc3(Xb, yb)
            boots.append(bb[0])
        except ZeroDivisionError:
            continue
    boots.sort()
    lo_b = boots[int(0.025 * len(boots))]
    hi_b = boots[int(0.975 * len(boots))]
    print(f"  Model A 10,000-resample disjoint-shell bootstrap 95% CI: [{lo_b:.8f}, {hi_b:.8f}] | includes ln(3/4)? {lo_b <= M_DRIFT <= hi_b}")

    run_discrete_syracuse_rw()
    precision_error_budget()


if __name__ == "__main__":
    main()

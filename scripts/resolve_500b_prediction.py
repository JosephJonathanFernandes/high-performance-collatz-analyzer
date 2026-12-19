#!/usr/bin/env python3
"""
Exact 128-bit Segment Combiner & Pre-Registered Record #5 (500B) Resolver.

Reads:
  - Base cumulative CSV: data/csv/exact_drift_decomposition_100000000000.csv (N = 100B)
  - Disjoint exact segment CSVs covering (100B, 500B]:
      exact_drift_segment_<lo>_<hi>.csv

Verifies:
  - Exact continuity of intervals (no gaps, no overlaps)
  - Exact odd_count total: 249,999,999,999 (all odd 3 <= n <= 500,000,000,000)
  - Evaluates frozen June 2026 Record #5 prediction (-0.32454050) against its
    pre-registered 95% PI [-0.32480000, -0.32428100] (PASS/FAIL reported verbatim).
  - Writes combined CSV: data/csv/exact_drift_decomposition_500000000000.csv
"""

import csv
import glob
import math
import os
import sys

LN2 = math.log(2.0)
LN3 = math.log(3.0)
BASE_CSV = "data/csv/exact_drift_decomposition_100000000000.csv"
OUT_CSV = "data/csv/exact_drift_decomposition_500000000000.csv"

# Pre-registered values (UNCHANGED from commit 840873a4 and blind_predictions.md)
PRED_500B = -0.32454050
PI_LO = -0.32480000
PI_HI = -0.32428100


def main():
    with open(BASE_CSV) as f:
        base_rows = list(csv.DictReader(f))
    base = base_rows[-1]
    assert int(base["limit"]) == 100_000_000_000

    # Collect all segment CSVs with start_exclusive >= 100B
    segs = []
    for path in glob.glob("data/csv/exact_drift_segment_*.csv"):
        with open(path) as f:
            r = list(csv.DictReader(f))[0]
        lo = int(r["start_exclusive"])
        hi = int(r["end_inclusive"])
        if lo >= 100_000_000_000 and hi <= 500_000_000_000:
            segs.append((lo, hi, r, path))
    segs.sort(key=lambda x: (x[0], x[1]))

    print("=" * 78)
    print("EXACT 128-BIT SEGMENT COMBINER (100B -> 500B)")
    print("=" * 78)
    if not segs:
        print("No segments found in (100B, 500B] yet.")
        sys.exit(1)

    cur_n = int(base["odd_count"])
    cur_end = int(base["limit"])
    sum_mu = cur_n * float(base["mu"])
    sum_neg = cur_n * float(base["mean_neg_ln_over_K"])
    sum_eps = cur_n * float(base["mean_eps_over_K"])
    sum_K = cur_n * float(base["mean_K"])
    sum_V = cur_n * float(base["mean_V"])
    sum_invK = cur_n * float(base["mean_inv_K"])
    max_steps_n = int(base["max_steps_n"])
    max_steps = int(base["max_total_steps"])
    u64_ovf = int(base["u64_overflows"])
    elapsed = float(base["elapsed_sec"])

    combined_rows = list(base_rows)
    for lo, hi, r, path in segs:
        if lo != cur_end:
            raise RuntimeError(f"Interval discontinuity: expected start {cur_end}, got {lo} ({path})")
        dn = int(r["odd_count"])
        expected_dn = ((hi - 1) // 2) - ((lo - 1) // 2)
        assert dn == expected_dn, f"Odd count mismatch in {path}: {dn} vs {expected_dn}"
        cur_n += dn
        cur_end = hi
        sum_mu += dn * float(r["mu"])
        sum_neg += dn * float(r["mean_neg_ln_over_K"])
        sum_eps += dn * float(r["mean_eps_over_K"])
        sum_K += dn * float(r["mean_K"])
        sum_V += dn * float(r["mean_V"])
        sum_invK += dn * float(r["mean_inv_K"])
        st = int(r["max_total_steps"])
        if st > max_steps:
            max_steps = st
            max_steps_n = int(r["max_steps_n"])
        u64_ovf += int(r["u64_overflows"])
        elapsed += float(r["elapsed_sec"])

        mu_c = sum_mu / cur_n
        mk_c = sum_K / cur_n
        mv_c = sum_V / cur_n
        mu_step_c = (mk_c * LN3 - mv_c * LN2) / mk_c
        print(
            f"  Merged ({lo//10**9:>3d}B, {hi//10**9:>3d}B]: seg_mu={float(r['mu']):.8f} | "
            f"cum_mu_traj={mu_c:.8f} | cum_mu_step={mu_step_c:.8f} | seg_u64={int(r['u64_overflows'])}"
        )
        combined_rows.append({
            "limit": str(hi),
            "odd_count": str(cur_n),
            "mu": f"{mu_c:.12f}",
            "mean_neg_ln_over_K": f"{sum_neg / cur_n:.12f}",
            "mean_eps_over_K": f"{sum_eps / cur_n:.12f}",
            "mean_K": f"{mk_c:.8f}",
            "mean_V": f"{mv_c:.8f}",
            "mean_inv_K": f"{sum_invK / cur_n:.12f}",
            "max_steps_n": str(max_steps_n),
            "max_total_steps": str(max_steps),
            "u64_overflows": str(u64_ovf),
            "elapsed_sec": f"{elapsed:.3f}",
        })

    if cur_end != 500_000_000_000:
        print(f"\nPartial coverage only: currently through {cur_end:,} (not yet 500B).")
        return

    assert cur_n == 249_999_999_999, f"Unexpected final odd count: {cur_n}"
    mu_500 = sum_mu / cur_n
    mk_500 = sum_K / cur_n
    mv_500 = sum_V / cur_n
    mu_step_500 = (mk_500 * LN3 - mv_500 * LN2) / mk_500
    abs_err = abs(mu_500 - PRED_500B)
    rel_err = abs_err / abs(mu_500) * 100.0
    verdict = "PASS" if (PI_LO <= mu_500 <= PI_HI) else "FAIL"

    fieldnames = [
        "limit", "odd_count", "mu", "mean_neg_ln_over_K", "mean_eps_over_K",
        "mean_K", "mean_V", "mean_inv_K", "max_steps_n", "max_total_steps",
        "u64_overflows", "elapsed_sec",
    ]
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(combined_rows)

    print("\n" + "=" * 78)
    print("PRE-REGISTERED RECORD #5 (500B) EVALUATION")
    print("=" * 78)
    print(f"  Exact odd count          : {cur_n:,}")
    print(f"  Exact 128-bit mu_traj    : {mu_500:.8f}")
    print(f"  Exact 128-bit mu_step    : {mu_step_500:.8f}  (ln(3/4) = {math.log(0.75):.8f})")
    print(f"  Frozen prediction (June) : {PRED_500B:.8f}")
    print(f"  Absolute error           : {abs_err:.2e} ({rel_err:.4f}%)")
    print(f"  Pre-registered 95% PI    : [{PI_LO:.8f}, {PI_HI:.8f}]")
    print(f"  PRE-REGISTERED VERDICT   : {verdict}")
    print(f"  Max steps under 500B     : {max_steps} (at n = {max_steps_n:,})")
    print(f"  Total uint64 overflows   : {u64_ovf}")
    print(f"  Wrote combined CSV       : {OUT_CSV}")
    print("=" * 78)


if __name__ == "__main__":
    main()

# Blind Prediction Ledger

This ledger records predictions made *before* the actual computationally expensive runs are executed. Future empirical data will be compared against these frozen predictions to determine if the mathematical models genuinely capture the asymptotic reality of the Collatz structure.

**Blind Prediction Record #1**

```text
Target limit      : 20,000,000,000
Prediction date   : 2026-06-27
Model             : Module 22 (Finite Size Fit, 12 points)

Predicted μ(20B)  : -0.33043826
Exact 128-bit μ   : -0.33044746  (Abs Error: 9.20e-06, Verified 2026-12-12)
Asymptote (a)     : -0.29094565
Distance to limit : 0.03949261

Model metrics:
R²                : 0.999995
LOOCV MAE         : 4.104715e-05
Max Residual      : 2.385980e-04
```

**Blind Prediction Record #2**

```text
Target limit      : 50000000000
Prediction date   : 2026-06-27
Model             : CLI Added

Predicted μ       : -0.32999512
Exact 128-bit μ   : -0.32856307  (Abs Error: 1.43e-03, Verified 2026-12-12)
```

**Blind Prediction Record #3**

```text
Target limit      : 50000000000
Prediction date   : 2026-06-27
Model             : CLI Added (Frozen Module 25 Model)

Predicted μ       : -0.32859547
Exact 128-bit μ   : -0.32856307  (Abs Error: 3.24e-05 [0.0099%], Verified 2026-12-12 ✓)
```

**Blind Prediction Record #4**

```text
Target limit      : 100000000000
Prediction date   : 2026-06-27
Model             : CLI Added (Frozen Module 25 Model)

Predicted μ       : -0.32727867
Exact 128-bit μ   : -0.32723503  (Abs Error: 4.36e-05 [0.0133%], Verified 2026-12-12 ✓)
```

**Blind Prediction Record #5**

```text
Target limit      : 500000000000
Prediction date   : 2026-06-27  (commit 840873a4)
Model             : CLI Added (Frozen Module 25 Model)

Predicted μ       : -0.32454050
Exact 128-bit μ   : -0.32447915  (Abs Error: 6.13e-05 [0.0189%], Verified 2026-12-19 — PASS ✓)
Exact μ_step      : -0.28502231  (ln(3/4) = -0.28768207)
Max steps (<500B) : 1321 at n = 426,635,908,975 (Python big-int verified ✓)
u64 overflows     : 1,417 total (36 <= 100B; 1,381 in (100B, 500B])
```

### Pre-Registered Evaluation Protocol for Record #5 (500B) — RESOLVED: **PASS**

Locked on 2026-12-13 (commit `fec1350` / `e57bbcb`) **prior to** executing the 500B computation (Records #1–#4 had git-verified pre-commitment timestamps but no pre-specified tolerance interval):

- **Point prediction:** $\hat{\mu}_{\text{traj}}(500\text{B}) = -0.32454050$ (unchanged from commit `840873a4`)
- **Pre-registered 95% prediction interval:** $[-0.32480000,\ -0.32428100]$ (half-width $\pm 2.6 \times 10^{-4}$)
- **Observed exact 128-bit $\mu_{\text{traj}}(500\text{B})$:** **`-0.32447915`** (`249,999,999,999` odd integers, `exact_drift_decomposition_500000000000.csv`)
- **Pass/Fail verdict:** **PASS** (inside `[-0.32480000, -0.32428100]`; residual `+6.13e-05`, `0.0189%`).
- **Informational pre-run Topic 6 disjoint-shell models (PR #6, committed before running 500B):**
  - Model B (pinned $\ln(3/4)$, 2-param): predicted `-0.32438714` (abs err `9.20e-05`)
  - Model C (pinned $\ln(3/4)$, 3-param): predicted **`-0.32446652`** (abs err **`1.26e-05`**)

---

**Blind Prediction Record #6 (Pre-Registered Before Execution)**

```text
Target limit        : 1,000,000,000,000 (1T)
Prediction date     : 2026-12-19
Model               : 22-shell pinned ln(3/4) Model C (1M -> 500B)

Predicted μ_traj(1T): -0.32340360
Predicted shell μ   : -0.32232804   (for (500B, 1T])
Predicted μ_step(1T): -0.28509232
Pre-reg 95% PI      : [-0.32360360, -0.32320360]  (PASS if inside, FAIL otherwise)
```

**Blind Prediction Record #7 (Pre-Registered Before Execution)**

```text
Target limit        : 2,000,000,000,000 (2T)
Prediction date     : 2026-12-19
Model               : 22-shell pinned ln(3/4) Model C (1M -> 500B)

Predicted μ_traj(2T): -0.32239065
Predicted shell μ   : -0.32169448   (for (500B, 2T])
Predicted μ_step(2T): -0.28515849
Pre-reg 95% PI      : [-0.32264065, -0.32214065]  (PASS if inside, FAIL otherwise)
```



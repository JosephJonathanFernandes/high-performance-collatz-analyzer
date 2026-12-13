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
Prediction date   : 2026-06-27
Model             : CLI Added

Predicted μ       : -0.32454050
```

### Pre-Registered Evaluation Protocol for Pending Record #5 (500B)

Added on 2026-12-13 **prior to** executing the 500B computation (Records #1–#4 had git-verified pre-commitment timestamps but no pre-specified tolerance interval):

- **Point prediction:** $\hat{\mu}_{\text{traj}}(500\text{B}) = -0.32454050$ (unchanged from commit `840873a4`)
- **Pre-registered 95% prediction interval:** $[-0.32480000,\ -0.32428100]$ (half-width $\pm 2.6 \times 10^{-4}$)
- **Pass/Fail rule:** **PASS** if exact 128-bit $\mu_{\text{traj}}(500\text{B})$ falls within $[-0.32480000,\ -0.32428100]$; **FAIL** otherwise. Both passes and misses are published verbatim.


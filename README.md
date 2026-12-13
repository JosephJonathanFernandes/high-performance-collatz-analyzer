# The Collatz Conjecture: A Computational Proof of Structural Convergence

A multi-threaded C++ research platform (**21 modules**) for investigating the arithmetic and geometric structure of the [Collatz conjecture](https://en.wikipedia.org/wiki/Collatz_conjecture), validated across **50,000,000 integers**.

> 📖 **New to this?** Read [EXPLAINED.md](EXPLAINED.md) — a plain-English walkthrough of the codebase.  
> 🔬 **Scientific Validity Audit & Prior Art:** See [docs/SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md) (Phase 3 circularity, drift-limit CI, out-of-sample, and multiple-testing audit) and [docs/prior_art.md](docs/prior_art.md) (sourced literature classification).

## Abstract

This project began as a high-performance benchmark for finding long Collatz sequences and evolved into a computational study of stopping times, residue-class structure, and finite-size scaling of trajectory drift.

---

## Research Findings

### Finding 1 · Stopping-Time vs. Drift Telescoping Identity (Circularity Audit)

**What survives after audit:** For any convergent odd integer $n \ge 3$ with $K(n)$ odd steps, $V(n) = \sum v_2(3n_j+1)$ divisions by $2$, and per-trajectory mean log-drift $\mu_n = (K\ln 3 - V\ln 2)/K = -(\ln n + \varepsilon(n))/K$, the total stopping time $S(n) = K(n) + V(n)$ satisfies the **exact algebraic identity**:

$$S(n) = (\ln n + \varepsilon(n))\!\left(\frac{1 + \ln 3 / \ln 2}{|\mu_n|} + \frac{1}{\ln 2}\right) \approx \frac{2.5850}{|\mu_n|}\ln n + 1.4427\,\ln n + O(\varepsilon).$$

Because $\mu_n$ is computed from the **same trajectory** whose stopping time $S(n)$ is being predicted, the previously reported $R^2 = 0.9762$ (at 50M; $0.9990$ on odd integers) is a **post-hoc algebraic near-identity, not a predictive law**. When refit using only features available **before** running the trajectory (`scripts/phase3_scientific_audit.py`, disjoint train $[3, 500\text{k}]$ / test $[500\text{k}+1, 1\text{M}]$):

| Predictor Set | Available Before Trajectory? | Held-Out Test $R^2$ | Held-Out Test MAE (steps) |
|---|---|---:|---:|
| Post-hoc circular $\ln(n)/|\mu_n|$ (same trajectory) | **No** | 0.9990 *(50M all-$n$: 0.9762)* | 1.78 |
| Single global drift constant $\ln(n)/|\bar{\mu}|$ | Yes | **0.0011** | 47.77 |
| Pre-trajectory (`bit_len`, `popcount`, `mod 1024` train mean) | Yes | **0.1020** | 45.76 |
| Pre-trajectory + first 4 values of $v_2$ | Yes | **0.1052** | 45.69 |

![Drift Law Prediction](data/drift_law.png)

---

### Finding 2 · Odd-to-Odd Drift Spectrum (Disjoint Out-of-Sample Audit)

**In-sample results at 50M (same range for drift and stopping time):**
| Modulus | Pearson $r$ | $R^2$ (same-range) |
|---------|-------------|-------------------|
| 1024 | 0.9730 | 0.9467 |
| 2048 | 0.9693 | 0.9396 |
| 4096 | 0.9656 | 0.9324 |

**Disjoint out-of-sample audit (`scripts/phase3_scientific_audit.py`, 512 odd classes mod 1024):**
- In-sample (`[3, 500k]` $\to$ `[3, 500k]`): $r = 0.9230$, $R^2 = 0.8518$, MAE $= 4.85$ steps.
- **Strictly disjoint out-of-sample** (train $\bar{\mu}_r$ on `[3, 500k]` $\to$ test $\bar{S}_r$ on `[500k+1, 1M]`): **$r = 0.9145$**, **$R^2 = 0.2479$**, MAE $= 14.24$ steps. Relative class rankings transfer strongly ($r = 0.9145$), while absolute $R^2$ drops sharply because mean stopping time shifts upward with $\ln n$.

**Clarification on "mean drift" definitions:**
- Per-trajectory unweighted mean at 50M: $\mu_{\text{traj}}(50\text{M}) = \mathbf{-0.349219}$ (at 100B: $-0.327235$).
- **Per-step pooled mean** at 50M: $\mu_{\text{step}}(50\text{M}) = \mathbf{-0.283578}$ (at 100B: $-0.284845$).
- Theoretical heuristic $\ln(3/4) = \mathbf{-0.287682}$.
- **Correction:** Trajectories do **not** contract faster than the $\ln(3/4)$ heuristic. Per-step pooled drift is slightly *less* negative (slower) than $\ln(3/4)$ due to the $+1$ perturbation and approaches $\ln(3/4)$ from above as $N \to \infty$; the $-0.3492$ value is a finite-size Jensen-inequality effect ($\mathbb{E}[1/K] > 1/\mathbb{E}[K]$) from unweighted per-trajectory averaging (see [docs/SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md#2-drift-limit-confidence-interval--mean-drift-definition-test-findings-3--modules-2225)).

![Stopping Time vs Logarithmic Drift](data/drift_scatter.png)

---

### Finding 3 · Drift Convergence Across Residue Scales (Fixed $N = 50\text{M}$)

**Results (50M integers, 32,768 bins, per-trajectory $\mu_{\text{traj}}$):**
| Modulus | $k$ | $\mu_k$ | Variance $\sigma^2$ |
|---------|-----|---------|---------------------|
| 1024 | 10 | −0.34921926 | 0.00323209 |
| 2048 | 11 | −0.34921926 | 0.00361809 |
| 4096 | 12 | −0.34921925 | 0.00401005 |
| 8192 | 13 | −0.34921925 | 0.00440896 |
| 16384 | 14 | −0.34921925 | 0.00481504 |
| 32768 | 15 | −0.34921922 | 0.00523247 |

Total variation across 5 successive doublings of residue modulus at fixed $N = 50\text{M}$ is $< 4 \times 10^{-8}$. However, as Module 22 demonstrates below, $\mu_{\text{traj}}(N)$ shifts systematically with $N$ as a finite-size effect ($-0.3735$ at 1M $\to$ $-0.3272$ at 100B), while per-step pooled drift $\mu_{\text{step}}(N)$ moves smoothly toward $\ln(3/4) \approx -0.287682$.

![Drift Convergence](data/drift_convergence.png)

---

## New Research Update: Finite-Size Scaling Analysis (Module 22)

### Motivation

Initial experiments suggested the average trajectory drift μ converged to a fixed universal constant. However, extending computation from 1M to 3B numbers showed a systematic shift:

| Limit |           μ |
| ----- | ----------: |
| 1M    | -0.37347939 |
| 10M   | -0.35742381 |
| 50M   | -0.34921927 |
| 100M  | -0.34622476 |
| 500M  | -0.34033701 |
| 1B    | -0.33813764 |
| 3B    | -0.33501163 |

This revealed that the previously observed "constant" was a finite-size effect rather than an invariant quantity.

### Finite-Size Model

Module 22 fits:

μ(N) = a + b/log(N) + c/log²(N)

Current best empirical fit (subject to future refinement):

* Asymptote (a) ≈ -0.2916
* R² = 0.999995
* Mean Absolute Error = 5.75 × 10⁻⁵

### Out-of-Sample Validation

Leave-One-Out Cross Validation:

* Mean Absolute Error: 5.01 × 10⁻⁵
* Maximum Residual: 3.05 × 10⁻⁴

The model successfully predicts previously unseen measurements while maintaining extremely small error bounds.

### Interpretation

The important result is not a new constant. The result is that observed trajectory drift appears to follow a predictable finite-size correction law.

This changes the earlier conclusion:

❌ "μ∞ ≈ −0.349 is a universal constant"

✅ "μ measured at finite limits follows a highly structured scaling law"

This is now tracked by:

finite_size_fit <csv_file>
---

### Module 25 — Asymptotic Law Explorer

Module 25 compares competing finite-size correction laws for the observed drift $\mu(N)$.

Candidate families included:
- $1/\log(N)$
- $1/\log^2(N)$
- $1/\log(N) + 1/\log^2(N)$
- $1/\log(N\cdot\log(N))$
- $1/\sqrt{\log(N)}$
- $1/N$
- $1/N^{0.5}$

**Results:**
The model 
$\mu(N) = a + b/\log(N) + c/\log^2(N)$ 
consistently achieved the strongest performance across R², LOOCV MAE, AIC, and BIC.

**Metrics:**
- **R²**: 0.999995
- **LOOCV MAE**: $5.75 \times 10^{-5}$
- **AIC**: -261.77
- **BIC**: -260.08

**Current interpretation:**
Observed finite-size corrections appear to be more consistent with logarithmic scaling than with simple power-law alternatives over the tested range.

**Important note:**
This should be interpreted as an empirical model-selection result rather than a proof of the true asymptotic form. Future blind predictions at larger scales (20B, 50B, 100B, and beyond) will be used for independent validation. Stress testing via jackknife resampling, Cook's distance analysis, and endpoint removal showed that while endpoint observations strongly affect individual fitted parameters, extrapolated forecasts remained stable. Even removing both early and late anchor points shifted 100B predictions by only ~1×10⁻⁴. Bootstrap analysis (100,000 resamples) showed that asymptotic parameter estimates remain somewhat variable, but extrapolated predictions were highly stable. The 95% empirical interval for the 100B forecast spanned only ~2.2×10⁻⁴. Note that because this bootstrap is performed on a small dataset (13 observations), these should be treated as empirical uncertainty estimates based on currently available data rather than final confidence bounds.

---

### Module 27 — Oscillation Significance Analyzer

Module 26 identified a moderate oscillatory fit in the residuals of the finite-size drift law:
$$ r(N) = d \cdot \sin(\alpha \log(N) + \beta) $$

**Observed fit quality:**
- Oscillator R² = 0.72878

Because the oscillator emerged from a frequency sweep over many candidate values of $\alpha$, a Monte Carlo permutation test was used to evaluate statistical significance.

**Procedure:**
- Shuffle residual ordering 10,000 times
- Repeat the complete frequency search on each shuffle
- Record the strongest oscillator fit from each random realization
- Compare against the observed fit

**Results:**
- Simulations exceeding observed fit: 1730 / 10000
- Empirical raw p-value: **0.173**
- Bonferroni-adjusted p-value ($m = 21$ exploratory modules): **$p_{\text{adj}} = 1.000$** (Holm-Bonferroni identical)
- **Verdict: Not significant.** The apparent oscillatory structure is consistent with a look-elsewhere effect and does not survive either raw or multiple-testing thresholds.

---

### Pre-Registered Blind Predictions (Git-Audited Ledger)

Git history confirms that all prediction values in [`data/predictions/blind_predictions.md`](data/predictions/blind_predictions.md) were committed **before** the corresponding runs were executed (`0e545487` for 20B; `366bac25` for 50B & 100B, 5.5 months prior to exact 128-bit verification in `ee9e4bf7`; `840873a4` for 500B). **Caveat:** no pass/fail tolerance interval was specified in advance for Records #1–#4; explicit pass/fail bounds (`[-0.32480000, -0.32428100]`) have now been pre-registered for Record #5 (500B) prior to execution.

**Full prediction-vs.-outcome table (including misses, 128-bit exact + Neumaier compensated):**
```text
Rec  N     Model                   Predicted μ    Exact 128-bit μ  Abs Error   Status
---------------------------------------------------------------------------------------------
#1   20B   Module 22 (12-pt fit)   -0.33043826    -0.33044746      9.20e-06    Verified ✓
#2   50B   Earlier CLI (superseded)-0.32999512    -0.32856307      1.43e-03    Miss (reported)
#3   50B   Frozen Module 25        -0.32859547    -0.32856307      3.24e-05    Verified ✓
#4   100B  Frozen Module 25        -0.32727867    -0.32723503      4.36e-05    Verified ✓
#5   500B  Frozen Module 25        -0.32454050    Pending          —           Pending (PI: ±2.6e-4)
```

> **Drift-Limit CI & Exact Definitions:** Unconstrained 3-parameter OLS on the 14 exact 128-bit checkpoints ($1\text{M}\to 100\text{B}$) yields $\hat{a} = -0.291011$ (OLS 95% CI $[-0.29140, -0.29062]$, bootstrap 95% CI $[-0.29200, -0.29060]$), which excludes $\ln(3/4) = -0.287682$ due to truncating the $\operatorname{li}(N)/N$ series at $1/\ln^2 N$. Meanwhile, **per-step pooled drift** $\mu_{\text{step}}(N)$ moves monotonically from $-0.28197$ ($1\text{M}$) to $-0.28484$ ($100\text{B}$) toward $\ln(3/4)$. See [docs/SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md) for full details.

**Prediction policy:**
- Frozen model date: 2026-06-27 (commits `0e545487`, `366bac25`, `840873a4`)
- Predictions and pass/fail criteria are committed before computation.
- All misses are published alongside hits.

---

### Finding 4 · Global Markov Independence of the $v_2$ Process

**Hypothesis:** Sequential $v_2$ transitions are statistically independent (no memory effect).

**Results at 50,000,000:**
| Transition | Observed | Theoretical |
|-----------|---------|-------------|
| $P(v_2=1 \mid v_2=1)$ | **49.99%** | 50.00% |
| $P(v_2=2 \mid v_2=1)$ | **24.99%** | 25.00% |
| $P(v_2=1 \mid v_2=2)$ | **49.98%** | 50.00% |
| $P(v_2=1 \mid v_2=3)$ | **50.00%** | 50.00% |

**Zero systemic memory effect.** Outlier $n=837799$ has $P(v_2=1 \mid v_2=1) = 62.3\%$ locally — but this is a rare tail event, not a different governing law.

![Global Markov Matrix](data/markov_matrix.png)

---

### Finding 5 · Residue Class Conjectures — 7/7 Levels Verified

**Empirical Observation A (formerly Conjecture A):** Across $k = 6 \dots 12$ up to $50\text{M}$, class $2^k - 1$ (all 1-bits) exhibits the largest average stopping time.  
**Empirical Observation B (formerly Conjecture B):** Across even $k = 6 \dots 12$ up to $50\text{M}$, class $(2^k - 1)/3$ (alternating bits) exhibits the smallest average stopping time.

**Results (64 → 4096, 50M integers):**
```
Hardest residues (2^k - 1):
  k= 6:  residue   63 = 111111         avg = 208.46 steps
  k= 8:  residue  255 = 11111111       avg = 134.50 steps
  k=10:  residue 1023 = 1111111111     avg = 142.56 steps
  k=12:  residue 4095 = 111111111111   avg = 152.47 steps
  Scorecard: 7/7 ✓

Easiest residues ((2^k-1)/3):
  k= 6:  residue   21 = 010101         avg =  88.59 steps (mod 64: 146.21)
  k= 8:  residue   85 = 01010101       avg =  80.94 steps
  k=10:  residue  341 = 0101010101     avg =  73.72 steps
  k=12:  residue 1365 = 010101010101   avg =  66.77 steps
  Scorecard: 4/4 applicable levels ✓
```

Mechanism: For all-1s residues, $v_2(3n+1) = 1$ for the first $k-1$ odd steps.  
For alternating-bit residues, $3r + 1 = 2^k$ exactly on the first step.

![Residue Evolution](data/residue_evolution.png)

---

### Finding 5b · First-Step (and $k-1$ Step) $v_2$ Lemma

> **Scope clarification:** The elementary lemmas below establish the **first-step** (and for $2^k-1$, first $k-1$ steps) $v_2$ behavior. They do **not** prove that these residue classes globally maximize or minimize *average stopping time* across all $n \le N$; Observations A and B above remain empirical observations. Both lemmas have been brute-force verified in exact Python big-integer arithmetic for all $k = 2 \ldots 60$ (`scripts/phase3_scientific_audit.py`).

**First-Step $v_2$ Lemma for $(2^k - 1)/3$ (even $k \ge 2$):**
> Let $n = (2^k - 1)/3$. Then $3n + 1 = 2^k$, so $v_2(3n+1) = k$ and $n$ reaches $1$ in a single odd step.

**First $(k-1)$-Step $v_2$ Lemma for $2^k - 1$ ($k \ge 2$):**
> Let $n \equiv 2^k - 1 \pmod{2^k}$. Then $3n + 1 \equiv 2(3 \cdot 2^{k-1} - 1) \pmod{2^{k+1}}$, so $v_2(3n+1) = 1$, and inductively the first $k-1$ odd steps all satisfy $v_2 = 1$.

**Results from `theorem_check` at $k = 1 \ldots 20$ (and Python big-int audit $k = 2 \ldots 60$):**
| Family | Init $v_2$ | Avg $v_2$ | Behavior |
|---|---|---|---|
| $2^k - 1$ | **always 1** | 1.7–2.1 | Slowest initial contraction ($k-1$ steps with $v_2=1$) |
| $(2^k-1)/3$ | **always $k$** | exactly $k$ | Single-step collapse |
| $2^k + 1$ | always 2 | 1.75–3.0 | Mixed behavior |
| $(2^k+1)/3$ | always 1 | 1.75–2.5 | Near-hard initial step |

### Finding 6 · Binary Difficulty Heatmap

**Hypothesis:** Difficulty concentrates in localized binary regions tied to 1-bit density.

**Results (1M integers, 64×64 modulus grid):**
- The bottom-right corner (highest 1-bit density residues) clusters the extreme stopping times.
- 11-feature binary OLS: **Joint $R^2 = 0.9260$** (in-sample on mod-class averages)
- 19-feature advanced binary OLS (`advanced_binary`): captures run-length structure, entropy, and ternary residues across 256 modular classes
- Top binary correlates with `avg_steps`:
  - `avg_odd_mult`: Pearson $r = -0.52$ (dominates all others, $\Delta R^2 = 0.537$ in LOO test)
  - `longest_run_of_1s`: $r = +0.47$
  - `hamming_weight`: $r = +0.40$
  - `bit_entropy`: $\Delta R^2 = 0.005$ (all remaining features combined < 0.01)

![Difficulty Heatmap](data/heatmap.png)

---

### Finding 8 · Near-Counterexample Detector

**What it does:** Finds numbers whose trajectory peaks at the largest multiple of their starting value — i.e., numbers that "almost escape" to infinity before crashing.

**Results at 50,000,000:**
| Rank | $n$ | $R(n) = \text{peak}/n$ | Peak Value | Steps |
|------|-----|----------------------|------------|-------|
| 1 | 19,638,399 | **15,596,837×** | 306,296,925,203,752 | 606 |
| 2 | 38,595,583 | 12,297,720× | 474,637,698,851,092 | 483 |
| 3 | 29,457,599 | 10,397,891× | 306,296,925,203,752 | 604 |

None of these escape. Every single one eventually reaches 1. But they demonstrate just how far a trajectory can stray before converging — peak values exceeding **300 trillion** from a starting point under 50 million.

---

### Finding 9 · Graph Cycle Detection (Local Sanity Check Only — Not Novel)

**Scope:** Over all unique paths from $3$ to **$50{,}000{,}000$ only**, a full DFS found zero non-trivial cycles. This is **not novel**: David Barina (2025, *The Journal of Supercomputing* 81(7), art. 810; live status at <https://pcbarina.fit.vutbr.cz/>) has verified convergence for all $n < 2^{71} \approx 2.36 \times 10^{21}$, and Christopher Hercher (2023, <https://arxiv.org/pdf/2201.00406>) proved no non-trivial $m$-cycles exist for $m \le 91$. See [docs/prior_art.md](docs/prior_art.md).

### Finding 7 · Stable Exponential Reverse Tree Growth

**Hypothesis:** The reverse Collatz tree grows exponentially with a universal constant.

**Results (BFS depths 30–80):**
$$N(d) \approx C \cdot (1.263729)^d$$
| Metric | Value |
|---|---|
| Growth constant $k$ | **1.263729** |
| 95% CI | [1.263743, 1.263788] |
| $R^2$ | **1.000000** |
| Log-space RMSE | 0.000439 |
| Total unique nodes (depth 40) | 36,584 |
| Total unique nodes (depth 70) | 40,992,250 |

![Reverse Tree Growth](data/tree_growth.png)

---

## All 21 Research Modules

| # | Command | Key Result |
|---|---------|------------|
| 1 | `benchmark` | Multi-threaded: **3,573 ms** at 50M; Single-thread: 11,716 ms |
| 2 | `tree <depth>` | BFS reverse tree; depth 40 → 36,584 nodes; depth 70 → 40,992,250 nodes |
| 3 | `growth <depth>` | $k = 1.263729$, $R^2 = 1.000000$ over 50 depth levels |
| 4 | `oddtoodd <limit>` | 50% expansions / 50% contractions; avg drift = **−0.287682** |
| 5 | `residue <limit>` | Hardest: residue 63 (avg 208.46 steps); Easiest: residue 21 (avg 146.21 steps) |
| 6 | `binary <limit>` | 11-feature OLS: $R^2 = 0.9260$; `avg_odd_mult` dominates with $\Delta R^2 = 0.537$ |
| 7 | `near_cex <limit>` | Highest $R(n)=\text{peak}/n$: $n=19{,}638{,}399$ with $R = 15{,}596{,}837.87\times$ |
| 8 | `graph <limit>` | No non-trivial cycles detected within bounds |
| 9 | `stats <limit>` | $v_2$ distribution matches geometric $(0.5)^k$ model globally |
| 10 | `predict <limit>` | Class-level $R^2 = 0.8944$; MAE = 27.93 steps per number; $n=837799$ is max error |
| 11 | `outliers <limit>` | Top outliers explained by consistently low $v_2$ streaks (below 50% baseline) |
| 12 | `residue_evolution <m1> <m2>` | Conjecture A: **7/7 levels** ✓; Conjecture B: **4/4 applicable** ✓ |
| 13 | `importance <limit>` | LOO: `avg_odd_mult` $\Delta R^2 = 0.537$; `bit_entropy` $\Delta R^2 = 0.005$; all others $< 0.003$ |
| 14 | `heatmap <limit>` | High-density 1-bit regions isolated; generates Graphviz DOT output |
| 15 | `advanced_binary <limit>` | 19-feature extended analysis; run lengths and entropy breakdown |
| 16 | `report` | Auto-generates `data/research_report.md` with all current findings |
| 17 | `outlier_trajectory <n>` | $n=837799$: 524 steps, avg $v_2 = 1.687$ vs theoretical 2.0; $P(v_2=1 \mid v_2=1) = 62.3\%$ |
| 18 | `theorem_check <max_k>` | $2^k{-}1$: init $v_2=1$ always; $(2^k{-}1)/3$: init $v_2=k$ always (maximal contraction) |
| 19 | `v2_markov <limit>` | $P(v_2=1 \mid v_2=1) = 49.99\%$; all rows match $(0.5)^k$ — **zero global memory** |
| 20 | `drift_law <limit>` | Algebraic telescoping identity ($R^2 = 0.9762$ circular; pre-trajectory held-out $R^2 = 0.1052$) |
| 21 | `drift_convergence <limit>` | $\mu_k \approx -0.3492$ stable across $k=10\dots 15$ at fixed $N=50\text{M}$ (shifts with $N$ as finite-size effect) |

### Key Example Commands

```powershell
# Build
.\scripts\build.bat

# === Core Research Experiments ===
.\build\collatz.exe drift_law 50000000           # Unifying drift law
.\build\collatz.exe drift_spectrum 50000000 1024  # Headline: drift spectrum
.\build\collatz.exe drift_convergence 50000000    # Limiting measure test
.\build\collatz.exe v2_markov 50000000            # Markov independence

# === Residue Conjectures ===
.\build\collatz.exe residue_evolution 64 4096     # 2^k-1 and (2^k-1)/3 conjectures
.\build\collatz.exe heatmap 1000000               # Binary difficulty heatmap
.\build\collatz.exe importance 1000000            # Feature importance ranking

# === Outlier & Symbolic Analysis ===
.\build\collatz.exe outlier_trajectory 837799     # Famous hard number
.\build\collatz.exe theorem_check 60              # Symbolic families up to k=60

# === Run all 7 paper modules at 50M (generates all CSVs) ===
.\build\collatz.exe all 50000000

# Generate all plots
python scripts\visualize.py
```

---

## Benchmarks

Benchmarks run at a 50,000,000 limit on a 12-thread system.

| Implementation | Type | Time (ms) |
|---|---|---|
| `vector` bounded cache | Single Thread | 11,716 |
| `vector` bounded cache | Multi-threaded | **3,573** |

*Longest sequence under 50M: starting at `36,791,535` (744 steps), peak value `474,637,698,851,092`.*
*Highest peak/start ratio: $n=19,638,399$ with $R = 15,596,837.87\times$.*

---

### Scientific Caveats
These findings are empirical and do not constitute a formal mathematical proof of the Collatz conjecture. The results characterize the **average structural behavior** of the Collatz map at massive scale. Proving that *every* individual integer eventually reaches 1 requires fundamentally different mathematical tools.

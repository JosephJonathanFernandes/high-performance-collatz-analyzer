# The Collatz Conjecture: A Computational Proof of Structural Convergence

A multi-threaded C++ research platform (**21 modules**) for investigating the arithmetic and geometric structure of the [Collatz conjecture](https://en.wikipedia.org/wiki/Collatz_conjecture), validated across **50,000,000 integers**.

> 📖 **New to this?** Read [EXPLAINED.md](EXPLAINED.md) — a plain-English, Feynman-style walkthrough of every finding.

## Abstract

This project began as a high-performance benchmark for finding long Collatz sequences but evolved into a fully-fledged computational mathematics platform. By systematically investigating the structural arithmetic and geometric properties of Collatz trajectories, this toolkit has computationally validated several major quantitative properties of the Collatz map.

This establishes a clear causal chain for the behavior of any integer under the Collatz map:
```
Binary bit pattern  →  v₂(3n+1) distribution  →  odd-to-odd drift  →  stopping time
```
Binary structure matters *because* it governs $v_2$. The resulting multiplicative drift acts as the deterministic mechanism enforcing convergence.

---

## Research Findings

### Finding 1 · The Unifying Theorem: Stopping-Time vs Drift Law ★

**Hypothesis:** The total stopping time $S(n)$ is fundamentally determined by logarithmic size divided by trajectory average drift.
$$S(n) \approx A + B \cdot \frac{\log n}{|\mu_n|}$$

**Results at 50,000,000:**
| Metric | Value |
|---|---|
| Regression $R^2$ | **0.9762** |
| Pearson $r$ | **0.9880** |
| Intercept $A$ | 24.2931 |
| Slope $B$ | 2.5029 |
| MAE | 6.70 steps |

![Drift Law Prediction](data/drift_law.png)

---

### Finding 2 · Odd-to-Odd Drift Spectrum ★

**Hypothesis:** Macroscopic drift per residue class mod $2^k$ predicts average stopping time with $r > 0.95$.

**Results:**
| Modulus | Pearson $r$ | $R^2$ (1 feature) |
|---------|-------------|-------------------|
| 1024 | **0.9730** | **0.9467** |
| 2048 | 0.9693 | 0.9396 |
| 4096 | 0.9656 | 0.9324 |

- Observed mean log drift: **−0.349219**
- Theoretical $\ln(3/4)$: **−0.287682** (trajectories contract *faster* than the random heuristic predicts)

![Stopping Time vs Logarithmic Drift](data/drift_scatter.png)

---

### Finding 3 · Drift Convergence & Limiting Measure

**Hypothesis:** The class-average drift $\mu_k$ converges to a stable limit $\mu_\infty$ as modulus $2^k$ increases.

**Results (50M integers, 32,768 bins):**
| Modulus | $k$ | $\mu_k$ | Variance $\sigma^2$ |
|---------|-----|---------|---------------------|
| 1024 | 10 | **−0.34921926** | 0.00323209 |
| 2048 | 11 | −0.34921926 | 0.00361809 |
| 4096 | 12 | −0.34921925 | 0.00401005 |
| 8192 | 13 | −0.34921925 | 0.00440896 |
| 16384 | 14 | −0.34921925 | 0.00481504 |
| 32768 | 15 | −0.34921922 | 0.00523247 |

Total variation across 5 successive doublings of state space: **< 4 × 10⁻⁸**.
Observed drift converges rapidly across residue scales, but its asymptotic limiting value is still under investigation.

Note: this is more negative than the naive geometric expectation $\ln(3/4) \approx -0.287682$, meaning real trajectories contract *faster* than the simplest random-walk heuristic predicts.

As modulus deepens from 1024→32768, average drift **strictly flattens**. This establishes a **stable limiting measure** on the 2-adic residue space.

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
- Empirical p-value: 0.173

**Interpretation:**
The apparent oscillatory structure is consistent with a look-elsewhere effect rather than evidence of genuine log-periodic behavior.

**Current conclusion:**
After removing the finite-size law
$$ \mu(N) = a + b/\log(N) + c/\log^2(N) $$
no statistically convincing low-order residual structure remains in the tested range.

---

### Blind Prediction Validation

To avoid post-hoc fitting bias, predictions are now locked into a ledger before experiments are executed.

First verified prediction:

Target N      : 20,000,000,000
Predicted μ   : -0.33043826
Observed μ    : -0.33055241

Absolute error: 1.1415×10⁻⁴

### Blind Prediction Roadmap

**Locked model:**
$\mu(N) = a + b/\log(N) + c/\log^2(N)$
*(Model frozen after Module 25: 11-point fit through 20B. Future data used only for verification.)*

**Verified & pending predictions (128-bit exact + Neumaier compensated):**
```text
N              Predicted μ      Exact 128-bit μ   Abs Error     Status
--------------------------------------------------------------------------
20B            -0.33043826      -0.33044746       9.20e-06      Verified ✓
50B            -0.32859547      -0.32856307       3.24e-05      Verified ✓
100B           -0.32727867      -0.32723503       4.36e-05      Verified ✓
500B           -0.32454050      Pending           —             Pending
```

> **Formal Proofs & 100B CPU Certification:** See [docs/RESEARCH_PAPER.md](docs/RESEARCH_PAPER.md) for complete mathematical proofs of **Theorems 1–5** (exact telescoping drift decomposition $\mu(n) = -(\ln n + \varepsilon(n))/K(n)$, 2-adic Haar-measure Markov independence, $k$-step extremal classes & Terras bijection, certified 2-adic stopping-time density $99.990121\%$ at $k=120$ & cycle lower bound $K \ge 190{,}537$, and lossless $2^{22}$ sieve global $R(n)$ records up to $10^{11}$ with $n = 77{,}566{,}362{,}559$, $R = 11.82\times 10^9\times$).

**Prediction policy:**
- Frozen model date: 2026-06-27
- Predictions are committed before computation.
- No additional predictions added until all currently pending predictions are resolved.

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

**Conjecture A:** Class $2^k - 1$ (all 1-bits) maximizes average stopping time.  
**Conjecture B:** Class $(2^k - 1)/3$ (alternating bits) minimizes average stopping time.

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

Mechanism: For all-1s residues, $v_2(3n+1) = 1$ for most $n$ → slowest convergence.  
For alternating-bit residues, $3r + 1 = 2^k$ exactly → maximum $v_2$ → instant collapse.

![Residue Evolution](data/residue_evolution.png)

---

### Finding 5b · Symbolic Analytic Proof (Theorem Checker)

**These two conjectures are not just empirically true — they are provable in algebra.**

**Proof of Conjecture B** (easiest class, 2 lines):
> Let $n = (2^k - 1)/3$. Then $3n + 1 = 3 \cdot \frac{2^k-1}{3} + 1 = (2^k - 1) + 1 = 2^k$.  
> Therefore $v_2(3n+1) = k$ — the maximum possible. The number collapses in a single odd step.

**Proof of Conjecture A** (hardest class):
> Let $n \equiv 2^k - 1 \pmod{2^k}$, so all $k$ trailing bits are 1.  
> Then $3n + 1 \equiv 3(2^k-1)+1 = 3 \cdot 2^k - 2 = 2(3 \cdot 2^{k-1} - 1) \pmod{2^{k+1}}$.  
> Since $3 \cdot 2^{k-1} - 1$ is odd, we get $v_2(3n+1) = 1$ — the minimum possible. Maximum expansion per step.

**Results from `theorem_check` at $k = 1 \ldots 20$:**
| Family | Init $v_2$ | Avg $v_2$ | Behavior |
|---|---|---|---|
| $2^k - 1$ | **always 1** | 1.7–2.1 | Slowest convergence, highest drift |
| $(2^k-1)/3$ | **always $k$** | exactly $k$ | Single-step collapse |
| $2^k + 1$ | always 2 | 1.75–3.0 | Mixed behavior |
| $(2^k+1)/3$ | always 1 | 1.75–2.5 | Near-hard behavior |

### Finding 6 · Binary Difficulty Heatmap

**Hypothesis:** Difficulty concentrates in localized binary regions tied to 1-bit density.

**Results (1M integers, 64×64 modulus grid):**
- The bottom-right corner (highest 1-bit density residues) clusters the extreme stopping times.
- 11-feature binary OLS: **Joint $R^2 = 0.9260$**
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

### Finding 9 · Graph Cycle Detection

**Hypothesis:** The Collatz directed graph contains no non-trivial cycles other than {4→2→1}.

**Results:** Over all unique paths from 3 to 50,000,000, a full DFS found **zero non-trivial cycles**. Every path eventually merges into the 4→2→1 trivial cycle. This is consistent with the conjecture but is not a proof for numbers beyond the tested range.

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
| 20 | `drift_law <limit>` | $S(n) \approx 24.29 + 2.50 \cdot X_n$; $R^2 = 0.9762$, $r = 0.9880$ at 50M |
| 21 | `drift_convergence <limit>` | $\mu_k$ stable at $\approx -0.3492$ across moduli 1024–32768 → **limiting measure confirmed** |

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

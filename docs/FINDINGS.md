# Detailed Empirical Findings & Observations

> **Status:** research notes, not peer reviewed.  
> **Scope:** Nothing in this document proves the Collatz conjecture. Every empirical number below is listed alongside the command that generates it; legacy numbers not yet re-run in the current automated CI are explicitly flagged.

---

## Finding 1 · Empirical Stopping-Time vs. Trajectory-Drift Fit

**Observation:** Across $n \le 50{,}000{,}000$, regressing total stopping time $S(n)$ against $\frac{\log n}{|\mu_n|}$ (where $\mu_n$ is the trajectory-averaged logarithmic drift of $n$) yields a tight empirical fit:
$$S(n) \approx A + B \cdot \frac{\log n}{|\mu_n|}$$

> **Important methodological caveat (scheduled for Phase 3 circularity audit):** Because $\mu_n$ is computed from the *same* trajectory whose stopping time $S(n)$ is being predicted, this relation is algebraically close to an identity (since $K(n) \cdot \mu_n = -\ln n - \varepsilon(n)$). It should **not** be read as an out-of-sample predictive law until refitted with pre-trajectory predictors in Phase 3.

**Regeneration command:** `./build/collatz drift_law 50000000` *(legacy 50M run; pending Phase 2 automated CI checksum)*

| Metric | Value |
|---|---|
| Regression $R^2$ | **0.9762** |
| Pearson $r$ | **0.9880** |
| Intercept $A$ | 24.2931 |
| Slope $B$ | 2.5029 |
| MAE | 6.70 steps |

![Drift Law Fit](../data/drift_law.png)

---

## Finding 2 · Odd-to-Odd Drift Spectrum by Residue Class

**Observation:** Average logarithmic drift grouped by residue class mod $2^k$ correlates strongly with class-average stopping time over $n \le 50{,}000{,}000$. *(Note: train/test disjoint-range validation is scheduled for Phase 3.)*

**Regeneration command:** `./build/collatz drift_spectrum 50000000 <modulus>` *(legacy 50M run; pending Phase 2 automated CI checksum)*

| Modulus | Pearson $r$ | $R^2$ (1 feature) |
|---------|-------------|-------------------|
| 1024 | **0.9730** | **0.9467** |
| 2048 | 0.9693 | 0.9396 |
| 4096 | 0.9656 | 0.9324 |

- Observed trajectory-averaged mean log drift at $N = 50\text{M}$: **−0.349219**
- Single-step geometric heuristic $\ln(3/4)$: **−0.287682** *(See Finding 3 below: the gap between −0.3492 and −0.2877 shrinks systematically as $N$ grows and is consistent with a finite-size effect rather than faster per-step contraction.)*

![Stopping Time vs Logarithmic Drift](../data/drift_scatter.png)

---

## Finding 3 · Drift Across Moduli and Finite-Size Scaling (Modules 21, 22, 25, 27, 31)

### 3a. Stability Across Moduli at Fixed $N = 50{,}000{,}000$
**Regeneration command:** `./build/collatz drift_convergence 50000000`

| Modulus | $k$ | $\mu_k$ | Variance $\sigma^2$ |
|---------|-----|---------|---------------------|
| 1024 | 10 | **−0.34921926** | 0.00323209 |
| 2048 | 11 | −0.34921926 | 0.00361809 |
| 4096 | 12 | −0.34921925 | 0.00401005 |
| 8192 | 13 | −0.34921925 | 0.00440896 |
| 16384 | 14 | −0.34921925 | 0.00481504 |
| 32768 | 15 | −0.34921922 | 0.00523247 |

Total variation across 5 successive doublings of modulus at fixed $N = 50\text{M}$: **< 4 × 10⁻⁸**. *(Note: because $\mu_k$ is a population-weighted mean of the same $N$ trajectories, constancy across $k$ reflects binning consistency rather than a proof of a limiting constant as $N \to \infty$.)*

![Drift Convergence](../data/drift_convergence.png)

### 3b. Finite-Size Scaling Across $N = 10^6 \to 10^{11}$
Extending computation from 1M to 100B revealed that $\mu(N)$ is **not** a fixed constant near −0.3492; it shifts monotonically upward toward $\ln(3/4) \approx -0.287682$:

**Regeneration command:** `./build/collatz fast_drift 50000000000 28 2` and `./build/collatz fast_drift_segment 50000000000 100000000000 28 2` *(verified in 128-bit arithmetic)*

| Limit $N$ | Exact 128-bit $\mu(N)$ |
| ---: | ---: |
| 1M | −0.37347939 |
| 10M | −0.35742381 |
| 50M | −0.34921927 |
| 100M | −0.34622476 |
| 500M | −0.34033701 |
| 1B | −0.33813764 |
| 3B | −0.33501163 |
| 20B | −0.33044746 |
| 50B | −0.32856307 |
| 100B | −0.32723503 |

### 3c. Empirical Model Comparison & Oscillation Permutation Test (Modules 22, 25, 27)
- **Model selection (Module 25):** Over the tested range, $\mu(N) = a + b/\log(N) + c/\log^2(N)$ achieved $R^2 = 0.999995$, LOOCV MAE $= 5.75 \times 10^{-5}$, AIC $= -261.77$, BIC $= -260.08$, with unconstrained intercept $a \approx -0.2916$ *(legacy Module 22/25 CSV fit; formal confidence-interval check against $\ln(3/4)$ is scheduled for Phase 3)*.
- **Oscillation test (Module 27):** A frequency sweep over residual sine waves $r(N) = d\sin(\alpha\log N + \beta)$ gave $R^2 = 0.72878$, but a 10,000-trial permutation test produced **1,730 / 10,000** stronger random fits (**empirical $p = 0.173$** — **not significant**; consistent with a look-elsewhere effect).

---

## Finding 4 · Empirical $v_2$ Transition Independence

**Observation:** Sequential $v_2(3n+1)$ transitions match the memoryless geometric $(0.5)^k$ distribution globally across $n \le 50{,}000{,}000$.

**Regeneration command:** `./build/collatz v2_markov 50000000` *(legacy 50M run; pending Phase 2 automated CI checksum)*

| Transition | Observed | Theoretical |
|-----------|---------|-------------|
| $P(v_2=1 \mid v_2=1)$ | **49.99%** | 50.00% |
| $P(v_2=2 \mid v_2=1)$ | **24.99%** | 25.00% |
| $P(v_2=1 \mid v_2=2)$ | **49.98%** | 50.00% |
| $P(v_2=1 \mid v_2=3)$ | **50.00%** | 50.00% |

Outlier $n=837799$ has $P(v_2=1 \mid v_2=1) = 62.3\%$ locally, consistent with a rare finite-trajectory fluctuation rather than a separate governing law. *(For the exact 2-adic Haar-measure argument, see [RESEARCH_PAPER.md](RESEARCH_PAPER.md#3-theorem-2-exact-2-adic-haar-measure-markov-independence).)*

![Global Markov Matrix](../data/markov_matrix.png)

---

## Finding 5 · Empirical Residue Class Extremes (Moduli 64 → 4096)

**Empirical Observation A:** Across tested moduli $2^k$ ($k = 6 \dots 12$, $n \le 50\text{M}$), residue class $2^k - 1$ (all trailing 1-bits) had the largest observed average stopping time (7/7 tested levels).  
**Empirical Observation B:** Across applicable even-$k$ levels ($k = 6, 8, 10, 12$), residue class $(2^k - 1)/3$ (alternating bits) had the smallest observed average stopping time (4/4 tested levels).

**Regeneration command:** `./build/collatz residue_evolution 64 4096 50000000` *(legacy 50M run; pending Phase 2 automated CI checksum)*

```text
Hardest observed residues (2^k - 1):
  k= 6:  residue   63 = 111111         avg = 208.46 steps
  k= 8:  residue  255 = 11111111       avg = 134.50 steps
  k=10:  residue 1023 = 1111111111     avg = 142.56 steps
  k=12:  residue 4095 = 111111111111   avg = 152.47 steps
  Observed scorecard: 7/7

Easiest observed residues ((2^k-1)/3):
  k= 6:  residue   21 = 010101         avg =  88.59 steps (mod 64: 146.21)
  k= 8:  residue   85 = 01010101       avg =  80.94 steps
  k=10:  residue  341 = 0101010101     avg =  73.72 steps
  k=12:  residue 1365 = 010101010101   avg =  66.77 steps
  Observed scorecard: 4/4 applicable levels
```

![Residue Evolution](../data/residue_evolution.png)

---

## Finding 6 · First-Step $v_2$ Lemma & Symbolic Family Check *(formerly Finding 5b)*

> **Clarification:** The elementary algebra below establishes the **first-step** (and for $2^k - 1$, first $(k-1)$-step) 2-adic valuation $v_2(3n+1)$. It does **not** prove that these residue classes globally maximize or minimize *total* average stopping time across all $n$; Observations A and B in Finding 5 remain empirical observations.

- **First-step lemma for $(2^k - 1)/3$ (even $k \ge 4$):**  
  Let $n = (2^k - 1)/3$. Then $3n + 1 = 2^k$, so $v_2(3n+1) = k$ and $T(n) = 1$ in a single odd step.
- **First-step lemma for $n \equiv 2^k - 1 \pmod{2^k}$ ($k \ge 2$):**  
  Then $3n + 1 \equiv 2(3\cdot 2^{k-1} - 1) \pmod{2^{k+1}}$, where $3\cdot 2^{k-1} - 1$ is odd, giving $v_2(3n+1) = 1$ (and by induction, $v_2 = 1$ for the first $k-1$ odd steps).

**Regeneration command:** `./build/collatz theorem_check 60` *(verified up to $k=60$ in C++ and $k=500$ in `scripts/verify_theorems.py`)*

| Family | Initial $v_2$ | Observed Avg $v_2$ ($k = 1 \dots 20$) | Observed Behavior |
|---|---|---|---|
| $2^k - 1$ | **always 1** | 1.7–2.1 | Initial expansion run of $k-1$ steps |
| $(2^k-1)/3$ | **always $k$** | exactly $k$ | Single-odd-step collapse to 1 |
| $2^k + 1$ | always 2 | 1.75–3.0 | Mixed behavior |
| $(2^k+1)/3$ | always 1 | 1.75–2.5 | Near-hard initial behavior |

---

## Finding 7 · Binary Feature Regression & Difficulty Heatmap *(formerly Finding 6)*

**Observation:** In a $64 \times 64$ modulus grid over $n \le 1{,}000{,}000$, high-stopping-time residue classes cluster in high 1-bit-density regions.

**Regeneration commands:** `./build/collatz heatmap 64 1000000`, `./build/collatz binary 1000000 256`, `./build/collatz importance 1000000` *(legacy 1M runs; pending Phase 2 automated CI checksum)*

- 11-feature binary OLS: **Joint $R^2 = 0.9260$**
- 19-feature extended OLS (`advanced_binary`): captures run-length structure, entropy, and ternary residues across 256 modular classes
- Top correlates with `avg_steps`:
  - `avg_odd_mult`: Pearson $r = -0.52$ ($\Delta R^2 = 0.537$ in LOO test)
  - `longest_run_of_1s`: $r = +0.47$
  - `hamming_weight`: $r = +0.40$
  - `bit_entropy`: $\Delta R^2 = 0.005$ (all remaining features combined $< 0.01$)

![Difficulty Heatmap](../data/heatmap.png)

---

## Finding 8 · Reverse Collatz Tree Exponential Growth *(formerly Finding 7)*

**Observation:** Breadth-first search of the reverse Collatz tree over depths 30–80 shows exponential node-count growth:
$$N(d) \approx C \cdot (1.263729)^d$$

**Regeneration commands:** `./build/collatz tree 70` and `./build/collatz growth 30 70 data/csv/reverse_tree_70.csv`

| Metric | Value |
|---|---|
| Empirical growth constant $k$ | **1.263729** |
| 95% CI | [1.263743, 1.263788] |
| $R^2$ | **1.000000** |
| Log-space RMSE | 0.000439 |
| Total unique nodes (depth 40) | 36,584 |
| Total unique nodes (depth 70) | 40,992,250 |

*(In [RESEARCH_PAPER.md](RESEARCH_PAPER.md#10-theorem-9-exact-algebraic-reverse-collatz-tree-growth-constant), the Perron–Frobenius transfer matrix mod $2\cdot 3^m$ yields the exact cubic root $\lambda^* = 1.2637626\dots$ of $3\lambda^3 - 4\lambda - 1 = 0$, lying inside the empirical 95% CI.)*

![Reverse Tree Growth](../data/tree_growth.png)

---

## Finding 9 · Peak-to-Start Ratio $R(n) = \text{peak}(n)/n$ Records *(formerly Finding 8)*

**Observation:** Searches for starting values whose trajectories reach the largest multiple of $n$ before converging to 1.

**Regeneration commands:**
- Legacy 50M scan: `./build/collatz near_cex 50000000`
- Certified 128-bit 1 Trillion ($10^{12}$) lossless $2^{24}$ sieve: `./build/collatz record_sieve 1000000000000 24 2`

**Results at $N = 50{,}000{,}000$:**

| Rank | $n$ | $R(n) = \text{peak}/n$ | Peak Value | Steps |
|------|-----|----------------------|------------|-------|
| 1 | 19,638,399 | **15,596,837.87×** | 306,296,925,203,752 | 606 |
| 2 | 38,595,583 | 12,297,720× | 474,637,698,851,092 | 483 |
| 3 | 29,457,599 | 10,397,891× | 306,296,925,203,752 | 604 |

*(Extended to $10^{12}$ in `record_sieve`: top certified record under 1 Trillion is $n = 871{,}673{,}828{,}443$ with $R(n) = 459{,}528{,}240{,}668.57\times$ and exact 128-bit peak $400{,}558{,}740{,}821{,}250{,}122{,}033{,}728$.)*

---

## Finding 10 · Finite-Range Graph Cycle Check *(formerly Finding 9)*

**Observation:** A directed-graph DFS over trajectories starting at $3 \le n \le 50{,}000{,}000$ found **zero non-trivial cycles** other than $\{4 \to 2 \to 1\}$.

**Regeneration command:** `./build/collatz graph 50000000`

> **Scope note:** This check covers $n \le 50{,}000{,}000$ only. It is a finite-range consistency check, not a novel bound and not a proof for larger integers. (A sourced summary of the largest known verifications will be added in `docs/prior_art.md` during Phase 3.)

# Detailed Empirical Findings & Observations

> **Status:** research notes, not peer reviewed.  
> **Scope:** Nothing in this document proves the Collatz conjecture. Full statistical tests (including cases where checks undermine earlier claims) are in [docs/SCIENTIFIC_AUDIT.md](SCIENTIFIC_AUDIT.md), and sourced literature comparisons are in [docs/prior_art.md](prior_art.md). Core C++ correctness (`1M` Python cross-check, 15 golden CSVs at `N=10,000`, ASan+UBSan, TSan) runs in CI via `scripts/reproduce_all.sh`; legacy 50M runs outside the CI suite are marked `[50M legacy CSV]`.

---

## Finding 1 · Stopping-Time vs. Drift Telescoping Identity (Circularity Audit)

**Observation & Phase 3 Circularity Audit (`scripts/phase3_scientific_audit.py`):** Regressing total stopping time $S(n)$ against $\frac{\ln n}{|\mu_n|}$ yields $R^2 = 0.9762$ across $n \le 50{,}000{,}000$ ($0.9990$ on odd $n$). However, Phase 3 proved algebraically that this is a **post-hoc circular near-identity**, not a predictive law:
$$S(n) = (\ln n + \varepsilon(n))\!\left(\frac{1 + \ln 3 / \ln 2}{|\mu_n|} + \frac{1}{\ln 2}\right) \approx \frac{2.5850}{|\mu_n|}\ln n + 1.4427\,\ln n + O(\varepsilon).$$

Refitting strictly on **pre-trajectory** features (disjoint train odd $n \in [3, 500\text{k}]$ $\to$ held-out test odd $n \in [500\text{k}+1, 1\text{M}]$):

| Predictor Set | Available Before Trajectory? | Held-Out Test $R^2$ | Held-Out Test MAE (steps) |
|---|---|---:|---:|
| Circular post-hoc $\ln(n)/|\mu_n|$ (same trajectory) | **No** | 0.9990 *(50M all-$n$: 0.9762)* | 1.78 *(50M: 6.70)* |
| Single global drift constant $\ln(n)/|\bar{\mu}|$ | Yes | **0.0011** | 47.77 |
| Pre-trajectory (`bit_len`, `popcount`, train `mod 1024` mean) | Yes | **0.1020** | 45.76 |
| Pre-trajectory + first 4 values of $v_2$ | Yes | **0.1052** | 45.69 |

**Regeneration commands:** `python3 scripts/phase3_scientific_audit.py` (audit) and `./build/collatz drift_law 50000000` `[50M legacy CSV]`

![Drift Law Fit](../data/drift_law.png)

---

## Finding 2 · Odd-to-Odd Drift Spectrum by Residue Class (Out-of-Sample Audit)

**Observation & Disjoint Audit:** Average logarithmic drift grouped by residue class mod $2^k$ correlates with class-average stopping time over the same range, but Phase 3 disjoint testing separates rank transfer from $R^2$ shrinkage.

**Regeneration commands:** `./build/collatz drift_spectrum 10000 64` (CI golden checksum) / `./build/collatz drift_spectrum 50000000 <modulus>` `[50M legacy CSV]` / `python3 scripts/phase3_scientific_audit.py`

**In-sample 50M results (same range for drift and stopping time):**

| Modulus | Pearson $r$ | $R^2$ (same-range) |
|---------|-------------|-------------------|
| 1024 | 0.9730 | 0.9467 |
| 2048 | 0.9693 | 0.9396 |
| 4096 | 0.9656 | 0.9324 |

**Strictly disjoint out-of-sample audit (512 odd classes mod 1024, `[3, 500k] -> [500k+1, 1M]`):**
- In-sample (`[3, 500k] -> [3, 500k]`): $r = 0.9230$, $R^2 = 0.8518$, MAE $= 4.85$ steps.
- Out-of-sample (`train mu -> test S`): **$r = 0.9145$**, **$R^2 = 0.2479$**, MAE $= 14.24$ steps (relative class rankings transfer, while $R^2$ drops due to the $\ln n$ stopping-time shift).

**Mean-drift definition clarification (replaces earlier heuristic-comparison note):**
- Per-trajectory unweighted mean at $N = 50\text{M}$: $\mu_{\text{traj}}(50\text{M}) = -0.34921927$ ($100\text{B}$: $-0.32723503$).
- **Per-step pooled mean** at $N = 50\text{M}$: $\mu_{\text{step}}(50\text{M}) = -0.28357840$ ($100\text{B}$: $-0.28484488$).
- Random-walk heuristic $\ln(3/4) = -0.28768207$.
- **Correction:** Per-step pooled drift is slightly *slower* than $\ln(3/4)$ due to the $+1$ perturbation and approaches $\ln(3/4)$ from above as $N \to \infty$; trajectories do **not** contract faster than $\ln(3/4)$.

![Stopping Time vs Logarithmic Drift](../data/drift_scatter.png)

---

## Finding 3 · Drift Across Moduli and Finite-Size Scaling (Modules 21, 22, 25, 27, 31)

### 3a. Stability Across Moduli at Fixed $N = 50{,}000{,}000$
**Regeneration commands:** `./build/collatz drift_convergence 10000` (CI golden checksum) / `./build/collatz drift_convergence 50000000` `[50M legacy CSV]`

| Modulus | $k$ | $\mu_k$ | Variance $\sigma^2$ |
|---------|-----|---------|---------------------|
| 1024 | 10 | −0.34921926 | 0.00323209 |
| 2048 | 11 | −0.34921926 | 0.00361809 |
| 4096 | 12 | −0.34921925 | 0.00401005 |
| 8192 | 13 | −0.34921925 | 0.00440896 |
| 16384 | 14 | −0.34921925 | 0.00481504 |
| 32768 | 15 | −0.34921922 | 0.00523247 |

Total variation across 5 successive doublings of modulus at fixed $N = 50\text{M}$: **< 4 × 10⁻⁸**. Because $\mu_k$ aggregates the same $N$ trajectories, constancy across $k$ reflects binning consistency at fixed $N$ rather than a universal limit across $N$.

![Drift Convergence](../data/drift_convergence.png)

### 3b. Finite-Size Scaling Across $N = 10^6 \to 10^{11}$
Extending computation from $10^6$ to $10^{11}$ in exact 128-bit arithmetic (catching 2 `uint64_t` overflows in $(20\text{B}, 50\text{B}]$ and 34 more in $(50\text{B}, 100\text{B}]$) gives:

**Regeneration commands:** `./build/collatz fast_drift 50000000000 28 2`, `./build/collatz fast_drift_segment 50000000000 100000000000 28 2`, and `python3 scripts/phase3_scientific_audit.py`

| Limit $N$ | Per-Trajectory $\mu_{\text{traj}}(N)$ | Per-Step Pooled $\mu_{\text{step}}(N)$ |
| ---: | ---: | ---: |
| 1M | −0.37347939 | −0.28196901 |
| 10M | −0.35742381 | −0.28312713 |
| 50M | −0.34921927 | −0.28357840 |
| 100M | −0.34622476 | — |
| 500M | −0.34033701 | — |
| 1B | −0.33813764 | −0.28419560 |
| 3B | −0.33501163 | — |
| 20B | −0.33044746 | −0.28464733 |
| 50B | −0.32856307 | −0.28476253 |
| 100B | −0.32723503 | −0.28484488 |

### 3c. Confidence Intervals, Model Comparison & Oscillation Permutation Test (Modules 22, 25, 27)
- **Asymptote CI test (`scripts/phase3_scientific_audit.py`):** Unconstrained 3-parameter OLS $\mu_{\text{traj}}(N) = a + b/\ln N + c/\ln^2 N$ on the 14 exact 128-bit checkpoints yields $\hat{a} = -0.29101148$ ($\text{SE} = 0.000177$; OLS 95% CI `[-0.29140043, -0.29062253]`; 10,000-resample bootstrap 95% CI `[-0.29200166, -0.29059544]`). Neither interval includes $\ln(3/4) = -0.28768207$ because truncating the $\operatorname{li}(N)/N$ averaging series at $1/\ln^2 N$ biases $\hat{a}$ downward by $\sim -0.0033$; fixing $a = \ln(3/4)$ in the exact $\operatorname{li}(N)/N$ basis gives $R^2 = 0.999991$, MAE $= 2.82 \times 10^{-5}$.
- **Model selection (Module 25):** Over Candidate 3-parameter forms, $a + b/\log(N) + c/\log^2(N)$ achieved $R^2 = 0.999995$, LOOCV MAE $= 5.75 \times 10^{-5}$, AIC $= -261.77$, BIC $= -260.08$.
- **Oscillation test (Module 27):** Frequency sweep over $r(N) = d\sin(\alpha\log N + \beta)$ gave $R^2 = 0.72878$, with **1,730 / 10,000** shuffled-residual permutations exceeding it (raw $p = 0.173$; Bonferroni-adjusted $p_{\text{adj}} = 1.000$ across $m = 21$ exploratory modules) — **not significant**.

---

## Finding 4 · Empirical $v_2$ Transition Independence

**Observation:** Sequential $v_2(3n+1)$ transitions match the memoryless geometric $(0.5)^k$ distribution globally across $n \le 50{,}000{,}000$.

**Regeneration command:** `./build/collatz v2_markov 50000000` `[50M legacy CSV]`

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

**Regeneration command:** `./build/collatz residue_evolution 64 4096 50000000` `[50M legacy CSV]`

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

**Regeneration commands:** `./build/collatz theorem_check 20` (CI golden checksum) / `python3 scripts/phase3_scientific_audit.py` (exact big-int brute force for all $k = 2 \dots 60$) / `./build/collatz theorem_check 60` / `python3 scripts/verify_theorems.py` ($k = 500$)

| Family | Initial $v_2$ | Observed Avg $v_2$ ($k = 1 \dots 20$) | Observed Behavior |
|---|---|---|---|
| $2^k - 1$ | **always 1** | 1.7–2.1 | Initial expansion run of $k-1$ steps |
| $(2^k-1)/3$ | **always $k$** | exactly $k$ | Single-odd-step collapse to 1 |
| $2^k + 1$ | always 2 | 1.75–3.0 | Mixed behavior |
| $(2^k+1)/3$ | always 1 | 1.75–2.5 | Near-hard initial behavior |

---

## Finding 7 · Binary Feature Regression & Difficulty Heatmap *(formerly Finding 6)*

**Observation:** In a $64 \times 64$ modulus grid over $n \le 1{,}000{,}000$, high-stopping-time residue classes cluster in high 1-bit-density regions (in-sample on residue-class averages).

**Regeneration commands:** `./build/collatz binary 10000 64` (CI golden checksum) / `./build/collatz heatmap 64 1000000`, `./build/collatz binary 1000000 256`, `./build/collatz importance 1000000` `[1M legacy CSV]`

- 11-feature binary OLS: **Joint $R^2 = 0.9260$** (in-sample)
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

**Regeneration commands:** `./build/collatz tree 18` (CI golden checksum) / `./build/collatz tree 70` and `./build/collatz growth 30 70 data/csv/reverse_tree_70.csv`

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
- CI golden checksum (`N=100,000`): `./build/collatz record_sieve 100000 14 2`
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

> **Scope note (not novel):** This check covers $n \le 50{,}000{,}000$ only. By comparison, David Barina (2025, *The Journal of Supercomputing* 81(7), art. 810; <https://pcbarina.fit.vutbr.cz/>) verified convergence for all $n < 2^{71} \approx 2.36 \times 10^{21}$, and Christopher Hercher (2023, <https://arxiv.org/pdf/2201.00406>) proved no non-trivial $m$-cycles exist with $m \le 91$. See [docs/prior_art.md](prior_art.md).

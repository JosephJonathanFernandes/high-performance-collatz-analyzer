# Topic 13: Tao’s 3-Adic Syracuse Stationary Measure, $3n-1$ Three-Basin Cumulant Invariance, and $5n+1$ Supercritical Cramér–Lundberg Capture Scaling

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic13_3adic_and_crandall_runner.cpp`](../scripts/topic13_3adic_and_crandall_runner.cpp) and [`scripts/topic13_analysis_and_plots.py`](../scripts/topic13_analysis_and_plots.py).*

---

## 1. Main Findings

1. **Tao’s Exact 3-Adic Syracuse Stationary Measure $\pi_m$ on $\mathbb{Z}/3^m\mathbb{Z}$ ($m = 1 \dots 5$) & Exact $m$-Step Relaxation:**
   - Under the Syracuse map $S(n) = (3n+1)/2^{v_2(3n+1)}$, iterates after step 0 are never $\equiv 0 \pmod 3$, and the induced Markov chain $X_{j+1} \equiv (3X_j + 1)2^{-V_j} \pmod{3^m}$ ($V_j \sim \mathrm{Geom}(1/2)$) has a unique, strongly non-uniform stationary measure $\pi_m$ — the finite-level projection of the 3-adic Syracuse random variable used in Tao (2019, <https://arxiv.org/pdf/1909.03562>).
   - Because $V_j = 1$ (probability $1/2$) fixes $-1 \in \mathbb{Z}_3$, $\pi_m$ peaks sharply at $3^m - 1 \equiv -1 \pmod{3^m}$: **2.00×** non-uniformity $\bmod 3$, **11.00×** $\bmod 9$, **29.14×** $\bmod 27$ (`17.77%` at `26` vs. `0.61%` at `25`), **50.16×** $\bmod 81$, and **101.61×** $\bmod 243$.
   - **Exact $m$-step relaxation verified:** Starting from `1,000,000` uniform odd integers in $[10^{15}, 2\cdot 10^{15})$, $\mathrm{TV}(\hat p_k, \pi_3)$ modulo $27 = 3^3$ drops from `0.4897` ($k=0$) → `0.3279` ($k=1$) → `0.2016` ($k=2$) → **`0.00181` at $k = 3$** (a **111× drop at $k = m$**), reaching **`0.00129`** (`KL = 6.7 × 10^{-6}`) by $k = 6$.
   - *Honesty note on size-biased bulk pooling:* Pooling all `90.26M` bulk steps ($n_j > 10^4$, $j \ge 5$) yields a small nonzero residual `TV = 0.00548` ($\bmod 3$) / `0.01546` ($\bmod 27$) because longer trajectories contribute more steps and have slightly higher $V_j = 1$ frequency (size-biasing toward $2 \pmod 3$). Fixed-step ensembles ($k \ge m$) remove this conditioning and match $\pi_3$ to `TV = 0.00129`.

2. **$3n - 1$ Three-Basin Invariance & Bulk Cumulant Equivalence ($10^6 \to 10^{16}$):**
   - Iterating $S_{-}(n) = (3n-1)/2^{v_2(3n-1)}$ across `3,000,000` uniform odd integers (`500k` per scale from $10^6$ to $10^{16}$, `0` timeouts) reveals three **scale-invariant** basins of attraction: `{1}` (`32.65%`), `{5, 7}` (`32.51%`), and `{17, 25, 37, 41, 55, 61, 91}` (`34.84%`).
   - All three stopping-time cumulant slopes match the **exact Geometric-Step Wald laws** of $3n+1$ inside their 95% CIs:
     - $d\kappa_1/d\ln n = 3.4740$ (95% CI `[3.4688, 3.4792]`, exact `3.4761`, **IN ✓**)
     - $d\kappa_2/d\ln n = 40.3667$ (95% CI `[40.1733, 40.5600]`, exact `40.3592`, **IN ✓**)
     - $d\kappa_3/d\ln n = 1114.25$ (95% CI `[1096.48, 1132.03]`, exact Geometric-Step `1114.06`, **IN ✓ — within `0.017%`**)

3. **$5n + 1$ Supercritical Cramér–Lundberg Capture Exponent ($\theta^*_{5n+1} = -0.34908136$):**
   - For the supercritical map $S_5(n) = (5n+1)/2^{v_2(5n+1)}$ (positive drift $\ln(5/4) = +0.2231 > 0$), the MGF $\phi_5(\theta) = 5^\theta/(2^{\theta+1}-1)$ equals $1$ at the unique negative Cramér–Lundberg root **$\theta^*_{5n+1} = -0.34908136$**, predicting power-law decay $P(\text{capture} \mid n_0 = n) \sim C_5\,n^{\theta^*_{5n+1}}$ (`0.4476×` per decade).
   - Across 6 decades ($10^4 \to 10^9$, `855,000` odd integers, `0` timeouts, escape cutoff $2^{110}$), exact Poisson MLE confirms $\theta^*_{5n+1}$ on both observables:
     - **Cycle capture `{1,3}, {13,33,83}, {17,27,43}` (`2,634` events):** $\hat\theta = -0.34090$, 95% CI `[-0.35559, -0.32630]` (`LRT = 1.1957`, **`p = 0.2742`**, **IN ✓**).
     - **Downward barrier hit $\min_k n_k \le 100$ (`10,780` events):** $\hat\theta = -0.34803$, 95% CI `[-0.35531, -0.34077]` (`LRT = 0.0806`, **`p = 0.7764`**, **IN ✓ — within `0.30%`**).

---

## 2. Figures & Detailed Tables

![Tao 3-adic stationary measure and 5n+1 capture law](../data/three_adic_and_crandall.svg)

### Tao’s 3-Adic Stationary Measure vs. Empirical Collatz ($\bmod 3 \dots 243$)

| Modulus $3^m$ | Coprime States | Bulk Pool `TV` (`90.26M` steps) | Bulk Pool `KL` | $\max(\pi_m)$ (at $-1$) | $\min_{\text{cop}}(\pi_m)$ | Peak / Trough |
|---:|---:|---:|---:|---:|---:|---:|
| `3` | `2` | `0.005480` | `0.000068` | `0.666667` | `0.333333` | `2.00×` |
| `9` | `6` | `0.010068` | `0.000375` | `0.349206` | `0.031746` | `11.00×` |
| `27` | `18` | `0.015461` | `0.000700` | `0.177651` | `0.006096` | `29.14×` |
| `81` | `54` | `0.018400` | `0.000997` | `0.089735` | `0.001789` | `50.16×` |
| `243` | `162` | `0.020886` | `0.001294` | `0.045176` | `0.000445` | `101.61×` |

### Exact $m$-Step Relaxation ($\bmod 27 = 3^3$, `1,000,000` Uniform Odds at $10^{15}$)

| Step $k$ | `0` | `1` | `2` | **`3` ($= m$)** | `4` | `5` | `6` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\mathrm{TV}(\hat p_k, \pi_3)$ | `0.48966` | `0.32788` | `0.20164` | **`0.00181`** | `0.00173` | `0.00147` | **`0.00129`** |

### $5n + 1$ Supercritical Capture & Barrier-Hit Counts ($10^4 \to 10^9$)

| Scale | $N$ Odds | Captured (`{1,3},{13..},{17..}`) | $P(\text{capture})$ | Hit $\le 100$ | $P(\min n_k \le 100)$ | Escaped ($>2^{110}$) |
|---|---:|---:|---:|---:|---:|---:|
| `1e4` | `5,000` | `135` | `0.027000` | `532` | `0.106400` | `4,865` |
| `1e5` | `50,000` | `595` | `0.011900` | `2,459` | `0.049180` | `49,405` |
| `1e6` | `200,000` | `1,076` | `0.005380` | `4,504` | `0.022520` | `198,924` |
| `1e7` | `200,000` | `506` | `0.002530` | `2,039` | `0.010195` | `199,494` |
| `1e8` | `200,000` | `207` | `0.001035` | `843` | `0.004215` | `199,793` |
| `1e9` | `200,000` | `115` | `0.000575` | `403` | `0.002015` | `199,885` |

---

## 3. Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic13_3adic_and_crandall_runner.cpp -o /tmp/topic13_runner
/tmp/topic13_runner > data/topic13_3adic_crandall_raw.csv
python3 scripts/topic13_analysis_and_plots.py
```

## 4. References
- T. Tao (2019 / 2022), *"Almost all orbits of the Collatz map attain almost bounded values"*, *Forum of Mathematics, Pi* 10, e12. <https://arxiv.org/pdf/1909.03562>
- A. V. Kontorovich & J. C. Lagarias (2010), *"Stochastic models for the $3x+1$ and $5x+1$ problems"*, in *The Ultimate Challenge: The $3x+1$ Problem*, AMS, pp. 131–188. <https://arxiv.org/pdf/0910.1944>

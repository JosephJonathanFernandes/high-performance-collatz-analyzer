# Topic 11: Non-Gaussian Cumulants, Bulk vs. Terminal-Tail Green–Kubo Autocorrelation, and Exact Cramér / Lagarias–Weiss Large Deviations

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic11_moments_runner.cpp`](../scripts/topic11_moments_runner.cpp) and [`scripts/topic11_diffusion_and_large_deviations.py`](../scripts/topic11_diffusion_and_large_deviations.py).*

---

## 1. Research Questions & Main Findings

In Topics 6–10 we established the first-moment finite-size scaling of trajectory-averaged drift $\mu_{\text{traj}}(N)$ and the Cramér–Lundberg martingale law ($\theta^* = 1$) for `uint64_t` excursion overflows up to $5\times 10^{11}$. Here we extend the investigation to the **full distribution** of the Syracuse odd-step stopping time $K(n)$ across **11 orders of magnitude** ($10^6 \to 10^{17}$, exact 128-bit histogram arithmetic, zero floating-point moment drift):

1. **Exact Non-Gaussian 3rd & 4th Cumulants (Brownian / Inverse-Gaussian Falsified by >85σ):**
   - By Wald's martingale identity $\Lambda_K(t) \sim \ln n \cdot \Lambda_X^{-1}(-t)$ for geometric Syracuse steps $X_j = \ln 3 - V_j \ln 2$ ($V_j \sim \mathrm{Geom}(1/2)$), the first four cumulants per $\ln n$ are:
     $$\frac{\kappa_1(K)}{\ln n} \to \frac{1}{|m|} = 3.4761, \qquad \frac{\kappa_2(K)}{\ln n} \to \frac{\kappa_2(X)}{|m|^3} = 40.3592,$$
     $$\frac{\kappa_3(K)}{\ln n} \to \frac{3\kappa_2(X)^2}{|m|^5} + \frac{\kappa_3(X)}{|m|^4} = 1114.06 \quad (\text{vs. Brownian/IG } 1405.79,\; -20.75\%),$$
     $$\frac{\kappa_4(K)}{\ln n} \to \frac{15\kappa_2(X)^3}{|m|^7} + \frac{10\kappa_2(X)\kappa_3(X)}{|m|^6} + \frac{\kappa_4(X)}{|m|^5} = 50784.8 \quad (\text{vs. Brownian/IG } 81610.2,\; -37.77\%).$$
   - Extrapolating 14 clean shells ($10^6 \to 10^{17}$) in $1/\ln n$ recovers **all four exact geometric-step cumulants inside their 95% confidence intervals** and falsifies the Brownian/Inverse-Gaussian approximation by **85.3σ** on $\kappa_3$ and **106.2σ** on $\kappa_4$.
2. **Bulk vs. Terminal-Tail Green–Kubo $v_2$-Autocorrelation (278× Drop):**
   - Measuring $V_j = v_2(3n_j+1)$ across *all* trajectory steps reveals a persistent lag-4 autocorrelation ($\rho_4 = +0.0765$ at `10M–20M`, decaying as $O(1/\ln n)$ to $+0.0288$ at $10^{17}$).
   - Restricting to **bulk steps ($n_j > 10^4$)** eliminates this signal completely: at $10^{17}$ (`222.5M` bulk steps), $\operatorname{Var}(V) = 2.00082$ (exact $\mathrm{Geom}(1/2) = 2.00000$), $\rho_4$ drops by **277.6×** to `+0.00010`, and the Green–Kubo effective diffusion ratio $\sigma^2_{\text{eff}} / \sigma^2_{\text{iid}} = 0.99596$. The full-trajectory correlation is 100% a deterministic terminal-funnel boundary effect.
3. **Methodological Warning — Contiguous-Window Local Coalescence Bias:**
   - Sampling `2,000,000` *consecutive* odd integers at $10^{15}$ (`contig_1e15`) instead of uniform dyadic draws (`unif_1e15`) causes a **$-28\%$ variance collapse** (`987.4` vs `1370.7`), flips skewness to the **wrong sign** (`-0.635` vs `+0.603`), inflates excess kurtosis by **3.3×**, and creates a **50× spurious bulk autocorrelation** at lag 7 (`-0.0306` vs `-0.0006`) due to shared high-bit prefixes and early trajectory coalescence.
4. **Exact Cramér / Lagarias–Weiss Large-Deviation Rate Function $I_{\text{odd}}(\alpha)$:**
   - Derived in closed algebraic form; solving $I_{\text{odd}}(\alpha^*_{\text{odd}}) = 1$ gives $\alpha^*_{\text{odd}} = 25.38542874$, which maps identically to Lagarias & Weiss (1992)'s compressed-map extremal constant $\gamma_0 = (\alpha^*_{\text{odd}}\ln 3 + 1)/\ln 2 = 41.67764766$ ([Project Euclid](https://projecteuclid.org/journals/annals-of-applied-probability/volume-2/issue-1/The-3x--1-Problem-Two-Stochastic-Models/10.1214/aoap/1177005779.full)).
   - Empirical tail rates $-\ln P(K \ge \alpha \ln n)/\ln n$ descend monotonically toward $I_{\text{odd}}(\alpha)$ across `10M → 10^17`, matching closely after Bahadur–Rao finite-size adjustment.
5. **High-$N$ Confirmation of Topic 10's Martingale Overflow Law ($\theta^* = 1$):**
   - Across `44,909` exact single-step `3n+1 > 2^64-1` overflow events in `unif_1e13`–`unif_1e17` (`31.7×` larger than the 500B sample), exact Poisson MLE yields **$\hat\theta = 0.99553$, 95% CI `[0.98421, 1.00696]`** (`LRT = 0.5921`, `p = 0.4416`), confirming $\theta^* = 1$ to within `0.45%` with $C_{\text{CL}}(3n/2^{64}) = 0.82843 \le 1.0$ (Doob maximal bound). *(Note: `FastSyracuseEngine` in Topic 10 checks `cur > 2^64-1` only at 16-halving-step jump checkpoints, which yields a smaller prefactor `0.418` with the same universal exponent $\theta^* = 1$.)*

---

## 2. Exact Cumulant Scaling ($10^6 \to 10^{17}$)

![Non-Gaussian 3rd cumulant and Green-Kubo autocorrelation](../data/cumulant_and_green_kubo.svg)

Linear $1/\ln n$ extrapolations over the 14 clean regimes (4 exhaustive complete shells `1M–20M` + 10 deterministic SplitMix64 uniform dyadic shells `[10^k, 2×10^k)` for $k=8\dots 17$, `2M` odd integers each):

| Quantity | Extrapolated $a$ | SE($a$) | 95% $t$-CI | Exact Geometric-Step | Brownian / IG | Outcome |
|---|---:|---:|---|---:|---:|---|
| $\kappa_1(K)/\ln n$ | `3.4755` | `0.0006` | `[3.4741, 3.4769]` | `3.4761` | `3.4761` | **IN ✓** |
| $\kappa_2(K)/\ln n$ | `40.3317` | `0.0357` | `[40.2539, 40.4095]` | `40.3592` | `40.3592` | **IN ✓** |
| $\kappa_3(K)/\ln n$ | `1112.03` | `3.44` | `[1104.53, 1119.53]` | **`1114.06`** | `1405.79` | **Geom IN ✓ / IG OUT (`85.3σ`)** |
| $\kappa_4(K)/\ln n$ | `50381.3` | `293.9` | `[49740.9, 51021.7]` | **`50784.8`** | `81610.2` | **Geom IN ✓ / IG OUT (`106.2σ`)** |
| $\gamma_1(K)\sqrt{\ln n}$ | `4.4271` | `0.0121` | `[4.4008, 4.4534]` | `4.3450` | `5.4828` | *Nonlinear ratio curvature ($O(1/\ln^2 n)$)* |
| $\gamma_2(K)\ln n$ | `32.5046` | `0.2112` | `[32.0445, 32.9648]` | `31.1780` | `50.1025` | *Nonlinear ratio curvature ($O(1/\ln^2 n)$)* |

*Honesty note on normalized ratios:* While the raw additive cumulants $\kappa_1, \kappa_2, \kappa_3, \kappa_4$ are linear in $\ln n$ (up to $O(1)$ boundary constants) and all four hit the exact geometric-step values inside their 95% CIs, the normalized ratios $\gamma_1\sqrt{\ln n} = (\kappa_3/x)/(\kappa_2/x)^{3/2}$ and $\gamma_2\ln n = (\kappa_4/x)/(\kappa_2/x)^2$ have $O(1/\ln^2 n)$ curvature, causing a pure linear fit in $1/\ln n$ to overshoot slightly (`4.427` vs `4.345`, `32.50` vs `31.18`).

---

## 3. Bulk vs. All-Step Green–Kubo $v_2$-Autocorrelation

| Regime | All-Step $\operatorname{Var}(V)$ | All-Step $\rho_4$ | All-Step $\sigma^2_{\text{eff}}/\sigma^2_{\text{iid}}$ | Bulk ($n_j > 10^4$) $\operatorname{Var}(V)$ | Bulk $\rho_4$ | Bulk $\sigma^2_{\text{eff}}/\sigma^2_{\text{iid}}$ | $\rho_4$ Drop |
|---|---:|---:|---:|---:|---:|---:|---:|
| `exact_1M_2M` | `1.83615` | `+0.09197` | `1.3590` | `2.00632` | `+0.00445` | `0.9984` | `20.6×` |
| `exact_10M_20M` | `1.85813` | `+0.07647` | `1.3046` | `2.00254` | `+0.00206` | `0.9934` | `37.1×` |
| `unif_1e11` | `1.90845` | `+0.04612` | `1.1909` | `2.00165` | `+0.00058` | `0.9953` | `79.0×` |
| `unif_1e14` | `1.92740` | `+0.03554` | `1.1486` | `2.00118` | `+0.00035` | `0.9959` | `102.2×` |
| `unif_1e17` | `1.94003` | `+0.02885` | `1.1216` | `2.00082` | `+0.00010` | `0.9960` | **`277.6×`** |

### Contiguous-Window Coalescence Control at $10^{15}$

| Regime (`N = 2,000,000` odds) | $\mathbb{E}[K]$ | $\operatorname{Var}(K)$ | Skewness $\gamma_1$ | Excess Kurtosis $\gamma_2$ | Bulk $\rho_7$ |
|---|---:|---:|---:|---:|---:|
| `unif_1e15` (uniform in $[10^{15}, 2\cdot 10^{15})$) | `122.79` | `1370.67` | `+0.6031` | `0.5935` | `-0.00062` |
| `contig_1e15` (consecutive $[10^{15}+1, 10^{15}+4\cdot 10^6)$) | `128.76` | `987.35` (`-28%`) | **`-0.6351` (wrong sign)** | `1.9631` (`3.3×`) | `-0.03063` (`50×`) |

---

## 4. Exact Cramér / Lagarias–Weiss Large-Deviation Rate Function

![Cramér / Lagarias-Weiss large-deviation rate function](../data/large_deviations_rate_function.svg)

For $X_j = \ln 3 - V_j \ln 2$ with MGF $\phi(\theta) = 3^\theta / (2^{\theta+1}-1)$, maximizing $-\theta - \alpha\ln\phi(\theta)$ over $\theta \ge 0$ for $\alpha > 1/|m|$ yields the closed-form solution:
$$u(\alpha) = 2^{\theta^*(\alpha)+1} = \frac{\ln 3 + 1/\alpha}{\ln 3 + 1/\alpha - \ln 2}, \qquad I_{\text{odd}}(\alpha) = -\theta^*(\alpha) - \alpha \ln\!\left(\frac{3^{\theta^*(\alpha)}}{u(\alpha)-1}\right).$$

- Solving $I_{\text{odd}}(\alpha^*_{\text{odd}}) = 1$ gives **$\alpha^*_{\text{odd}} = 25.38542874$**, corresponding to compressed $T$-step constant $\gamma_0 = (\alpha^*_{\text{odd}}\ln 3 + 1)/\ln 2 = 41.67764766$ (Lagarias & Weiss 1992) and full Collatz step constant $\gamma_C = 67.06307639$.
- Our exact `500B` verified record ($n = 426{,}635{,}908{,}975$) has $K = 496$ odd steps ($\alpha = 18.522$), $T = 825$ compressed steps ($\gamma_T = 30.807$), and $1{,}321$ full steps ($\gamma_C = 49.329$), cleanly below the asymptotic supremum.

| $\alpha = K/\ln n$ | Exact $I_{\text{odd}}(\alpha)$ | `10M–20M` (raw) | `1e11` (raw) | `1e14` (raw) | `1e17` (raw) | `1e17` (Bahadur–Rao adj.) |
|---:|---:|---:|---:|---:|---:|---:|
| `5.0` | `0.02137` | `0.10753` | `0.08254` | `0.07267` | `0.06423` | `-0.00553` |
| `6.0` | `0.05017` | `0.16697` | `0.12964` | `0.11462` | `0.10548` | `0.03572` |
| `7.0` | `0.08550` | `0.22837` | `0.18268` | `0.16412` | `0.15070` | `0.08095` |
| `8.0` | `0.12519` | `0.29931` | `0.23577` | `0.21476` | `0.20134` | `0.13158` |
| `9.0` | `0.16792` | `0.36929` | `0.29296` | `0.26890` | `0.25494` | `0.18518` |
| `10.0` | `0.21286` | `0.44423` | `0.35240` | `0.33756` | `0.31780` | `0.24805` |

---

## 5. Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic11_moments_runner.cpp -o /tmp/topic11_moments_runner
/tmp/topic11_moments_runner > data/topic11_moments_raw.csv
python3 scripts/topic11_diffusion_and_large_deviations.py
```

## 6. References
- J. C. Lagarias & A. Weiss (1992), *"The $3x+1$ Problem: Two Stochastic Models"*, *Ann. Appl. Probab.* 2(1), 229–261. <https://projecteuclid.org/journals/annals-of-applied-probability/volume-2/issue-1/The-3x--1-Problem-Two-Stochastic-Models/10.1214/aoap/1177005779.full>
- R. Terras (1976), *"A stopping time problem on the positive integers"*, *Acta Arithmetica* 30(3), 241–252. <https://eudml.org/doc/205476>

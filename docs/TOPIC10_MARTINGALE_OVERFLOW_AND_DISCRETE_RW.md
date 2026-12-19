# Martingale Scaling of `uint64_t` Overflows ($\theta^* = 1$) & Odd-Integer Floor Discrete Random Walk

> **Status:** `research notes, not peer reviewed`  
> **Reproducibility:** Every number and the vector figure [`data/martingale_overflow_scaling.svg`](../data/martingale_overflow_scaling.svg) are regenerated deterministically by:
> ```bash
> python3 scripts/topic10_martingale_overflow_and_discrete_rw.py
> ```
> **Scope:** Tests the exact Cramér–Lundberg martingale exponent $\theta^* = 1$ against all **1,417** observed `uint64_t` overflows across 22 disjoint exact 128-bit shells (`1M → 500B`), and resolves the Topic 7 `eps/K` and `mu_step` discrepancy between i.i.d. random walks and real Collatz trajectories. Nothing here proves the Collatz conjecture.

---

## 1. Exact Martingale Identity & Cramér–Lundberg Scaling of `uint64_t` Overflows

For the odd-to-odd Syracuse random walk $S_k = \sum_{j=1}^k X_j$ with i.i.d. increments $X_j = \ln 3 - V_j\ln 2$, $V_j \sim \operatorname{Geom}(1/2)$ on $\{1, 2, \dots\}$, the moment generating function is:

$$\phi(\theta) = \mathbb{E}\!\left[e^{\theta X_j}\right] = \sum_{v=1}^{\infty} 2^{-v}\,3^{\theta}\,2^{-\theta v} = \frac{3^{\theta}}{2^{\theta+1} - 1}.$$

Evaluating at $\theta = 1$ gives:

$$\phi(1) = \frac{3^1}{2^{1+1} - 1} = \frac{3}{3} = 1 \quad \text{identically!}$$

Therefore $M_k = e^{S_k} = \prod_{j=1}^k \frac{3}{2^{V_j}}$ is an **exact nonnegative martingale** with Cramér–Lundberg exponent $\theta^* = 1$. By Doob's maximal inequality and Cramér–Lundberg excursion theory, for a high fixed barrier $B = 2^{64} - 1 \approx 1.8447 \times 10^{19}$ (the `UINT64_MAX` threshold checked in [`FastSyracuseEngine.hpp`](../src/collatz/FastSyracuseEngine.hpp)):

$$P\!\left(\max_k n_k > B \;\Big|\; n_0 = n\right) \;\sim\; C_{\text{CL}} \cdot \left(\frac{n}{B}\right)^{\theta^*} = C_{\text{CL}} \cdot \frac{n}{2^{64}}, \qquad 0 < C_{\text{CL}} \le 1.$$

### Exact Poisson MLE Test Across Disjoint Shells (`1M → 500B`, 1,417 Overflows)

Fitting exact Poisson shell counts $Y_i \sim \operatorname{Poisson}\!\bigl(C \int_{a_i}^{b_i} \frac{1}{2}(t/B)^\theta\,dt\bigr)$:

| Regime | Shells | Observed Overflows | Poisson MLE $\hat{\theta}$ | Profile-Likelihood 95% CI | Includes $\theta^* = 1$? | LRT $p$-value ($H_0: \theta = 1$) | $C_{\text{CL}}$ ($\theta = 1$) |
|---|---:|---:|---:|---|---|---:|---:|
| **All 22 shells (`1M → 500B`)** | 22 | 1,417 | `1.20136` | `[1.08786, 1.31897]` | **No** *(low-$N$ onset deficit)* | `0.0004` | `0.41822` |
| **Asymptotic (`N ≥ 100B`)** | **9** | **1,381** | **`1.12300`** | **`[0.97726, 1.27147]`** | **Yes ✓** | **`0.0987`** | **`0.42458`** |

- **Honest interpretation:** Across all 22 shells, pure $\theta^* = 1$ is rejected (`p = 0.0004`) specifically because the onset shell `(20B, 50B]` has a sharp low-$N$ deficit (`2` observed vs. `11.90` expected, $C_{\text{eff}} = 0.070$). Once past onset (`N ≥ 100B`, 9 disjoint shells, 1,381 overflows), $C_{\text{eff}}$ stabilizes in `[0.371, 0.463]` and the profile-likelihood 95% CI `[0.977, 1.271]` **includes $\theta^* = 1$** (`p = 0.0987`, strict Doob upper bound $C_{\text{CL}} \le 1.0$ satisfied).
- **Pre-registered overflow forecasts under $\theta^* = 1$ ($C_{\text{CL}} = 0.4182$):**
  - Cumulative through **`1T`**: $\approx \mathbf{5{,}668}$ `uint64_t` overflows (`+4,251` in `(500B, 1T]`).
  - Cumulative through **`2T`**: $\approx \mathbf{22{,}672}$ `uint64_t` overflows (`+21,255` in `(500B, 2T]`).

![Martingale Scaling of uint64 Overflows (1,417 Exact Events, 20B to 500B)](../data/martingale_overflow_scaling.svg)

---

## 2. Odd-Integer Floor Discrete RW & Why Real $\mu_{\text{step}}$ Exceeds $\ln(3/4)$

Enforcing the exact odd-integer floor $n_j \ge 3$ (absorbing at $n \le 1$, 40,000 trials per shell midpoint, `seed=20261219`):

| Shell | IntRW $\mu_{\text{traj}}$ | Real $\mu_{\text{traj}}$ | Diff | IntRW $\langle\varepsilon/K\rangle$ | Real $\langle\varepsilon/K\rangle$ | IntRW $\mu_{\text{step}}$ | Real $\mu_{\text{step}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(1M, 10M]` | `-0.353714` | `-0.355640` | `+0.001926` | `0.006950` | `0.003341` | `-0.287386` | `-0.283235` |
| `(500M, 1B]` | `-0.336666` | `-0.335938` | `-0.000728` | `0.005350` | `0.002419` | `-0.287659` | `-0.284311` |
| `(50B, 100B]` | `-0.328023` | `-0.325907` | `-0.002116` | `0.004420` | `0.001933` | `-0.288000` | `-0.284923` |
| `(470B, 500B]` | `-0.324292` | `-0.322893` | `-0.001399` | `0.004127` | `0.001783` | `-0.287477` | `-0.285147` |

### Algebraic Explanation of the `mu_step` Split (`-0.2877` vs. `-0.2850`)

1. Enforcing $n_j \ge 3$ cuts the RW $\langle\varepsilon/K\rangle$ error in **half** at `(50B, 100B]` (from `0.008103` in Topic 7's continuous RW down to `0.004420`, vs. real `0.001933`).
2. Why does `IntRW mu_step` stay identically at $\ln(3/4) = -0.287682$, whereas real Collatz `mu_step` approaches $\ln(3/4)$ **from above** with exact empirical slope `c1 = +0.068846 / ln n` (`Model E`, $R^2 = 0.9955$)?
   - In the i.i.d. RW, the final step overshoots below $1$ by $R > 0$, so $S_\tau = -\ln n - R$ cancels the renewal intercept $\rho$ in $\mathbb{E}[\tau] = (\ln n + \rho)/|m|$, forcing $\mu_{\text{step}}^{\text{RW}} = \ln(3/4)$ identically.
   - In **real Collatz**, every convergent trajectory lands on $n_K = 1$ with **zero overshoot** ($R \equiv 0$), so $K\ln 3 - V\ln 2 = -\ln n - \varepsilon(n)$, while $\mathbb{E}[K] = 3.47582\ln n + 1.3847$ (Topic 9) retains a positive intercept $c_0 = 1.3847 / 3.47606 = +0.3984$. Dividing gives the zero-free-parameter prediction:
     $$\mu_{\text{step}}^{\text{real}}(n) = -\frac{\ln n + \bar{\varepsilon}}{(\ln n + c_0)/|m|} \approx \ln\!\left(\frac{3}{4}\right) + \frac{|m|(c_0 - \bar{\varepsilon})}{\ln n} \approx \ln\!\left(\frac{3}{4}\right) + \frac{+0.0657}{\ln n},$$
     matching our empirical 22-shell slope **`+0.0688 / ln n`** within **4.5%**.

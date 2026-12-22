# Topic 16: Williams 3D Bessel-Bridge Entropic Repulsion, Terminal-Funnel Variance Collapse, and Crandall Phase-Transition Universality ($a \in \{3, 5, 7, 9\}$)

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic16_bessel_and_crandall_runner.cpp`](../scripts/topic16_bessel_and_crandall_runner.cpp) and [`scripts/topic16_analysis_and_plots.py`](../scripts/topic16_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture or any Crandall $an+1$ conjecture.** All measurements cover finite ranges ($N \le 10^{17}$ for $3n+1$; $N \le 10^8$ for $7n+1$ and $9n+1$) using deterministic SplitMix64 sampling (`300k–500k` odd integers per scale), and finite-size discrepancies are reported verbatim alongside passing tests.

---

## 1. Main Findings

1. **Williams 3D Bessel-Bridge Entropic Repulsion in Bulk-Stopped Collatz Orbits ($M = 10^6$):**
   - A Syracuse trajectory conditioned to stay above a threshold $M$ until first passage at step $K$ behaves like a drifted random walk conditioned on positivity before hitting $0$. By Williams's path decomposition theorem (1974, <https://doi.org/10.1112/plms/s3-28.4.738>), time-reversing a drifted Brownian motion conditioned to hit $0$ from height $x = \ln(n/M)$ produces a **3D Bessel bridge** $\mathrm{BES}(3)$, whose radial repulsion pushes the midpoint above the straight chord by the universal asymptotic constant:
     $$\mathbb{E}[B_n(t)] \longrightarrow D_{\text{bridge}}\, t = \frac{2(\ln 2)^2}{|\ln(3/4)|}\, t = 3.340167\, t \text{ nats}, \qquad \mathbb{E}[Z_n(t)] = \frac{\mathbb{E}[B_n(t)]}{\sqrt{D_{\text{bridge}}\, x}} \sim t\sqrt{\frac{D_{\text{bridge}}}{x}}.$$
   - Measured across `300,000` uniform odd integers at $10^{16}$ stopped at $M = 10^6$ ($\bar{x} = 23.4122$, $\mathbb{E}[-y_K] = 0.9907$ nats), the true-chord bridge profile matches both the `100,000`-draw exact 3D Bessel bridge MC and the linear repulsion ramp over $t \in [0.05, 0.65]$ — hitting **`+1.6694` nats at $t = 0.50$ vs. $D_{\text{bridge}}/2 = 1.6701$ nats (`0.04%` error)** (`mean_Z = +0.1888` vs. `BES3 = +0.1884`, `ramp = +0.1889`).
   - Near $t = 0.85\text{–}0.95$, bulk Collatz sits slightly above the fixed-$K$ no-overshoot `BES3` MC (`+0.3026` vs. `+0.2731` at $t = 0.90$; max absolute gap across $t \in [0.05, 0.95]$ is `0.05026`), reflecting Inverse-Gaussian randomness in $K$ and discrete downward overshoot ($\mathbb{E}[-y_K] = 0.991$ nats).
   - *Honest extrapolation result:* Over the five bulk-stopped scales `1e10..1e17` ($\bar{x} \in [9.60, 25.71]$), simple linear $1/\sqrt{x}$ OLS extrapolations for all six path functionals (`sup_m`, `ks_m`, `arg_m`, `occ_m`, `area_v`, `var_Z(0.50)`) **miss** their asymptotic Brownian-bridge limits (all 6 labeled `OUT` below) because the finite-$x$ entropic repulsion and overshoot curvature have not yet entered the pure $O(1/\sqrt{x})$ regime at $x \le 25.7$.

2. **Terminal-Funnel Spike & `1.99×` Variance Collapse in Full Trajectories ($M = 1$):**
   - Comparing bulk-stopped ($M = 10^6$) and full-trajectory ($M = 1$) bridges at $10^{16}$ reveals a sharp spike in the full-trajectory mean at $t = 0.90$ (**`+0.34786`** vs. bulk **`+0.30262`**) paired with a **`1.99×` variance collapse** (`0.04084` vs. `0.08138`).
   - Tracking the exact arithmetic nodes $r = 1 \dots 12$ steps before `1` across `300,000` uniform odd integers at $10^{16}$ ($K \ge 25$) exposes the cause: **`93.82%`** pass through `5` ($r = 1$, top-3 share `99.94%`), **`44.59%`** pass through `11` ($r = 4$, chain `11 → 17 → 13 → 5 → 1`), and **`39.23%`** pass through the single integer `911` ($r = 12$) along the exact final 13-node tail of `27`:
     `911 → 1367 → 2051 → 3077 → 577 → 433 → 325 → 61 → 23 → 35 → 53 → 5 → 1`.

3. **Crandall Supercritical Phase-Transition Universality Across $a \in \{3, 5, 7, 9\}$:**
   - For the generalized Syracuse map $S_a(n) = (an+1)/2^{v_2(an+1)}$ (Crandall 1978, <https://scispace.com/pdf/on-the-3x-1-problem-5cygpgqcjg.pdf>; Kontorovich & Lagarias 2010, <https://arxiv.org/pdf/0910.1944>), the MGF $\phi_a(\theta) = a^\theta/(2^{\theta+1}-1)$ equals $1$ at the unique non-trivial martingale root $\theta^*(a)$ solving $a^{\theta^*} = 2^{\theta^*+1} - 1$, passing through the critical drift point $a_c = 4$ ($\theta^*(4) = 0$):
     $$\theta^*(3) = +1.000000, \qquad \theta^*(5) = -0.349081, \qquad \theta^*(7) = -0.626499, \qquad \theta^*(9) = -0.741892.$$
   - Exact Poisson MLEs across 5 decades (`1e4..1e8`, `1,555,000` odds per map, `0` timeouts, escape barrier $2^{105}$) confirm $\theta^*(7)$ on **all 6 tests** (`hit_le1000` on `1e5..1e8`: `3,597` events, **$\hat\theta = -0.62284$, 95% CI `[-0.64269, -0.60312]`, `p = 0.7172`**; `hit_1` on `1e5..1e8`: `27` events, `p = 0.8254`).
   - For **$9n+1$**, `1e4..1e8` (`hit_le1000`: `p = 0.0727`, `hit_le100`: `p = 0.3318`) and `1e5..1e8` `hit_le100` (`176` events, `p = 0.1932`) include $\theta^*(9) = -0.741892$, whereas `1e5..1e8` `hit_le1000` (`994` events, only `13` at `1e8`) yields **$\hat\theta = -0.78875$, 95% CI `[-0.82966, -0.74832]`, `LRT = 5.1703`, `p = 0.0230` (marginally OUT)** — reported transparently without cherry-picking.

---

## 2. Figure & Summary Tables

![Williams 3D Bessel bridge and Crandall phase transition](../data/bessel3_bridge_and_crandall.svg)

### Selected Normalized Bridge Profile at $10^{16}$ (`300,000` Uniform Odds)

| $t = j/K$ | `BES(3)` Mean $Z$ | Bulk `M=10⁶` Mean $Z$ | Ramp $t\sqrt{D/x}$ | Bulk `M=10⁶` $\mathbb{E}[B]$ (nats) | $D_{\text{bridge}}\, t$ | Bulk Var $Z$ | Full `M=1` Mean $Z$ | Full `M=1` Var $Z$ | $t(1-t)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.10` | `+0.0365` | `+0.0373` | `+0.0378` | `+0.3295` | `0.3340` | `0.0853` | `+0.0259` | `0.0854` | `0.0900` |
| `0.25` | `+0.0933` | `+0.0946` | `+0.0944` | `+0.8361` | `0.8350` | `0.1751` | `+0.0656` | `0.1746` | `0.1875` |
| `0.50` | `+0.1884` | **`+0.1888`** | `+0.1889` | **`+1.6694`** | `1.6701` | `0.2244` | `+0.1276` | `0.2272` | `0.2500` |
| `0.75` | `+0.2714` | `+0.2764` | `+0.2833` | `+2.4444` | `2.5051` | `0.1587` | `+0.1718` | `0.1831` | `0.1875` |
| `0.90` | `+0.2731` | `+0.3026` | `+0.3399` | `+2.6760` | `3.0061` | **`0.0814`** | **`+0.3479`** | **`0.0408`** | `0.0900` |
| `0.95` | `+0.2364` | `+0.2867` | `+0.3588` | `+2.5350` | `3.1732` | `0.0524` | `+0.3087` | `0.0344` | `0.0475` |

### Bulk-Stopped ($M = 10^6$) Path Functionals & $1/\sqrt{x}$ OLS Extrapolations (`df = 3`, $t_{0.975,3} = 3.1824$)

| Functional | `1e10` ($\bar{x}=9.60$) | `1e16` ($\bar{x}=23.41$) | `1e17` ($\bar{x}=25.71$) | Extrapolated $a$ | 95% $t$-CI | Brownian Bridge | Outcome |
|---|---:|---:|---:|---:|---|---:|---|
| $\mathbb{E}[\sup Z]$ | `0.7935` | `0.7402` | `0.7363` | `0.64625` | `[0.63397, 0.65853]` | `0.62666` | `OUT` |
| $\mathbb{E}[\sup |Z|]$ | `0.8430` | `0.8316` | `0.8322` | `0.81345` | `[0.80543, 0.82147]` | `0.86873` | `OUT` |
| $\mathbb{E}[\arg\max Z]$ | `0.6665` | `0.6429` | `0.6394` | `0.59922` | `[0.58267, 0.61577]` | `0.50000` | `OUT` |
| $\mathbb{E}[L^+]$ | `0.7495` | `0.6849` | `0.6793` | `0.56975` | `[0.55316, 0.58634]` | `0.50000` | `OUT` |
| $\operatorname{Var}(A)$ | `0.0711` | `0.0729` | `0.0738` | `0.07726` | `[0.07259, 0.08193]` | `0.08333` | `OUT` |
| $\operatorname{Var}(Z(0.50))$ | `0.2048` | `0.2244` | `0.2267` | `0.26038` | `[0.25281, 0.26795]` | `0.25000` | `OUT` |

### Arithmetic Terminal Funnel ($10^{16}$, `300,000` Uniform Odds with $K \ge 25$)

| Steps Before `1` ($r$) | $\mathbb{E}[\ln S^{K-r}]$ | Excess vs. $r|\ln(3/4)|$ | Unique Nodes | Top-1 Node | Top-1 Share | Top-3 Share |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1.8400` | `+1.5523` | `7` | `5` | **`93.82%`** | **`99.94%`** |
| `2` | `3.4159` | `+2.8405` | `27` | `13` | `47.68%` | `96.74%` |
| `3` | `3.5016` | `+2.6385` | `66` | `17` | `46.14%` | `93.01%` |
| `4` | `3.2933` | `+2.1425` | `156` | `11` | `44.59%` | `89.63%` |
| `5` | `4.0260` | `+2.5876` | `315` | `61` | `41.14%` | `84.17%` |
| `6` | `5.1750` | `+3.4489` | `566` | `325` | `40.82%` | `76.35%` |
| `8` | `6.3348` | `+4.0333` | `1,485` | `577` | `40.54%` | `64.07%` |
| `10` | `7.5958` | `+4.7190` | `3,199` | `2051` | `39.29%` | `51.93%` |
| `12` | `7.7765` | `+4.3243` | `5,945` | **`911`** | **`39.23%`** | `47.88%` |

### Unified 4-Map Crandall Phase-Transition Table ($a \in \{3, 5, 7, 9\}$)

| Map $an+1$ | Exact $\theta^*(a)$ | Source & Observable | Events | MLE $\hat\theta$ | 95% Profile-Likelihood CI | $p$-value | Status |
|---|---:|---|---:|---:|---|---:|---|
| `3n+1` | `+1.000000` | Topic 15 odd peak ($R \ge 20$, $10^{15}$) | `205,635` | `+0.99987` | `[+0.99542, +1.00433]` | `0.9540` | **IN ✓** |
| `5n+1` | `-0.349081` | Topic 13 $\min n_k \le 100$ (`1e4..1e9`) | `10,780` | `-0.34803` | `[-0.35531, -0.34077]` | `0.7764` | **IN ✓** |
| `7n+1` | `-0.626499` | Topic 16 $\min n_k \le 1000$ (`1e5..1e8`) | `3,597` | `-0.62284` | `[-0.64269, -0.60312]` | `0.7172` | **IN ✓** |
| `9n+1` | `-0.741892` | Topic 16 $\min n_k \le 1000$ (`1e5..1e8`) | `994` | `-0.78875` | `[-0.82966, -0.74832]` | `0.0230` | `OUT` (marginal)* |

\* *All other `9n+1` tests include $\theta^*(9) = -0.741892$: `1e4..1e8` `hit_le1000` (`1,170` events, `p = 0.0727`), `1e4..1e8` `hit_le100` (`207` events, `p = 0.3318`), and `1e5..1e8` `hit_le100` (`176` events, `p = 0.1932`). All 6 `7n+1` tests include $\theta^*(7) = -0.626499$ (`p = 0.1904` to `0.8254`).*

---

## 3. Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic16_bessel_and_crandall_runner.cpp -o /tmp/topic16_runner
/tmp/topic16_runner > data/topic16_bessel_crandall_raw.csv
python3 scripts/topic16_analysis_and_plots.py
```

## 4. References
- D. Williams (1974), *"Path Decomposition and Continuity of Local Time for One-Dimensional Diffusions, I"*, *Proc. London Math. Soc.* (3) 28(4), 738–768. <https://doi.org/10.1112/plms/s3-28.4.738>
- R. E. Crandall (1978), *"On the '$3x+1$' problem"*, *Mathematics of Computation* 32(144), 1281–1292. <https://scispace.com/pdf/on-the-3x-1-problem-5cygpgqcjg.pdf>
- A. V. Kontorovich & J. C. Lagarias (2010), *"Stochastic models for the $3x+1$ and $5x+1$ problems"*, in *The Ultimate Challenge: The $3x+1$ Problem*, AMS, pp. 131–188. <https://arxiv.org/pdf/0910.1944>
- D. Leen (2026), *"Brownian motion in Collatz orbits"*, Zenodo preprint. <https://zenodo.org/records/23269488/files/collatz-brownian-motion.pdf>

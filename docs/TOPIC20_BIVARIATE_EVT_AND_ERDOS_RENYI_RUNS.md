# Topic 20: Bivariate $(K, S)$ Correlation-Deficit Law, Dual Extreme-Value Universality (Gumbel vs. Fréchet), and Erdős–Rényi Valuation Runs

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic20_bivariate_evt_runs_runner.cpp`](../scripts/topic20_bivariate_evt_runs_runner.cpp) and [`scripts/topic20_analysis_and_plots.py`](../scripts/topic20_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** All measurements cover finite tight-shell samples (`300,000` odds per scale across $10^8 \dots 10^{16}$ for bivariate/run statistics; `5,000` disjoint blocks $\times$ `200` = `1,000,000` bulk orbits at $10^{16}$ for EVT block maxima).

---

## 1. Main Findings

1. **Exact Bivariate $(K, S)$ Covariance & `602×` Separation of Renewal Overshoot (`BULK`) vs. $+1$-Perturbation (`FULL`):**
   - From the exact boundary identity $S\ln 2 - K\ln 3 = x + R$, where $R = Y_{\text{over}}$ (renewal overshoot) in `BULK` ($M = 10^6$) and $R = \epsilon_{\text{sum}} = \sum_{j=1}^K \ln(1 + \frac{1}{3n_{j-1}})$ in `FULL` ($M = 1$), expanding $\operatorname{Corr}(K, S)$ yields the exact $1/x$ correlation-deficit law:
     $$\frac{\operatorname{Var}(S)}{\operatorname{Var}(K)} \longrightarrow (\log_2 3)^2 = 2.512106, \qquad 1 - \operatorname{Corr}(K, S) \sim \frac{\operatorname{Var}(R \mid K)}{2(\ln 3)^2 \operatorname{Var}(K)}.$$
   - At $N = 10^{16}$ (`300,000` tight-shell odds in $[0.99, 1.00]\times 10^{16}$):
     - **`BULK` ($M = 10^6$):** $\operatorname{Var}(Y_{\text{over}}) = 0.9872\text{ nats}^2$ ($\approx 1.00\text{ nat}^2$ across all 5 scales, uncorrelated with $K$: $\operatorname{Corr}(K, Y_{\text{over}}) = -0.00054$), giving **`1 - Corr(K, S) = 0.00042769`** vs. predicted **`0.00042796`** (**`0.062%` error**).
     - **`FULL` ($M = 1$):** Eliminating the downward overshoot ($n_K = 1$ identically) drops `1 - Corr(K, S)` by **`602×`** to **`0.00000071`** vs. predicted **`0.00000071`** (**`0.154%` error**), isolating the tiny cumulative $+1$-perturbation variance $\operatorname{Var}(\epsilon_{\text{sum}}) = 0.00253\text{ nats}^2$ (positively correlated with $K$: $\operatorname{Corr}(K, \epsilon_{\text{sum}}) \approx +0.10\text{–}0.15$).

2. **Simultaneous Dual Fisher–Tippett–Gnedenko Extreme-Value Universality (`5,000 × 200 = 1,000,000` Orbits at $10^{16}$):**
   - Computing block maxima $M_K = \max_{1\le i\le 200} K_i$ and $M_R = \max_{1\le i\le 200} (\text{peak}_i/n_{0i})$ across `5,000` disjoint blocks confirms **two distinct EVT universality classes simultaneously** on the same trajectories:
     - **Stopping-time maxima $M_K \to$ Gumbel ($\xi = 0$):** Exact GEV profile-likelihood MLE gives **$\hat\xi_K = -0.00452$** (`95% CI [-0.02247, +0.01410]`, `LRT(ξ=0) = 0.2326`, **`p = 0.6296` PASS ✓**), with skewness `1.1677` (Gumbel `1.1395`) and excess kurtosis `2.5032` (Gumbel `2.4000`).
     - **Peak-ratio maxima $M_R \to$ Fréchet ($\xi_R = 1 \iff \ln M_R \sim \mathrm{Gumbel}(\xi = 0, \sigma = 1)$):** Exact GEV MLE on $\ln M_R$ gives **$\hat\xi = -0.00550$** (`95% CI [-0.02410, +0.01388]`, **`p = 0.5726` PASS ✓**), exact Gumbel scale test yields **$\hat\sigma = 0.99029$** (`95% CI [0.96926, 1.01202]`, `LRT(σ=1) = 0.7804`, **`p = 0.3770` PASS ✓**), variance `1.5947` (vs. $\pi^2/6 = 1.6449$), and implied Zipf prefactor $e^{\hat\mu}/200 = \mathbf{0.8392}$ (matching Topic 15's `0.8225` within `2.0%`).

3. **Erdős–Rényi Valuation Runs & First-Passage Overshoot Asymmetry (`10⁸ → 10¹⁶`):**
   - For $K$ i.i.d. $\mathrm{Geom}(1/2)$ valuations ($V \ge 1$), $\mathbb{E}[V_{\max} - \log_2 K] = \frac{\gamma_{\text{EM}}}{\ln 2} + \frac{1}{2} = +1.33275$ while Gordon–Schilling–Waterman (1986) gives $\mathbb{E}[L_{\text{rise}} - \log_2 K] = \mathbb{E}[L_{\text{fall}} - \log_2 K] = \frac{\gamma_{\text{EM}}}{\ln 2} - \frac{3}{2} = -0.66725$, so exact i.i.d. symmetry requires $\mathbb{E}[V_{\max} - L_{\text{rise}}] = +2.00000$ and $\mathbb{E}[L_{\text{rise}} - L_{\text{fall}}] = 0$.
   - In `BULK` ($M = 10^6$) orbits, **excluding the final stopping step $v_K$** (`V_max_interior`) immediately restores the exact `+2.0000` symmetry at $10^{16}$: **`V_max_interior - L_rise = +2.0157`** (`0.78%` error, `V_max_interior - log2 K = +1.2956` vs. `+1.3328`), whereas **including $v_K$** adds a **`+0.277`-bit** overshoot boost at $10^{16}$ (`+1.041` bits at $10^8$), proving that the finite-size `V_max` excess is generated directly by first-passage downward overshoot at step $K$. Meanwhile `L_rise - L_fall` shrinks steadily toward `0` (`-0.1607` at $10^8 \to$ **`-0.0987`** at $10^{16}$).

---

## 2. Figure & Summary Tables

![Topic 20 bivariate correlation deficit, dual EVT Gumbel vs Frechet, and Erdos-Renyi runs](../data/bivariate_evt_erdos_renyi.svg)

### Pillar 1: Bivariate $(K, S)$ Covariance & $1 - \operatorname{Corr}(K, S)$ (`300,000` Tight-Shell Odds/Scale)

| Scale $N$ | Mode | $x = \ln(N/M)$ | $\operatorname{Var}(S)/\operatorname{Var}(K)$ | $\operatorname{Var}(R)$ | $\operatorname{Corr}(K, R)$ | $1 - \operatorname{Corr}(K, S)$ | Predicted | Rel. Error |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `10⁸` | `BULK` | `4.600` | `2.525821` | `0.99591` | `+0.01198` | `0.00196726` | `0.00197597` | `0.443%` |
| `10⁸` | `FULL` | `18.416` | `2.513238` | `0.00265` | `+0.12306` | `0.00000155` | `0.00000158` | `2.094%` |
| `10¹²` | `BULK` | `13.810` | `2.515767` | `1.00093` | `+0.00051` | `0.00070890` | `0.00070967` | `0.108%` |
| `10¹²` | `FULL` | `27.626` | `2.513018` | `0.00295` | `+0.11781` | `0.00000118` | `0.00000116` | `1.904%` |
| **`10¹⁶`** | **`BULK`** | `23.021` | `2.514177` | **`0.98721`** | **`-0.00054`** | **`0.00042769`** | **`0.00042796`** | **`0.062%`** |
| **`10¹⁶`** | **`FULL`** | `36.836` | `2.512716` | **`0.00253`** | `+0.09961` | **`0.00000071`** | **`0.00000071`** | **`0.154%`** |

### Pillar 2: Dual EVT Block Maxima (`5,000` Blocks $\times$ `200` = `1,000,000` Bulk Orbits at $10^{16}$)

| Observable | Domain Theory | GEV $\hat\xi$ | 95% Profile CI | $p(\xi = 0)$ | Scale / Moments | Status |
|---|---|---:|---|---:|---|---|
| Stopping-Time Max $M_K$ | Gumbel ($\xi = 0$) | `-0.00452` | `[-0.02247, +0.01410]` | **`0.6296`** | Skew `1.168`, ExKurt `2.503` | **PASS ✓** |
| Log Peak-Ratio Max $\ln M_R$ | Fréchet $\xi_R=1 \Leftrightarrow$ Gumbel($\sigma=1$) | `-0.00550` | `[-0.02410, +0.01388]` | **`0.5726`** | $\hat\sigma = 0.9903$ (`p = 0.3770`), Var `1.595` | **PASS ✓** |

### Pillar 3: Erdős–Rényi Runs & Final-Step Overshoot Separation (`BULK` $M = 10^6$)

| Scale $N$ | $\mathbb{E}[\log_2 K]$ | $V_{\max} - \log_2 K$ | $V_{\text{int}} - \log_2 K$ | $L_{\text{rise}} - \log_2 K$ | $L_{\text{fall}} - \log_2 K$ | $V_{\max} - L_{\text{rise}}$ | $V_{\text{int}} - L_{\text{rise}}$ | $L_{\text{rise}} - L_{\text{fall}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10⁸` | `3.8909` | `+2.0599` | `+1.0193` | `-0.6550` | `-0.4944` | `+2.7149` | `+1.6744` | `-0.1607` |
| `10¹²` | `5.5306` | `+1.6917` | `+1.2715` | `-0.7237` | `-0.6062` | `+2.4155` | `+1.9952` | `-0.1176` |
| **`10¹⁶`** | `6.2861` | `+1.5727` | **`+1.2956`** | `-0.7201` | `-0.6214` | `+2.2927` | **`+2.0157`** | **`-0.0987`** |
| **Exact i.i.d.** | — | `+1.3328` | `+1.3328` | `-0.6673` | `-0.6673` | `+2.0000` | **`+2.0000`** | **`0.0000`** |

---

## 3. Reproduction

Tested on Intel Xeon @ 2.30 GHz (2 cores / 2 threads, 7.8 GiB RAM), Ubuntu 24.04, `g++ 13.3.0` (`-O3 -march=native -Wall -Wextra -Wpedantic`, zero warnings; `1.30 s` wall time) and Python 3.12 (stdlib only):

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic20_bivariate_evt_runs_runner.cpp -o /tmp/topic20_runner
/tmp/topic20_runner > data/topic20_bivariate_evt_runs_raw.csv
python3 scripts/topic20_analysis_and_plots.py
```

## 4. References

- B. V. Gnedenko (1943), *"Sur la distribution limite du terme maximum d'une série aléatoire"*, *Annals of Mathematics* 44(3), 423–453. <https://www.semanticscholar.org/paper/Sur-La-Distribution-Limite-Du-Terme-Maximum-D%27Une-Gnedenko/086359333f18f422fe9b5a5e86914c2faa1fed4f>
- L. Gordon, M. F. Schilling & M. S. Waterman (1986), *"An extreme value theory for long head runs"*, *Probability Theory and Related Fields* 72(2), 279–287. <https://blog.thegrandlocus.com/static/misc/Gordon_Schilling_Waterman_1986.pdf>
- M. F. Schilling (1990), *"The Longest Run of Heads"*, *The College Mathematics Journal* 21(3), 196–207. <http://www.csun.edu/~hcmth031/tlroh.pdf>

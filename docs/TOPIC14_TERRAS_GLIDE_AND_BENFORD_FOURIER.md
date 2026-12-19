# Topic 14: Exact Terras–Everett Glide Distribution & Multi-Base Benford Fourier-Mode Contraction

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic14_glide_and_benford_runner.cpp`](../scripts/topic14_glide_and_benford_runner.cpp) and [`scripts/topic14_analysis_and_plots.py`](../scripts/topic14_analysis_and_plots.py).*

---

## 1. Main Findings

1. **Exact Terras–Everett Glide (First-Descent) Distribution $\tau(n) = \min\{k \ge 1 : S^k(n) < n\}$:**
   - Under the Syracuse odd-step map, $\tau(n)$ is governed by the exact discrete first-passage event $W_k = \sum_{j=1}^k V_j > k \log_2 3$ ($V_j \sim \mathrm{Geom}(1/2)$), which we solve to machine precision via dynamic programming for $k = 1 \dots 400$ (giving exact finite, scale-invariant moments $\mathbb{E}[\tau] = 3.492652$, $\operatorname{Var}(\tau) = 28.5248$, and the non-monotonic sawtooth $P(4) = 3/64 = 0.046875 < P(5) = 7/128 = 0.054688$).
   - Its asymptotic exponential decay rate is the exact Cramér infimum of the Syracuse MGF:
     $$\rho_{\text{glide}} = \inf_{\theta \ge 0} \frac{3^\theta}{2^{\theta+1}-1} = 0.94650458 \qquad \left(\theta_{\min} = \log_2\!\left(\frac{\ln 3}{\ln(3/2)}\right) - 1 = 0.438033\right).$$
   - Tested across `6,000,000` exact 128-bit trajectories (`2M` uniform odds each at $10^6, 10^{10}, 10^{15}$), the empirical glide distribution converges monotonically to the exact DP law: at $10^{15}$, **`TV = 0.000905`**, $\mathbb{E}[\tau] = 3.4892$ (`-0.10%`), and $\operatorname{Var}(\tau) = 28.50$ (`-0.09%`).
   - *Finite-$k$ prefactor note:* On $k \in [25, 75]$, the empirical log-survival slope is `0.9233` rather than `0.9465` because the ballot-theorem first-passage prefactor $k^{-3/2}$ shifts the local decay rate by $\exp(-3/(2k)) \approx 0.967$ at $k \approx 45$ ($0.9465 \times 0.967 = 0.9155$).

2. **Exact Multi-Base Benford 1st Fourier-Mode Contraction Law $\lambda_1(B)$:**
   - For any base $B \ge 3$, the 1st Fourier mode $F_1^{(B)}(k) = \left|\frac{1}{N}\sum_i e^{2\pi i \log_B S^k(n_i)}\right|$ of Syracuse mantissas contracts at every odd step by the exact closed-form eigenvalue:
     $$\lambda_1(B) = \left|\mathbb{E}\!\left[e^{2\pi i (\ln 3 - V\ln 2)/\ln B}\right]\right| = \left|2 e^{2\pi i \log_B 2} - 1\right|^{-1}.$$
   - This predicts a strict spectral hierarchy across bases — **including power-of-2 bases** (`4, 8, 16`), which still mix exponentially fast to Benford's Law via the irrational $\log_B 3$ rotation:
     $$\lambda_1(4) = \tfrac{1}{3} = 0.3333 < \lambda_1(3) = 0.3599 < \lambda_1(8) = \tfrac{1}{\sqrt{7}} = 0.3780 < \lambda_1(10) = 0.3997 < \lambda_1(16) = \tfrac{1}{\sqrt{5}} = 0.4472.$$
   - Measured on `500,000` uniform odd integers at $10^{15}$ across steps $k = 0 \dots 5$, **all five bases match $\lambda_1(B)$ to within `0.06%–1.57%`** (`+0.06%` for Base 4, `-0.40%` for Base 16, `-0.72%` for Base 10), and `41.14M` steady-state bulk steps ($k \ge 13, n_j > 10^4$) confirm Benford's Law across all five bases (Base 3 `TV = 0.00062`, Base 4 `TV = 0.00321`; Base 10 `TV = 0.01174` reflects the sharp lower cutoff at $n_j > 10^4$, which starts with base-10 digit `1`).

---

## 2. Figure & Summary Tables

![Terras-Everett glide tail and multi-base Benford Fourier contraction](../data/glide_and_benford_fourier.svg)

### Terras–Everett Glide Moments ($10^6 \to 10^{15}$, `2M` Uniform Odds per Scale)

| Scale | `TV(emp, DP)` | $\mathbb{E}[\tau]$ (DP `3.4927`) | $\operatorname{Var}(\tau)$ (DP `28.52`) | Local Tail $\hat\rho$ ($k \in [25, 75]$) | $\max \tau$ |
|---|---:|---:|---:|---:|---:|
| `1e6` | `0.001423` | `3.4793` | `27.73` | `0.9193` | `141` |
| `1e10` | `0.001098` | `3.4871` | `28.26` | `0.9218` | `204` |
| `1e15` | **`0.000905`** | **`3.4892`** | **`28.50`** | `0.9233` | `173` |

### Multi-Base Benford 1st Fourier Contraction (`500k` Uniform Odds at $10^{15}$)

| Base $B$ | Exact $\lambda_1(B)$ | Empirical $\hat\lambda_1$ ($k=0\dots 5$) | Rel. Error | Step `1/0` | Step `2/1` | Step `3/2` | Bulk Benford `TV` (`41.1M` steps) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `0.333333` (`1/3`) | **`0.333537`** | **`+0.06%`** | `0.33109` | `0.33892` | `0.35828` | `0.00321` |
| `3` | `0.359882` | `0.365526` | `+1.57%` | `0.35980` | `0.35051` | `0.36454` | **`0.00062`** |
| `8` | `0.377964` (`1/√7`) | `0.373895` | `-1.08%` | `0.37582` | `0.37650` | `0.37615` | `0.00705` |
| `10` | `0.399659` | `0.396794` | `-0.72%` | `0.39828` | `0.39992` | `0.40407` | `0.01174` |
| `16` | `0.447214` (`1/√5`) | **`0.445431`** | **`-0.40%`** | `0.44590` | `0.45082` | `0.45518` | `0.01121` |

---

## 3. Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic14_glide_and_benford_runner.cpp -o /tmp/topic14_runner
/tmp/topic14_runner > data/topic14_glide_benford_raw.csv
python3 scripts/topic14_analysis_and_plots.py
```

## 4. References
- R. Terras (1976), *"A stopping time problem on the positive integers"*, *Acta Arithmetica* 30(3), 241–252. <https://eudml.org/doc/205476>
- A. V. Kontorovich & S. J. Miller (2005), *"Benford's Law, Values of $L$-functions and the $3x+1$ Problem"*, *Acta Arithmetica* 120, 269–297. <https://arxiv.org/abs/math/0412003>
- J. C. Lagarias & K. Soundararajan (2006), *"Benford's Law for the $3x+1$ Function"*, *J. London Math. Soc.* 74(2), 289–303. <https://arxiv.org/html/math/0509175>

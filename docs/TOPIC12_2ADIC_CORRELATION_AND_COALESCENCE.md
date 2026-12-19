# Topic 12: Dual-Metric (2-Adic vs. Archimedean) Stopping-Time Correlation, Synchronous Neighbor Coalescence, and Contiguous-Window Orbit Collapse

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic12_coalescence_runner.cpp`](../scripts/topic12_coalescence_runner.cpp) and [`scripts/topic12_analysis_and_plots.py`](../scripts/topic12_analysis_and_plots.py).*

---

## 1. Main Findings

Following Topic 11's discovery that contiguous windows at $10^{15}$ suffer severe variance collapse and wrong-sign skewness, we investigate the **spatial correlation structure** of the Syracuse odd-step stopping time $K(n)$ across both the **2-adic ultrametric** ($\delta = 2^b$) and **Archimedean (Euclidean)** ($\delta = 2$) metrics from $10^6$ to $10^{17}$:

1. **Zero-Free-Parameter 2-Adic Ultrametric Correlation Law & U-Shaped Dual-Metric Curve:**
   - By Terras's bijection on $\mathbb{Z}/2^b\mathbb{Z}$, $n$ and $n + 2^b$ share their exact first $b$ halvings ($k_0 \sim \mathrm{Binomial}(b, 1/2)$ odd steps) before diverging. By the Law of Total Covariance under the i.i.d. Syracuse renewal model, sharing $k_0$ and the post-prefix height $x_{\text{rem}} = \ln n + k_0\ln 3 - b\ln 2$ yields the exact zero-free-parameter law:
     $$\rho_{\text{2-adic}}(b; n) = \frac{\operatorname{Var}\!\left(k_0 \cdot \frac{2\ln 2}{|m|}\right)}{\frac{2(\ln 2)^2}{|m|^3}\ln n} = \left(1 - \frac{\log_2 3}{2}\right)\frac{b}{\log_2 n} = 0.20751875\,\frac{b}{\log_2 n} \qquad (1 \le b \le \log_2 n).$$
   - Measuring $\operatorname{Corr}(K(n), K(n + 2^b))$ on real Collatz trajectories at $10^{10}, 10^{13}, 10^{16}$ (`300,000` uniform odd pairs per $(N, b)$) reveals a striking **U-shaped curve**: correlation first *drops* from small-$b$ Archimedean coalescence to an interior minimum near $b \approx 0.5\log_2 n$, then *rises linearly* back up as $b \to \log_2 n$, matching the zero-free-parameter 2-adic law to **1.1%** at $b = 48, N = 10^{16}$ (`0.1834` vs. `0.1855`). Subtracting the non-power-of-2 control $\operatorname{Corr}(K(n), K(n + 2^b + 2))$ cleanly isolates the linear 2-adic excess $\Delta\rho$.

2. **99.96%-Synchronous Bulk Coalescence & Scale-Invariant Coalescence Height (`0.778`):**
   - Across 11 orders of magnitude ($10^6 \to 10^{17}$, `300,000` uniform odd pairs $(n, n+2)$ per scale), bulk coalescence ($m_{\text{coal}} > 10^4$) climbs monotonically from `21.72%` at $10^6$ to **`43.32%` at $10^{17}$** (with equal stopping times $P(K(n)=K(n+2)) = 45.50\%$).
   - **99.96% of all bulk coalescences are strictly synchronous** ($S^k(n) = S^k(n+2) > 10^4$ at the exact same odd step $k$), confirming that adjacent odd orbits merge almost exclusively via exact synchronous affine collisions rather than asynchronous path crossings.
   - Conditional on bulk coalescence, the relative coalescence height $\mathbb{E}[\ln(m_{\text{coal}})/\ln n]$ is **scale-invariant at `0.778`** across ten orders of magnitude ($10^8 \to 10^{17}$).

3. **Microscopic Explanation of Contiguous-Window Distortion (`5,263×` Orbit Collapse):**
   - Tracking `200,000` consecutive odd integers starting at $10^{15}+1$ (`contig_1e15`) vs. `200,000` uniform odd integers in $[10^{15}, 2\cdot 10^{15})$ (`unif_1e15`):
     - Below height $10^{10}$, `contig_1e15` collapses from `200,000` orbits to just **`342`** distinct trajectories (`0.17%`), vs. **`199,992`** (`99.996%`) for `unif_1e15`.
     - Below height $10^6$, **all `200,000` consecutive trajectories collapse into just `38` distinct orbits (`0.019%`, a `5,263×` reduction from $200{,}000$ and `3,318×` smaller than `unif_1e15`'s `126,073`)**, with **`40,298` trajectories (`20.15%`) funneling through the single integer `213,091`**.
   - This explains why narrow contiguous windows at large $N$ cannot be treated as independent samples when estimating Collatz stopping-time variance, skewness, or tail densities.

---

## 2. Dual-Metric Correlation & Orbit Collapse

![Dual-metric correlation and orbit collapse](../data/twadic_and_coalescence.svg)

### Selected 2-Adic vs. Control Correlation at $10^{16}$ ($\log_2 n = 53.708$)

| $b$ | $\delta = 2^b$ | $\operatorname{Corr}(K(n), K(n+2^b))$ | Control $\operatorname{Corr}(K(n), K(n+2^b+2))$ | 2-Adic Excess $\Delta\rho$ | 0-Param Law $0.2075\,b/\log_2 n$ |
|---:|---:|---:|---:|---:|---:|
| `1` | `2` | `0.32193` | `0.32193` | `0.00000` | `0.00386` |
| `8` | `256` | `0.21025` | `0.17357` | `0.03667` | `0.03091` |
| `16` | `65,536` | `0.15931` | `0.09474` | `0.06456` | `0.06182` |
| `24` | `16,777,216` | `0.14632` | `0.05698` | `0.08934` | `0.09273` |
| `32` | `4.29 × 10^9` | **`0.14265`** *(min)* | `0.03462` | `0.10803` | `0.12364` |
| `40` | `1.10 × 10^{12}` | `0.15599` | `0.02278` | `0.13321` | `0.15455` |
| `48` | `2.81 × 10^{14}` | **`0.18337`** | `0.02497` | `0.15840` | **`0.18546`** |

---

## 3. Adjacent-Odd $(n, n+2)$ Synchronous Coalescence ($10^6 \to 10^{17}$)

| Scale | $\overline{\ln n}$ | $\operatorname{Corr}(K(n), K(n+2))$ | $P(K(n)=K(n+2))$ | $P(m_{\text{coal}} > 10^4)$ | $P(\text{sync bulk})$ | Sync / Bulk | $\mathbb{E}[\ln m_{\text{coal}}/\ln n]$ | $\mathbb{E}[k_{\text{coal}}]$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e6` | `14.202` | `0.1861` | `0.3050` | `0.2172` | `0.2172` | `99.98%` | `0.8017` | `9.61` |
| `1e8` | `18.807` | `0.2273` | `0.3498` | `0.2961` | `0.2960` | `99.98%` | `0.7820` | `13.07` |
| `1e10` | `23.412` | `0.2600` | `0.3821` | `0.3419` | `0.3418` | `99.97%` | `0.7768` | `16.73` |
| `1e12` | `28.017` | `0.2828` | `0.4061` | `0.3738` | `0.3736` | `99.94%` | `0.7757` | `20.33` |
| `1e14` | `32.623` | `0.3061` | `0.4267` | `0.3995` | `0.3993` | `99.96%` | `0.7777` | `23.63` |
| `1e16` | `37.228` | `0.3220` | `0.4471` | `0.4238` | `0.4237` | `99.96%` | `0.7775` | `27.23` |
| `1e17` | `39.530` | `0.3339` | `0.4550` | `0.4332` | `0.4331` | `99.96%` | `0.7787` | `28.80` |

---

## 4. Direct Orbit-Collapse Diagnosis at $10^{15}$ (`200,000` Starting Odds)

| Descent Gate $M$ | Uniform Distinct Orbits | Uniform Largest Cluster | Contiguous Distinct Orbits | Contiguous Largest Cluster | Uniform / Contiguous Ratio |
|---|---:|---:|---:|---:|---:|
| `< 10^{12}` | `200,000` (`100.0%`) | `1` | `12,586` (`6.29%`) | `188` (`0.09%`) | `15.9×` |
| `< 10^{10}` | `199,992` (`99.996%`) | `2` | `342` (`0.17%`) | `8,152` (`4.08%`, node `9,676,136,431`) | `584.8×` |
| `< 10^8` | `198,773` (`99.39%`) | `3` | `59` (`0.030%`) | `34,440` (`17.22%`, node `47,837,345`) | `3,369.0×` |
| `< 10^6` | `126,073` (`63.04%`) | `16` | **`38`** (`0.019%`) | **`40,298` (`20.15%`, node `213,091`)** | **`3,317.7×`** |

---

## 5. Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic12_coalescence_runner.cpp -o /tmp/topic12_coalescence_runner
/tmp/topic12_coalescence_runner > data/topic12_coalescence_raw.csv
python3 scripts/topic12_analysis_and_plots.py
```

## 6. References
- R. Terras (1976), *"A stopping time problem on the positive integers"*, *Acta Arithmetica* 30(3), 241–252. <https://eudml.org/doc/205476>
- J. C. Lagarias (2003 / 2010), *The $3x+1$ Problem: An Annotated Bibliography (1963–1999)* & *Overview*. <https://arxiv.org/pdf/math/0309224>
- L. E. Garner (1985), *"On heights in the Collatz $3n+1$ problem"*, *Discrete Mathematics* 55, 57–64 (referenced via Semantic Scholar / Elia & Tucker 2015: <https://www.semanticscholar.org/paper/On-heights-in-the-Collatz-3n-%2B-1-problem-Garner/efbb23cb82ef9e35f080c867a3e016f20c7c5762/figure/3>).

# Topic 23: 4th-Order Cumulants & Edgeworth–Berry–Esseen Convergence ($10^6 \to 10^{24}$), Universal Brownian-Bridge Trajectory Area Law, and Exhaustive Carry-Free $\mathbb{F}_2[x]$ Collatz

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic23_edgeworth_area_f2_runner.cpp`](../scripts/topic23_edgeworth_area_f2_runner.cpp) and [`scripts/topic23_analysis_and_plots.py`](../scripts/topic23_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Pillars 1 and 2 sample `1,600,000` uniform odd integers (`200,000` per scale across $N \in \{10^6, 10^8, 10^{10}, 10^{12}, 10^{15}, 10^{18}, 10^{21}, 10^{24}\}$) under exact 128-bit `u128` arithmetic (`0` overflows); Pillar 3 exhaustively scans all `1,048,575` odd polynomials of degree $1 \le d \le 20$ (`2,097,151` total non-zero polynomials) in $\mathbb{F}_2[x]$ and compares 1-to-1 against integer $3n+1$ on the exact same bitstrings.

---

## 1. Main Findings

1. **4th-Order Renewal Cumulant ($\kappa_4/\ln n$) & Full-CDF Edgeworth–Berry–Esseen Convergence (`10⁶ → 10²⁴`, `0` Overflows):**
   - Expanding the renewal cumulant generating function $\psi(\theta) = \theta\ln 3 - \ln(2^{1+\theta}-1) = -t$ via Lagrange inversion yields exact closed-form asymptotic cumulant slopes for the discrete Geometric-Step renewal walk vs. Inverse Gaussian (Brownian) first-passage:
     - **Geom-Step exact:** $c_1 = 3.476059$, $c_2 = 40.359197$, $c_3 = 1114.0587$, **$c_4 = 50,784.77$**.
     - **Inverse Gaussian:** $c_1 = 3.476059$, $c_2 = 40.359197$, $c_3 = 1405.7856$, **$c_4 = 81,610.20$** (`1.61×` larger!).
   - Across $N \ge 10^{10}$, `1/ln n` asymptote fits recover **$\kappa_3/\ln n \to 1,100.0$** (`-1.26%` vs Geom `1,114.1`, `R² = 0.9673`) and **$\kappa_4/\ln n \to 48,881.8$** (**`-3.75%`** vs Geom `50,784.8`, decisively ruling out IG `81,610.2`; `R² = 0.9128`).
   - **Full-CDF Edgeworth Collapse:** Applying the **zero-parameter** Geom-Step 1-term Edgeworth skewness correction $\Phi(z) - \frac{\gamma_1^{\text{Geom}}}{6}(z^2-1)\phi(z)$ cuts the Kolmogorov–Smirnov distance at $10^{24}$ from **`0.04018`** (Gaussian) to **`0.01082`** (**`3.71×` reduction**; 2-term Edgeworth `0.01051`, **`3.82×`**), while beating Inverse Gaussian Edgeworth-1 (`0.01979`) by **`1.83×`**. Across $N \ge 10^8$, `KS_Edge1(Geom)` decays as $(\ln n)^{-1.195}$ (`R² = 0.9981`), matching the $O((\ln n)^{-1})$ Edgeworth order improvement.

2. **Exact Brownian-Bridge Trajectory Area Law $\mathrm{Var}(\mathcal{A})\cdot\ln n \to \frac{\sigma^2}{12|\mu|} = 0.278347$ (`-0.43%` Error):**
   - For the normalized log-trajectory area $\mathcal{A}(n) = \frac{1}{K(n)\ln n}\sum_{j=0}^{K(n)-1} \ln(n_j)$, substituting the stopping boundary $|\mu|\tau = x + \sigma W_\tau$ into $\frac{1}{x\tau}\int_0^\tau X_t\,dt$ cancels the random stopping time $\tau$ identically into a Brownian bridge $B_t = W_t - (t/T)W_T$, giving the exact zero-parameter variance law:
     $$\lim_{n\to\infty} \mathbb{E}[\mathcal{A}(n)] = \frac{1}{2}, \qquad \lim_{n\to\infty} \mathrm{Var}(\mathcal{A}(n))\cdot\ln n = \frac{\sigma^2}{12|\mu|} = \frac{2(\ln 2)^2}{12\ln(4/3)} = \mathbf{0.27834721}.$$
   - Across `10¹⁰ → 10²⁴`, `1/ln n` asymptotes confirm **$\mathbb{E}[\mathcal{A}_{\text{full}}] \to 0.49757$** (`R² = 0.99973`) and **$\mathrm{Var}(\mathcal{A}_{\text{full}})\cdot\ln n \to 0.277154$** (**`-0.43%`** vs exact `0.278347`, `R² = 0.99323`; bulk-truncated `Var(A_bulk)·ln_b → 0.260022`, `-6.58%`).
   - Meanwhile, the fraction of steps spent above starting value $n$, $\Phi_+(n)$, obeys $\mathbb{E}[\Phi_+(n)]\cdot\ln n \to \mathbf{1.5195}$ (`R² = 0.9710`), i.e., an expected `~5.28` odd steps above $n$ independent of scale.

3. **Exhaustive Carry-Free $\mathbb{F}_2[x]$ Collatz (`d ≤ 20`, `1,048,575` Odd Polynomials) & Exact Frobenius-Square Invariance:**
   - Scanning all `1,048,575` odd polynomials (`2,097,151` non-zero polynomials) of degree $d \le 20$ under $T_{\mathbb{F}_2}(P) = \mathrm{strip}_x((x+1)P+1)$ (Hicks–Mullen–Yucas–Zavislak 2008; Alon–Behajaina–Paran 2024, <https://arxiv.org/abs/2401.03210>) finds **`0` non-terminating polynomials** and exact linear scaling on $d = 12 \dots 20$: $\mathbb{E}[K_{\mathbb{F}_2}]/d = \mathbf{0.99339}$ (exact `1.00000`, `R² = 0.999993`) and $\mathrm{Var}(K_{\mathbb{F}_2})/d = \mathbf{1.8778}$ (approaching `2.0000`, `R² = 0.99946`).
   - Comparing 1-to-1 against integer $3n+1$ on the **exact same `524,288` odd bitstrings at $d = 20$**, binary carries slow mean stopping time by **`2.70×`** (`50.917` vs `18.832`, asymptotically `2.41×`) and inflate stopping-time variance by **`18.53×`** (`535.78` vs `28.91`, asymptotically `13.99×`).
   - **Exact Frobenius-Square Invariance in Critical `(x² + 1)P + 1`:** In the critical degree-2 carry-free map $P \mapsto \mathrm{strip}_x((x^2+1)P+1)$, for every even degree $d \in \{4, 6, 8, 10, 12, 14\}$, the number of odd polynomials reaching `1` is **EXACTLY $2^{d/2 - 1}$** (`2, 4, 8, 16, 32, 64`) — i.e., **100% of Frobenius squares $Q(x^2)$ and 0% of non-squares**, because $(x^2+1)Q(x^2)+1 = ((x+1)Q(x)+1)^2$ over $\mathbb{F}_2[x]$! All non-squares enter non-trivial cycles (`74.2%` at `d=14`, max cycle length `64`) or escape past degree `58` (`25.0%`).

---

## 2. Figure & Summary Tables

![Topic 23 Edgeworth-Berry-Esseen convergence, Brownian-bridge area law, and carry-free F2[x] Collatz](../data/edgeworth_area_f2_collatz.svg)

### Pillar 1: 4th-Order Cumulants & Full-CDF KS Error (`200,000` Uniform Odds/Scale; `0` `u128` Overflows)

| Scale $N$ | $\overline{\ln n}$ | $\kappa_2/\ln n$ (`40.36`) | $\kappa_3/\ln n$ (`1114.1`) | $\kappa_4/\ln n$ (`50785`) | `KS_Gauss` | `KS_Edge1(Geom)` | `KS_Edge2(Geom)` | `KS_Edge1(IG)` | `G / E1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10⁶` | `14.20` | `37.68` | `536.9` | `4,765.0` | `0.06355` | `0.05954` | `0.06001` | `0.07751` | `1.07×` |
| `10⁸` | `18.81` | `37.95` | `664.6` | `15,494.8` | `0.04849` | `0.03947` | `0.03965` | `0.05670` | `1.23×` |
| `10¹⁰` | `23.41` | `38.56` | `768.3` | `23,473.0` | `0.04656` | `0.02908` | `0.02909` | `0.04470` | `1.60×` |
| `10¹²` | `28.02` | `38.85` | `813.4` | `26,886.3` | `0.04615` | `0.02404` | `0.02405` | `0.03832` | `1.92×` |
| `10¹⁵` | `34.93` | `39.44` | `897.5` | `33,676.5` | `0.04553` | `0.01797` | `0.01799` | `0.03045` | `2.53×` |
| `10¹⁸` | `41.83` | `39.57` | `914.8` | `32,882.7` | `0.04298` | `0.01454` | `0.01456` | `0.02598` | `2.96×` |
| `10²¹` | `48.74` | `39.35` | `921.5` | `34,598.2` | `0.04059` | `0.01233` | `0.01235` | `0.02297` | `3.29×` |
| **`10²⁴`** | **`55.65`** | **`39.63`** | **`968.6`** | **`40,220.6`** | `0.04018` | **`0.01082`** | **`0.01051`** | `0.01979` | **`3.71×`** |
| *`1/ln n` limit* | $\infty$ | — | **`1,100.0`** | **`48,881.8`** | — | *slope `-1.195`* | — | *IG: `81,610`* | — |

### Pillar 2: Brownian-Bridge Trajectory Area Law & Time Spent Above $n$ (`10⁶ → 10²⁴`)

| Scale $N$ | $\mathbb{E}[\mathcal{A}_{\text{full}}]$ (`→ 0.500`) | $\mathbb{E}[\mathcal{A}_{\text{bulk}}]$ | $\mathrm{Var}(\mathcal{A}_{\text{full}})\cdot\ln n$ (`→ 0.27835`) | $\mathrm{Var}(\mathcal{A}_{\text{bulk}})\cdot\ln_b$ | $\mathbb{E}[\Phi_+]$ | $\mathbb{E}[\Phi_+]\cdot\ln n$ |
|---:|---:|---:|---:|---:|---:|---:|
| `10⁶` | `0.625768` | `0.711042` | `0.162250` | `0.188897` | `0.095046` | `1.3498` |
| `10¹⁰` | `0.573015` | `0.584458` | `0.218212` | `0.216468` | `0.060746` | `1.4222` |
| `10¹⁵` | `0.547633` | `0.548791` | `0.238379` | `0.233746` | `0.041379` | `1.4452` |
| `10²¹` | `0.533730` | `0.532471` | `0.249985` | `0.244830` | `0.030203` | `1.4721` |
| **`10²⁴`** | **`0.529609`** | **`0.528024`** | **`0.250958`** | **`0.247640`** | **`0.026605`** | **`1.4805`** |
| *`1/ln n` limit* | **`0.497570`** | — | **`0.277154` (`-0.43%`)** | `0.260022` | — | **`1.5195`** |

### Pillar 3: Exhaustive Carry-Free $\mathbb{F}_2[x]$ vs. Integer $3n+1$ (`d = 1..20`, `1,048,575` Odd Polynomials)

| Degree $d$ | Odd Count | $\mathbb{F}_2[x]$ Non-Term | $\mathbb{F}_2[x]$ $\mathbb{E}[K]$ | $\mathbb{F}_2[x]$ $\mathrm{Var}(K)$ | $\mathbb{F}_2[x]$ Max $K$ | Int $3n+1$ $\mathbb{E}[K]$ | Int $3n+1$ $\mathrm{Var}(K)$ | Int Max $K$ | Var Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `128` | `0` | `6.8438` | `6.6631` | `13` | `21.8984` | `224.0131` | `52` | `33.62×` |
| `12` | `2,048` | `0` | `10.8691` | `13.6118` | `23` | `32.2563` | `330.6525` | `96` | `24.29×` |
| `16` | `32,768` | `0` | `14.8510` | `21.1753` | `35` | `41.3690` | `428.7316` | `130` | `20.25×` |
| `18` | `131,072` | `0` | `16.8263` | `24.7799` | `41` | `46.1937` | `481.3322` | `174` | `19.42×` |
| `19` | `262,144` | `0` | `17.8258` | `26.7664` | `49` | `48.5240` | `507.8411` | `195` | `18.97×` |
| **`20`** | **`524,288`** | **`0`** | **`18.8321`** | **`28.9111`** | **`51`** | **`50.9174`** | **`535.7796`** | **`207`** | **`18.53×`** |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic23_edgeworth_area_f2_runner.cpp -o /tmp/topic23_runner
/tmp/topic23_runner data/topic23_edgeworth_area_f2_raw.csv
python3 scripts/topic23_analysis_and_plots.py
```

Raw verified CSV: [`data/topic23_edgeworth_area_f2_raw.csv`](../data/topic23_edgeworth_area_f2_raw.csv) (`247` rows; `2.206 s` wall time; `0` compiler warnings).

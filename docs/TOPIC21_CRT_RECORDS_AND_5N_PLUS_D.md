# Topic 21: Exact CRT Product-Measure Factorization ($\mathbb{Z}/16\mathbb{Z} \times \mathbb{Z}/27\mathbb{Z} \times \mathbb{Z}/5\mathbb{Z}$), Exhaustive $10^8$ Rényi Records, and Supercritical $5n+d$ Shift Universality

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic21_crt_records_5n_plus_d_runner.cpp`](../scripts/topic21_crt_records_5n_plus_d_runner.cpp) and [`scripts/topic21_analysis_and_plots.py`](../scripts/topic21_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture or any $5n+d$ conjecture.** CRT tables cover `300,000` uniform $10^{16}$ orbits (`24.44M` bulk steps, `38.23M` full steps); record catalogs are 100% exhaustive over all `50,000,000` odd integers $n \le 10^8$; and $5n+d$ tests cover `3,000,000` trajectories across `10⁴..10⁸` with escape barrier $2^{105}$.

---

## 1. Main Findings

1. **Exact CRT Product-Measure Factorization in Bulk Orbits vs. `93,477σ` Terminal-Funnel Coupling (`10¹⁶`):**
   - Measuring the exact joint stationary tables on $(\mathbb{Z}/16\mathbb{Z})^\times \times (\mathbb{Z}/27\mathbb{Z})^\times$ (`8 × 18 = 144` cells, `df = 119`) and $(\mathbb{Z}/27\mathbb{Z})^\times \times \mathbb{Z}/5\mathbb{Z}$ (`18 × 5 = 90` cells, `df = 68`) across `24,441,188` `BULK` ($M = 10^6$) steps at $10^{16}$ confirms **exact CRT product-measure independence**:
     - **2-adic × 3-adic (`BULK`):** `TV = 0.000849`, Miller–Madow `I_MM = +0.0000001` bits, **Pearson $\chi^2 = 122.85$ on `df = 119` (`z = +0.25`)**.
     - **3-adic × 5-adic (`BULK`):** `TV = 0.000576`, Miller–Madow `I_MM = -0.0000004` bits, **Pearson $\chi^2 = 53.77$ on `df = 68` (`z = -1.22`)**.
   - In `FULL` ($M = 1$, `38,229,305` steps), the arithmetic terminal funnel inflates `TV` by **`73×–83×`** (`0.06204` for `2×3`, `z = +93,476.8`; `0.04786` for `3×5`, `z = +65,009.0`), showing that all observed CRT dependence in full trajectories is a finite-funnel artifact.

2. **Exact Exhaustive $10^8$ Record-Breaking Catalog (`50,000,000` Consecutive Odds) & Rényi (1962) Record Theory:**
   - Under Rényi's (1962) theorem (see Glick 1978, <https://www.thp.uni-koeln.de/krug/teaching-Dateien/WS2011/Glick1978.pdf>), a stationary i.i.d. sequence of $M = 5 \times 10^7$ observations yields $\ln M + \gamma_{\text{EM}} = \mathbf{18.30 \pm 4.08}$ records with $\mathrm{Exp}(1)$ inter-record log-spacing ($\mathbb{E}[\Delta\ln n] = 1.000$).
   - Exhaustive 128-bit scanning of all `50,000,000` odd integers $n \le 10^8$ cleanly separates scale-invariant from trending Collatz observables (all 4 top records independently verified in Python arbitrary-precision integers):
     - **Glide `G(n)` (scale-invariant):** **`18` records** (`z = -0.07`, dead-on Rényi; top record `n = 63,728,127`, `G = 237` odd steps).
     - **Peak Ratio `R(n) = P(n)/n` (scale-invariant):** **`25` records** (`z = +1.64`, within 95% Rényi interval; top record `n = 80,049,391`, `R = 9,099,148.25`).
     - **Peak Value `P(n)` (linear trend):** **`40` records** (`z = +5.32`; top record `n = 80,049,391`, `P = 728,381,276,390,033`).
     - **Total Odd Stopping Time `K(n)` ($\ln n$ trend):** **`52` records** (`z = +8.26`; top record `n = 63,728,127`, `K = 357` odd steps).

3. **Supercritical $5n + d$ Shift Universality of Crandall's $\theta^*(5) = -0.349081$ ($d \in \{1, 3, 7, 9, 11, 13\}$, `3,000,000` Orbits, `0` Timeouts):**
   - Across `10⁵..10⁸` (`23,252–27,836` barrier-hit events per map, escape barrier $2^{105}$), **5 of 6** supercritical $5n + d$ maps contain the exact Crandall root $\theta^*(5) = -0.349081$ inside their 95% profile-likelihood CI (`5n+1` `p = 0.086`, `5n+3` `p = 0.809`, `5n+9` `p = 0.421`, `5n+11` `p = 0.314`, `5n+13` `p = 0.120`).
   - *Honest marginal outlier:* `5n+7` yields $\hat\theta = -0.355503$ (`95% CI [-0.36138, -0.34966]`, raw `p = 0.0313`, `OUT` before multiple-testing correction; Bonferroni-adjusted across $m = 6$ maps: $p_{\text{adj}} = 0.1878$, not significant).
   - **Exact $d$-scaled sublattice cycles:** Every $5n + d$ map contains exact $d$-multiples of the three `5n+1` positive cycles `(d, L=2)`, `(13d, L=3)`, and `(17d, L=3)` via $S_{5,d}(dk) = d\cdot S_{5,1}(k)$, alongside up to `7` additional coprime cycles (`10` total cycles discovered in `5n+9`, including a length-27 cycle at `min = 29`).

---

## 2. Figure & Summary Tables

![Topic 21 CRT factorization, exhaustive 10^8 Renyi records, and 5n+d supercritical universality](../data/crt_records_5n_plus_d.svg)

### Pillar 1: Exact CRT Product-Measure Independence at $10^{16}$ (`BULK` vs. `FULL`)

| Joint Table | Mode | Odd Steps | TV vs. Product | $\hat I_{\text{MM}}$ (bits) | Pearson $\chi^2$ | `df` | $z$-score |
|---|---|---:|---:|---:|---:|---:|---:|
| `mod 16 × mod 27` (`8×18`) | **`BULK`** | `24,441,188` | **`0.0008486`** | **`+0.0000001`** | **`122.85`** | `119` | **`+0.25`** |
| `mod 16 × mod 27` (`8×18`) | `FULL` | `38,229,305` | `0.0620409` | `+0.0237218` | `1,442,208.81` | `119` | `+93,476.8` |
| `mod 27 × mod 5` (`18×5`) | **`BULK`** | `24,441,188` | **`0.0005755`** | **`-0.0000004`** | **`53.77`** | `68` | **`-1.22`** |
| `mod 27 × mod 5` (`18×5`) | `FULL` | `38,229,305` | `0.0478597` | `+0.0133964` | `758,196.76` | `68` | `+65,009.0` |

### Pillar 2: Exhaustive $10^8$ Record Catalog (`50,000,000` Odds; Rényi Benchmark `18.30 ± 4.08`)

| Family | Records | $z_{\text{Rényi}}$ | Mean $\Delta\ln n$ (`n≥100`) | Top Record $n \le 10^8$ | Top Value | Python Big-Int |
|---|---:|---:|---:|---:|---:|---|
| Glide `G(n)` | **`18`** | **`-0.07`** | `0.8153` | `63,728,127` | `237` odd steps | `EXACT OK` |
| Peak Ratio `R(n)` | **`25`** | `+1.64` | `0.6128` | `80,049,391` | `9,099,148.25` | `EXACT OK` |
| Peak Value `P(n)` | `40` | `+5.32` | `0.3723` | `80,049,391` | `728,381,276,390,033` | `EXACT OK` |
| Stopping Time `K(n)` | `52` | `+8.26` | `0.2980` | `63,728,127` | `357` odd steps | `EXACT OK` |

### Pillar 3: Supercritical $5n + d$ Capture Exponents (`10⁵..10⁸`, Exact $\theta^*(5) = -0.349081$)

| Map | Timeouts | Events (`≤1000`) | MLE $\hat\theta$ | 95% Profile CI | LRT | Raw $p$ | Cycles Found | Status |
|---|---:|---:|---:|---|---:|---:|---:|---|
| `5n+1` | `0` | `26,136` | `-0.343852` | `[-0.349829, -0.337904]` | `2.9424` | `0.0863` | `3` | **IN ✓** |
| `5n+3` | `0` | `26,021` | `-0.349824` | `[-0.355858, -0.343819]` | `0.0584` | `0.8090` | `7` | **IN ✓** |
| `5n+7` | `0` | `27,836` | `-0.355503` | `[-0.361378, -0.349656]` | `4.6362` | `0.0313` | `6` | `OUT` *(adj p=0.188)* |
| `5n+9` | `0` | `27,146` | `-0.346671` | `[-0.352556, -0.340814]` | `0.6464` | `0.4214` | `10` | **IN ✓** |
| `5n+11` | `0` | `23,252` | `-0.352359` | `[-0.358764, -0.345988]` | `1.0142` | `0.3139` | `5` | **IN ✓** |
| `5n+13` | `0` | `24,181` | `-0.354057` | `[-0.360350, -0.347796]` | `2.4234` | `0.1195` | `5` | **IN ✓** |

---

## 3. Reproduction

Tested on Intel Xeon @ 2.30 GHz (2 cores / 2 threads, 7.8 GiB RAM), Ubuntu 24.04, `g++ 13.3.0` (`-O3 -march=native -Wall -Wextra -Wpedantic`, zero warnings; `6.24 s` wall time) and Python 3.12 (stdlib only):

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic21_crt_records_5n_plus_d_runner.cpp -o /tmp/topic21_runner
/tmp/topic21_runner > data/topic21_crt_records_5n_plus_d_raw.csv
python3 scripts/topic21_analysis_and_plots.py
```

## 4. References

- N. Glick (1978), *"Breaking Records and Breaking Boards"*, *The American Mathematical Monthly* 85(1), 2–26 (exposition of Rényi 1962 record theory). <https://www.thp.uni-koeln.de/krug/teaching-Dateien/WS2011/Glick1978.pdf>
- T. Tao (2019 / 2022), *"Almost all orbits of the Collatz map attain almost bounded values"*, *Forum of Mathematics, Pi*, arXiv:1909.03562. <https://arxiv.org/abs/1909.03562>
- A. V. Kontorovich & J. C. Lagarias (2010), *"Stochastic models for the $3x+1$ and $5x+1$ problems"*, arXiv:0910.1944. <https://arxiv.org/pdf/0910.1944>

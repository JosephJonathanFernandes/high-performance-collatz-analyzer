# Topic 26: Exhaustive 20M Prime vs. Composite Equivalence, Exact 8-Lag Prime Return Spectrum $(P_p^L)_{0,0}$, and Global Maximum Run-Up Gumbel Universality ($10^6 \to 10^{24}$)

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic26_primes_spectrum_runup_runner.cpp`](../scripts/topic26_primes_spectrum_runup_runner.cpp) and [`scripts/topic26_analysis_and_plots.py`](../scripts/topic26_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Pillar 1 is an exact exhaustive scan of all `1,270,606` odd primes vs. `8,729,393` odd composites $< 20,000,000$; Pillar 2 evaluates `56` exact Markov matrix-power predictions across `300,000` $10^{16}$ bulk orbits; and Pillar 3 samples `1,600,000` exact 128-bit `u128` orbits across `10⁶ → 10²⁴` (`0` overflows).

---

## 1. Main Findings

1. **Exhaustive 20M Prime vs. Composite & Twin-Prime Null Equivalence (`1,270,606` Odd Primes, `107,406` Twin-Prime Pairs):**
   - After adjusting for the tiny within-shell $\ln n$ density difference via $c_1(\overline{\ln p} - \overline{\ln c})$, **every single one of the `7` dyadic shells** $[2^k, 2^{k+1})$ ($k \in \{14, 16, 18, 20, 21, 22, 23\}$) shows **zero statistically significant difference** between prime and composite stopping times ($z \in [-0.70, +1.40]$): in the largest shell $[2^{23}, 2^{24})$ (`513,708` primes vs `3,680,596` composites), $\mathbb{E}[K_p] = \mathbf{58.131}$ vs $\mathbb{E}[K_c] = \mathbf{58.133}$ (`adj_diff = +0.0069` odd steps, **`z = +0.19`**) and $\mathrm{Var}(K_p) = 619.90$ vs $\mathrm{Var}(K_c) = 619.52$.
   - Across all `107,406` twin-prime pairs $(p, p+2) < 20,000,000$, **`32.0774%`** (`34,453`) share equal stopping times $K(p) = K(p+2)$, matching the `n ≡ 5 (mod 6)` control (`32.2163%`) and all odd pairs (`32.2058%`); in shell $2^{23}$, twin primes match the control to `0.03%` (**`32.80%`** vs **`32.77%`**). Primality confers zero detectable dynamical anomaly in $3n+1$.

2. **Exact 8-Lag Prime-Divisibility Return Spectrum $(P_p^L)_{0,0}$ Across `56` Cells (`p ∈ {5, 7, 11, 13, 17, 19, 23}`, `L = 1..8`):**
   - Computing exact matrix powers $(P_p^L)_{0,0}$ of the doubly-stochastic Syracuse transfer operator $P_p$ on $\mathbb{Z}/p\mathbb{Z}$ predicts complex damped oscillations and forbidden lags with **zero free parameters**:
     - **`p = 5` (`MAE = 0.00301`):** `L1: 0.0000/0.0000`, `L2: 0.5390/0.5333`, `L3: 0.0597/0.0622`, `L4: 0.3478/0.3428`, `L8: 0.2325/0.2304`.
     - **`p = 19` (`MAE = 0.00176`):** `L2: 0.0602/0.0625`, **`L3: 0.2623/0.2551`** (`5.0×` 3-step resonance peak!), `L4: 0.0333/0.0339`.
     - **`p = 17` (`MAE = 0.00057`) & `p = 23` (`MAE = 0.00056`):** Exact `0` at both `L = 1` and `L = 2`, jumping cleanly to `L3 = 0.0206/0.0218` (`p=17`) and `0.1394/0.1366` (`p=23`).
   - Across all `56` `(p, L)` cells, the global maximum absolute deviation is **`0.00721`** (at `p=19, L=3`, due to tiny `n_{j+L} ≥ 10⁶` bulk-floor conditioning slightly favoring smaller `v_1` steps).

3. **Global Maximum Run-Up Double-Logarithmic Gumbel Universality (`10⁶ → 10²⁴`, `0` Overflows):**
   - Unlike the initial-anchored peak excursion $R_{\text{init}}(n) = \max_j \ln(n_j/n_0)$ (scale-invariant $\mathbb{E}[R_{\text{init}}] \approx 0.823$), the **global maximum mid-orbit run-up** $U(n) = \max_{0 \le i \le j \le K} \ln(n_j/n_i)$ is the maximum of $\Theta(\ln n)$ i.i.d. $\mathrm{Exp}(1)$ renewal excursions, predicting **double-logarithmic Gumbel growth**:
     $$\mathbb{E}[U(n)] = 1.000\cdot \ln(\ln n) + C_U, \qquad \mathrm{Var}(U(n)) \to \frac{\pi^2}{6} = \mathbf{1.64493}, \qquad \mathrm{Skew}(U(n)) \to \mathbf{1.13955}.$$
   - Across `10¹⁰ → 10²⁴`, bulk run-up $U_{\text{bulk}}$ ($n_i \ge 10^4$) obeys `E[U_bulk] = -0.0046 + 0.9328 · ln(ln(n/10⁴))` (**`R² = 0.999766`**), while `Var(U_bulk)` climbs to **`1.5871`** (`-3.5%` vs $\pi^2/6$) and `Skew(U_bulk)` converges to **`1.1702`** (`+2.7%` vs exact Gumbel `1.1395`). Full-orbit $U_{\text{full}}$ (`M = 1`) has lower variance (`1.391`) and skewness (`0.954`) because the fixed terminal funnel injects a deterministic rally floor.

---

## 2. Figure & Summary Tables

![Topic 26 exhaustive 20M prime equivalence, exact 8-lag prime return spectrum, and global maximum run-up Gumbel law](../data/primes_spectrum_runup.svg)

### Pillar 1: Exhaustive 20M Prime vs. Composite & Twin-Prime Shells (`1,270,606` Odd Primes)

| Dyadic Shell | Primes $n_p$ | $\mathbb{E}[K_p]$ | $\mathbb{E}[K_c]$ | $\ln n$-Adj Diff | $z$-score | Twin Eq-$K$ | `mod 6 = 5` Control |
|---|---:|---:|---:|---:|---:|---:|---:|
| `[2¹⁴, 2¹⁵)` | `1,612` | `36.047` | `36.325` | `-0.2625` | `-0.49` | `22.33%` | `23.69%` |
| `[2¹⁶, 2¹⁷)` | `5,709` | `41.184` | `41.408` | `-0.2091` | `-0.70` | `27.33%` | `27.27%` |
| `[2¹⁸, 2¹⁹)` | `20,390` | `46.107` | `46.210` | `-0.0902` | `-0.54` | `29.45%` | `29.25%` |
| `[2²⁰, 2²¹)` | `73,586` | `50.885` | `50.923` | `-0.0265` | `-0.29` | `30.41%` | `30.65%` |
| `[2²¹, 2²²)` | `140,336` | `53.347` | `53.325` | `+0.0317` | `+0.46` | `31.52%` | `31.36%` |
| `[2²², 2²³)` | `268,216` | `55.769` | `55.709` | `+0.0702` | `+1.40` | `32.30%` | `32.02%` |
| **`[2²³, 2²⁴)`** | **`513,708`** | **`58.131`** | **`58.133`** | **`+0.0069`** | **`+0.19`** | **`32.80%`** | **`32.77%`** |

### Pillar 2: Exact 8-Lag Prime Return Spectrum (`Emp / Exact (P_p^L)_{0,0}`, `10¹⁶` Bulk)

| Prime $p$ | `MAE` (`L=1..8`) | `L = 1` | `L = 2` | `L = 3` | `L = 4` | `L = 8` (`→ 1/p`) |
|---:|---:|---:|---:|---:|---:|---:|
| **`5`** | `0.00301` | `0.0000 / 0.0000` | `0.5390 / 0.5333` | `0.0597 / 0.0622` | `0.3478 / 0.3428` | `0.2325 / 0.2304` |
| **`7`** | `0.00061` | `0.0000 / 0.0000` | `0.2850 / 0.2857` | `0.0802 / 0.0816` | `0.1265 / 0.1283` | `0.1482 / 0.1479` |
| `11` | `0.00069` | `0.0000 / 0.0000` | `0.1236 / 0.1251` | `0.0271 / 0.0288` | `0.0793 / 0.0800` | `0.0893 / 0.0894` |
| `13` | `0.00146` | `0.0000 / 0.0000` | `0.0008 / 0.0010` | `0.0558 / 0.0583` | `0.1861 / 0.1810` | `0.0886 / 0.0877` |
| **`17`** | **`0.00057`** | `0.0000 / 0.0000` | **`0.0000 / 0.0000`** | `0.0206 / 0.0218` | `0.1223 / 0.1195` | `0.0579 / 0.0580` |
| **`19`** | `0.00176` | `0.0000 / 0.0000` | `0.0602 / 0.0625` | **`0.2623 / 0.2551`** | `0.0333 / 0.0339` | `0.0546 / 0.0544` |
| **`23`** | **`0.00056`** | `0.0000 / 0.0000` | **`0.0000 / 0.0000`** | **`0.1394 / 0.1366`** | `0.0042 / 0.0047` | `0.0405 / 0.0406` |

### Pillar 3: Global Maximum Run-Up Gumbel Universality (`10⁶ → 10²⁴`, `200,000` Odds/Scale)

| Scale $N$ | $\mathbb{E}[U_{\text{bulk}}]$ | $\mathrm{Var}(U_{\text{bulk}})$ (`→ 1.6449`) | $\mathrm{Skew}(U_{\text{bulk}})$ (`→ 1.1395`) | $\mathbb{E}[U_{\text{full}}]$ | $\mathbb{E}[R_{\text{init}}]$ |
|---:|---:|---:|---:|---:|---:|
| `10⁶` | `1.6362` | `1.3305` | `1.3836` | `2.7667` | `0.8188` |
| `10¹⁰` | `2.4784` | `1.5041` | `1.2244` | `3.1777` | `0.8229` |
| `10¹⁵` | `3.0195` | `1.5620` | `1.2055` | `3.5023` | `0.8253` |
| `10²¹` | `3.4222` | `1.5859` | `1.1865` | `3.7731` | `0.8191` |
| **`10²⁴`** | **`3.5837`** | **`1.5871`** | **`1.1702`** | **`3.8889`** | **`0.8233`** |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic26_primes_spectrum_runup_runner.cpp -o /tmp/topic26_runner
/tmp/topic26_runner data/topic26_primes_spectrum_runup_raw.csv
python3 scripts/topic26_analysis_and_plots.py
```

Raw verified CSV: [`data/topic26_primes_spectrum_runup_raw.csv`](../data/topic26_primes_spectrum_runup_raw.csv) (`9.750 s` wall time; `0` compiler warnings; `0` `u128` overflows).

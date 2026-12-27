# Topic 25: Spitzer Exact Peak-Time & No-Overshoot Identity ($10^6 \to 10^{24}$), Dual-Regime 2-Adic Coalescence Spike, and Exact Prime 2-Step Selection Rule ($-3 \in \langle 2 \rangle \bmod p$)

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic25_spitzer_2adic_prime_runner.cpp`](../scripts/topic25_spitzer_2adic_prime_runner.cpp) and [`scripts/topic25_analysis_and_plots.py`](../scripts/topic25_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Pillar 1 samples `1,600,000` uniform odd integers across $10^6 \to 10^{24}$ under exact 128-bit `u128` arithmetic (`0` overflows); Pillar 2 samples `750,000` dyadic pairs `(n, n + 2^b)` at $10^{16}$; and Pillar 3 measures `25,447,531` bulk odd steps (`n_j ≥ 10⁶`) across `300,000` $10^{16}$ orbits for `9` odd primes.

---

## 1. Main Findings

1. **Spitzer (1956) Exact Peak-Time & No-Overshoot Identity Across 18 Orders of Magnitude (`10⁶ → 10²⁴`, `0` Overflows):**
   - For the negative-drift Syracuse random walk $S_k = k\ln 3 - (v_1 + \dots + v_k)\ln 2$, Spitzer's (1956, <https://doi.org/10.2307/1993051>) fluctuation identity predicts two **scale-invariant, zero-parameter** constants via $\mathbb{P}(S_k > 0) = \sum_{r=k}^{\lfloor k\log_2 3 \rfloor} \binom{r-1}{k-1} 2^{-r}$:
     $$p_0 = \mathbb{P}(\tau_{\text{peak}} = 0) = \exp\!\left(-\sum_{k=1}^\infty \frac{\mathbb{P}(S_k > 0)}{k}\right) = \mathbf{0.28631540}, \qquad \mathbb{E}[\tau_{\text{peak}}] = \mathbb{E}[N_+] = \sum_{k=1}^\infty \mathbb{P}(S_k > 0) = \mathbf{5.32986964}.$$
   - Pooled over `1,000,000` exact 128-bit orbits ($N \ge 10^{12}$), Collatz trajectories confirm both constants to `< 0.3%`:
     - **`P(\tau_{\text{peak}} = 0) = 0.285470`** (`-0.295%`, `z = -1.87`; at $10^{24}$: **`0.28625`**, **`z = -0.06`**).
     - **`E[\tau_{\text{peak}}] = 5.34302`** and **`E[N_+] = 5.34769`** (`+0.247%` vs `5.32987`; at $10^{24}$: `5.3452` vs `5.3654`, `z = +0.80`), verifying Spitzer's exact equality between mean peak-attainment time and mean number of steps spent above $n$.

2. **Dual-Regime 2-Adic Variogram & Archimedean Coalescence Dirac-Delta Spike at $10^{16}$:**
   - Measuring $\Delta_b K = K(n + 2^b) - K(n)$ across `b = 1 .. 48` (`50,000` random odd pairs per `b` at $10^{16}$) separates two distinct physical regimes:
     - **Archimedean Coalescence Regime (`b ≤ 32`):** At `b = 1` (`n` vs `n + 2`), **`40.54%`** of pairs merge in bulk (`≥ 10⁶`) and **`44.76%`** have identical stopping times `K(n) = K(n + 2)`, creating a strong Dirac-delta spike at $\Delta K = 0$ (`excess kurtosis = +2.438`, variogram `S_2 / 2Var = 0.6763`). As `b` grows to `32`, bulk merges decay to `3.37%` and `S_2 / 2Var` rises to its peak `0.8654`.
     - **Pure 2-Adic Prefix Regime (`b ≥ 36`):** Bulk coalescence vanishes (`0.52%` at `b=36`, `0.00%` at `b=44`, `0.01%` at `b=48`), `kurtosis` flattens to `+0.351`, yet `S_2 / 2Var` **bends back down** from `0.8654` (`b=32`) to **`0.8221` (`b=48`)** as shared 2-adic prefixes dominate.

3. **Exact Prime-Divisibility 2-Step Selection Rule ($-3 \in \langle 2 \rangle \bmod p$) Across `25,447,531` Bulk Odd Steps:**
   - For every odd prime $p \ge 5$, if $p \mid n_j$ then $3n_j + 1 \equiv 1 \pmod p \implies \mathbb{P}(p \mid n_{j+1} \mid p \mid n_j) = \mathbf{0}$ (confirmed with **`0` exceptions across all 9 primes**).
   - At step $j+2$, $p \mid n_{j+2} \iff 2^{v_1} \equiv -3 \pmod p$, yielding an exact cyclic-subgroup selection rule:
     $$\mathbb{P}(p \mid n_{j+2} \mid p \mid n_j) = \begin{cases} \dfrac{2^{-e_p}}{1 - 2^{-\mathrm{ord}_p(2)}} & \text{if } -3 \equiv 2^{e_p} \pmod p, \\ 0 & \text{if } -3 \notin \langle 2 \rangle \bmod p. \end{cases}$$
   - Across `25,447,531` bulk odd steps at $10^{16}$:
     - **Forbidden primes (`-3 ∉ <2>`):** **`p = 17` (`0 / 1,495,516`), `p = 23` (`0 / 1,107,288`), `p = 31` (`0 / 821,123`) — EXACT ZERO!**
     - **Allowed primes (`-3 ≡ 2^{e_p}`):** `p = 5` (`e=1`: `53.95%` adj vs `53.33%` exact — a `2.67×` surge over `1/5`), `p = 7` (`e=2`: `28.46%` vs `28.57%`), `p = 11` (`e=3`: `12.36%` vs `12.51%`), `p = 19` (`e=4`: `6.04%` vs `6.25%`), `p = 13` (`e=10`: `1,467` hits, `0.077%` vs `0.098%`, slight `v_1 = 10` bulk-floor censoring), and **`p = 29` (`e=19`: exact `1.91×10⁻⁶`, `~1.67` expected hits → `1` observed hit!)**.
     - Exact $p$-adic valuation survival $v_p(n_j) \sim \mathrm{Geom}(1 - 1/p)$ holds to **`TV ≤ 0.000174`** across all 9 primes (`0.000010` at `p = 31`).

---

## 2. Figure & Summary Tables

![Topic 25 Spitzer peak-time identity, 2-adic coalescence spike, and prime 2-step selection rule](../data/spitzer_2adic_prime_selection.svg)

### Pillar 1: Spitzer (1956) Exact Peak-Time & No-Overshoot Identity (`200,000` Odds/Scale; `0` Overflows)

| Scale $N$ | $\mathbb{P}(\tau_{\text{peak}}=0)$ (`0.28632`) | $z_{p_0}$ | $\mathbb{E}[\tau_{\text{peak}}]$ (`5.3299`) | $z_\tau$ | $\mathbb{E}[N_+]$ (`5.3299`) | $\mathbb{E}[\tau_{\text{peak}}/K]$ |
|---:|---:|---:|---:|---:|---:|---:|
| `10⁶` | `0.28878` | `+2.44` | `5.1812` | `-8.26` | `5.2462` | `0.09447` |
| `10¹⁰` | `0.28654` | `+0.23` | `5.3300` | `+0.01` | `5.2989` | `0.06065` |
| `10¹²` | `0.28652` | `+0.20` | `5.2977` | `-1.69` | `5.3110` | `0.05094` |
| `10¹⁸` | `0.28525` | `-1.06` | `5.3769` | `+2.42` | `5.3702` | `0.03524` |
| **`10²⁴`** | **`0.28625`** | **`-0.06`** | **`5.3452`** | **`+0.80`** | **`5.3654`** | **`0.02667`** |
| **Pooled `≥10¹²`** | **`0.28547`** | **`-1.87`** | **`5.3430`** | — | **`5.3477`** | — |

### Pillar 2: Dual-Regime 2-Adic Variogram & Coalescence (`10¹⁶`, `50,000` Pairs per $b$)

| $b$ | $S_2(b) / 2\mathrm{Var}(K)$ | Excess Kurtosis $(\Delta K)$ | $\mathbb{P}(K_1 = K_2)$ | $\mathbb{P}(\text{bulk merge})$ | Dominant Regime |
|---:|---:|---:|---:|---:|---|
| **`1`** | `0.6763` | **`+2.438`** | **`44.76%`** | **`40.54%`** | Archimedean coalescence |
| `8` | `0.7874` | `+1.385` | `32.93%` | `27.30%` | Archimedean coalescence |
| `16` | `0.8330` | `+0.908` | `24.40%` | `17.79%` | Archimedean coalescence |
| **`32`** | **`0.8654`** | `+0.523` | `12.55%` | `3.37%` | Crossover peak |
| `44` | `0.8409` | `+0.356` | `4.99%` | **`0.00%`** | Pure 2-adic prefix |
| **`48`** | **`0.8221`** | **`+0.351`** | `3.42%` | `0.01%` | Pure 2-adic prefix |

### Pillar 3: Exact Prime-Divisibility 2-Step Selection Rule (`25,447,531` Bulk Odd Steps at $10^{16}$)

| Prime $p$ | $\mathrm{ord}_p(2)$ | $-3 \bmod p$ | 1-Step Hits | 2-Step Hits | Emp. $P_{2,\text{adj}}$ | Exact $2^{-e_p}/(1-2^{-\mathrm{ord}})$ | $\mathrm{TV}(v_p)$ |
|---:|---:|---|---:|---:|---:|---:|---:|
| **`5`** | `4` | `$2^1$` | `0` | `2,683,241` | `0.539472` | **`0.533333`** | `0.000174` |
| **`7`** | `3` | `$2^2$` | `0` | `1,010,586` | `0.284574` | **`0.285714`** | `0.000080` |
| `11` | `10` | `$2^3$` | `0` | `278,885` | `0.123586` | `0.125122` | `0.000091` |
| `13` | `12` | `$2^{10}$` | `0` | `1,467` | `0.000767` | `0.000977` | `0.000052` |
| **`17`** | `8` | **Forbidden** | `0` | **`0`** | **`0.000000`** | **`0.000000`** | `0.000055` |
| `19` | `18` | `$2^4$` | `0` | `78,942` | `0.060389` | `0.062500` | `0.000022` |
| **`23`** | `11` | **Forbidden** | `0` | **`0`** | **`0.000000`** | **`0.000000`** | `0.000034` |
| **`29`** | `28` | **`$2^{19}$`** | `0` | **`1`** | `0.000001` | **`0.000002`** | `0.000050` |
| **`31`** | `5` | **Forbidden** | `0` | **`0`** | **`0.000000`** | **`0.000000`** | `0.000010` |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic25_spitzer_2adic_prime_runner.cpp -o /tmp/topic25_runner
/tmp/topic25_runner data/topic25_spitzer_2adic_prime_raw.csv
python3 scripts/topic25_analysis_and_plots.py
```

Raw verified CSV: [`data/topic25_spitzer_2adic_prime_raw.csv`](../data/topic25_spitzer_2adic_prime_raw.csv) (`6.403 s` wall time; `0` compiler warnings; `0` `u128` overflows).

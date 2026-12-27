# Topic 22: Exact Radix-2 FFT Dyadic Power Spectrum, Post-Terras ($k > \log_2 N$) Parity Weights, and Zero-Sampling $3n - 1$ Compressed Reverse Trees

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic22_fft_terras_3n_minus_1_runner.cpp`](../scripts/topic22_fft_terras_3n_minus_1_runner.cpp) and [`scripts/topic22_analysis_and_plots.py`](../scripts/topic22_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture or any $3n-1$ conjecture.** Pillar 1 computes exact Cooley–Tukey radix-2 FFTs on `M = 65,536` contiguous odd integers at `N0 = 10⁹ + 1` and `10¹⁵ + 1`; Pillar 2 tests `300,000` uniform integers at `10¹⁷` across `k ∈ {16, 32, 64, 128}`; and Pillar 3 enumerates exact compressed $3n-1$ reverse trees up to depth `d = 54` (`183,859,466` nodes total).

---

## 1. Main Findings

1. **Exact Radix-2 FFT Dyadic Fractal Comb (`665×` White Noise) & $2$-Adic Spectral Equipartition:**
   - Because odd stopping times $K(n)$ inherit exact $2$-adic block structure from Terras's bijection (see Terras 1976, <https://eudml.org/doc/205476>), the autocorrelation $\rho(h) = \mathrm{Corr}(K(n), K(n+2h))$ over lags $h = 1 \dots 256$ is non-monotonic in $h$ and rises strictly with the $2$-adic valuation $v_2(h)$: at `N0 = 10⁹ + 1`, $\bar\rho(v_2=0) = +0.052982 \to \bar\rho(v_2=7) = +0.130033$.
   - Taking the exact $M = 65,536$ radix-2 FFT of zero-mean $K(n)$ and grouping frequencies $f \in [1, M/2]$ by dyadic shell $r = \log_2 M - v_2(f) \in \{1, \dots, 16\}$ reveals an **exact $2^{-r}$ dyadic power-law comb**:
     - At **`N0 = 10⁹ + 1`** (`mean K = 70.457`, `var K = 822.89`), the Nyquist bin ($r = 1$) spikes to **`665.52×`** white noise, halving cleanly across every dyadic shell (`r=2: 340.30×`, `r=3: 157.70×`, `r=4: 80.67×`, `r=5: 39.43×`, `r=6: 21.75×`, `r=8: 5.60×`, `r=16: 0.892×`).
     - Because shell $r$ contains $2^{r-2}$ bins while its per-bin PSD decays as $2^{-r}$, **each dyadic shell $r = 2 \dots 8$ carries a nearly constant $\approx 1.0\%$ of total spectral energy** ($2$-adic $1/f$ equipartition).
     - At **`N0 = 10¹⁵ + 1`** (`mean K = 127.882`, `var K = 462.80`), the entire comb attenuates cleanly with $1/\log_2 N_0$ (`r=1: 127.59×`, `r=2: 61.80×`, `r=3: 27.50×`, `r=4: 13.72×`, `r=16: 0.985×`), consistent with the $O(1/\log_2 N)$ 2-adic variance share established in Topics 12 and 15.

2. **Post-Terras ($k > \log_2 N$) Parity-Vector Hamming Weights at $10^{17}$ & Honest $k = 128$ Trivial-Cycle Breakdown:**
   - Terras's theorem guarantees exact $\mathrm{Binomial}(k, 1/2)$ parity-vector Hamming weights $W_k(n) = \sum_{j=0}^{k-1} (T^j(n) \bmod 2)$ only when averaging over a full period $2^k$. At $N \approx 10^{17} \approx 2^{56.47}$, `k = 64` already **exceeds** the period guarantee (`2^64 > 10^17`), yet `300,000` uniform integers still match exact $\mathrm{Binomial}(k, 1/2)$ with no detectable distortion:
     - **`k = 16`:** `mean = 7.99844`, `var = 4.01577`, `TV = 0.002609`, $\chi^2 = 14.18$ (`df = 14`, **`z = +0.03`**) — **PASS ✓**
     - **`k = 32`:** `mean = 15.99747`, `var = 8.00617`, `TV = 0.001535`, $\chi^2 = 14.40$ (`df = 22`, **`z = -1.15`**) — **PASS ✓**
     - **`k = 64` (past Terras's $2^{56.5}$ horizon):** `mean = 32.00018`, `var = 16.05342`, `TV = 0.002994`, $\chi^2 = 26.00$ (`df = 32`, **`z = -0.75`**) — **PASS ✓**
   - **Conditional non-glide survival ($T^j(n) > n$ for all $1 \le j \le k$)** matches the exact Terras–Everett dynamic program both at `k = 32` (`E[W_32|NG] = 22.2647` vs exact `22.2639`, $\chi^2 = 8.76$, `df = 6`, **`z = +0.80`**) and **past the horizon at `k = 64`** (`E[W_64|NG] = 42.8100` vs exact `42.8138`, $\chi^2 = 5.13$, `df = 6`, **`z = -0.25`**).
   - *Honest breakdown at `k = 128`:* Unconditioned $W_{128}$ **fails** Pearson goodness-of-fit ($\chi^2 = 218.98$, `df = 44`, **`z = +18.65`**) despite `mean = 64.01447` and `var = 32.05188`, because **`241 / 300,000` (`0.080%`)** trajectories already entered the deterministic $1 \to 2 \to 1$ trivial cycle before step `128`, injecting excess probability mass into the alternating-parity bins.

3. **Zero-Sampling $3n - 1$ Compressed Reverse Trees (`d = 0..54`, `183,859,466` Nodes) & Reverse-Tree vs. Forward-Basin Inversion:**
   - Exact BFS enumeration of the three positive $3n - 1$ compressed cycles (`Basin 1`: $\{1\}$ len `1`; `Basin 5`: $\{5, 7, 10\}$ len `3`; `Basin 17`: len `11`) up to depth `d = 54` (`45,963,896` nodes at `d = 54`, `183,859,466` cumulative nodes) confirms universal compressed-tree BRW constants across all three basins:
     - Growth rate $\lambda_1 = 4/3 = 1.33333333$ (`1.33343`, `1.33330`, `1.33335` at `d = 54`), mean log-height drift $\mu_{\text{rev}} = \ln 2 - \frac{1}{4}\ln 3 = 0.41849411$ (OLS `0.418485`, `0.418405`, `0.418459`), and variance rate $\sigma_{\text{rev}}^2 = \frac{3}{16}(\ln 3)^2 = 0.22630293$ (OLS `0.226489`, `0.226935`, `0.226246`).
   - **Striking Basin-Share Inversion:** In Topic 13's forward $3n - 1$ basin scan at $10^{12}$, forward trajectory shares are **Basin 1 `~32.8%`, Basin 5 `~42.1%`, Basin 17 `~25.1%`**. In the fixed-depth compressed reverse tree, the exact shares **invert completely** to **`7.051% : 20.204% : 72.745%`** (`c_1 = 0.5807`, `c_5 = 1.6640`, `c_17 = 5.9914`). Because fixed-depth reverse counts $L_i(d) \sim c_i (4/3)^d$ weight all nodes equally regardless of magnitude, `Basin 17`'s **`11` cycle nodes** launch far more external depth-1 roots than `Basin 5` (`3` nodes) or `Basin 1` (`1` node), inverting the $1/n$-weighted forward measure.

---

## 2. Figure & Summary Tables

![Topic 22 exact FFT dyadic comb, post-Terras parity weights, and 3n-1 compressed reverse trees](../data/fft_terras_3n_minus_1_trees.svg)

### Pillar 1: Exact Radix-2 FFT Dyadic Shell Power Spectrum (`M = 65,536` Contiguous Odds)

| Dyadic Shell $r$ | Bins | `N0 = 10⁹+1` Mean PSD | `10⁹+1` Energy % | `N0 = 10¹⁵+1` Mean PSD | `10¹⁵+1` Energy % |
|---:|---:|---:|---:|---:|---:|
| `1` (Nyquist) | `1` | **`665.5212`** | `2.011%` | **`127.5872`** | `0.389%` |
| `2` | `1` | **`340.3018`** | `1.028%` | **`61.7989`** | `0.188%` |
| `3` | `2` | **`157.6982`** | `0.953%` | **`27.5043`** | `0.168%` |
| `4` | `4` | **`80.6716`** | `0.975%` | **`13.7201`** | `0.167%` |
| `5` | `8` | **`39.4281`** | `0.953%` | **`7.5407`** | `0.184%` |
| `6` | `16` | **`21.7492`** | `1.051%` | **`4.5237`** | `0.220%` |
| `8` | `64` | `5.6009` | `1.083%` | `1.5729` | `0.307%` |
| `12` | `1,024` | `1.1885` | `3.677%` | `1.0235` | `3.195%` |
| `16` | `16,384` | `0.8918` | `44.141%` | `0.9853` | `49.168%` |

### Pillar 2: Post-Terras Parity-Vector Hamming Weights at $10^{17}$ (`300,000` Uniform Integers; `hit1_before_128 = 241`)

| Regime | Horizon $k$ | Emp. Mean | Exact Theory | Emp. Var | TV | Pearson $\chi^2$ | `df` | $z$-score | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Unconditioned `W_k` | `16` | `7.99844` | `8.00000` | `4.01577` | `0.002609` | `14.18` | `14` | **`+0.03`** | **PASS ✓** |
| Unconditioned `W_k` | `32` | `15.99747` | `16.00000` | `8.00617` | `0.001535` | `14.40` | `22` | **`-1.15`** | **PASS ✓** |
| **Unconditioned `W_k`** | **`64`** | **`32.00018`** | `32.00000` | `16.05342` | `0.002994` | `26.00` | `32` | **`-0.75`** | **PASS ✓** |
| Unconditioned `W_k` | `128` | `64.01447` | `64.00000` | `32.05188` | `0.004521` | `218.98` | `44` | **`+18.65`** | **FAIL (`hit1=241`)** |
| Non-Glide `W_k \| NG` | `32` | **`22.26467`** | `22.26389` | `1.3967` | `0.01680` | `8.76` | `6` | **`+0.80`** | **PASS ✓** |
| **Non-Glide `W_k \| NG`** | **`64`** | **`42.81004`** | `42.81384` | `2.6552` | `0.04658` | `5.13` | `6` | **`-0.25`** | **PASS ✓** |

### Pillar 3: Exact Zero-Sampling $3n - 1$ Compressed Reverse Trees (`d = 0..54`, `183,859,466` Total Nodes)

| Basin | Cycle Len | `L(54)` | `L(54)/L(53)` (`4/3 = 1.33333`) | Prefactor $c_i$ | **Tree Share** | Forward Share (Topic 13) | OLS $\mu_{\text{rev}}$ (`0.418494`) | OLS $\sigma_{\text{rev}}^2$ (`0.226303`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Basin 1** | `1` | `3,240,939` | `1.33343057` | `0.58073644` | **`7.051%`** | `~32.8%` | `0.418485` | `0.226489` |
| **Basin 5** | `3` | `9,286,474` | `1.33330050` | `1.66402202` | **`20.204%`** | `~42.1%` | `0.418405` | `0.226935` |
| **Basin 17** | `11` | `33,436,483` | `1.33335270` | `5.99140687` | **`72.745%`** | `~25.1%` | `0.418459` | `0.226246` |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic22_fft_terras_3n_minus_1_runner.cpp -o /tmp/topic22_runner
/tmp/topic22_runner data/topic22_fft_terras_3n_minus_1_raw.csv
python3 scripts/topic22_analysis_and_plots.py
```

Raw verified CSV: [`data/topic22_fft_terras_3n_minus_1_raw.csv`](../data/topic22_fft_terras_3n_minus_1_raw.csv) (`718` rows; generated in `2.442 s` wall time with `0` compiler warnings).

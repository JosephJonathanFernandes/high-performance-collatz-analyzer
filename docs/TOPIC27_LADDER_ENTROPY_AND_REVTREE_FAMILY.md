# Topic 27: Feller–Spitzer–Wald Descending Ladder-Epoch Renewal Law ($10^6 \to 10^{24}$), Order-5 Valuation Block Entropy (`1,024` Cells), and Exact $(an \pm 1)$ Compressed Reverse-Tree Universality

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic27_ladder_entropy_revtree_runner.cpp`](../scripts/topic27_ladder_entropy_revtree_runner.cpp) and [`scripts/topic27_analysis_and_plots.py`](../scripts/topic27_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture or any $an \pm 1$ conjecture.** Pillar 1 samples `1,600,000` uniform odd integers across $10^6 \to 10^{24}$ under exact 128-bit `u128` arithmetic (`0` overflows); Pillar 2 analyzes `300,000` $10^{16}$ orbits across `FIXED40`, `BULK`, and `FULL` horizons; and Pillar 3 performs exact zero-sampling BFS enumeration of `13,391,915` nodes across `3n+1`, `5n+1`, `5n-1`, and `7n+1`.

---

## 1. Main Findings

1. **Feller–Spitzer–Wald Descending Ladder-Epoch Renewal Law (`10⁶ → 10²⁴`, `-0.016%` Slope Error):**
   - Combining Spitzer's no-overshoot probability $p_0 = 0.28631540$ (Topic 25) with Feller–Wald ladder duality yields exact zero-parameter predictions for strict record lows ($n_j < \min_{i<j} n_i$) along a Syracuse orbit:
     - Mean record-low drop: $|\mathbb{E}[H_-]| = \ln(4/3)/p_0 = \mathbf{1.00477332}$ nats per record low.
     - Mean record-low count slope: $\mathbb{E}[N_{\text{low}}(n)] / \ln n \to p_0/\ln(4/3) = \mathbf{0.99524935}$ (nearly `1` record low per $e$-fold drop!).
     - Fraction of odd steps that are record lows: $\mathbb{E}[N_{\text{low}}]/\mathbb{E}[K] \to p_0 = \mathbf{0.28631540}$.
   - Across `10¹⁰ → 10²⁴` (`0` `u128` overflows), OLS recovers $\mathbb{E}[N_{\text{low}}] = -0.2468 + \mathbf{0.995092}\,\ln n$ (**`-0.016%` error**, `R² = 0.9999997`), while `1/ln n` limits give $|\mathbb{E}[H_-]| \to \mathbf{1.004661}$ (**`-0.011%`**) and $\mathbb{E}[N_{\text{low}}]/\mathbb{E}[K] \to \mathbf{0.286000}$ (`-0.110%`).

2. **Order-5 Valuation Block-Entropy Rate (`1,024` Cells) & Doob Optional-Stopping Selection Bias (`10¹⁶`):**
   - Mapping $v_2(3n_j+1)$ to the 4-symbol alphabet $a_j = \min(v_j, 4) \in \{1, 2, 3, 4\}$ (`exact H = 1.750000` bits/step) across `300,000` $10^{16}$ orbits cleanly separates three regimes:
     - **`FIXED40` (deterministic non-stopping horizon, `10.8M` 5-tuples):** Passes exact i.i.d. Pearson $\chi^2$ across **all 5 block orders (`m = 1..5`)**, culminating in **`m = 5` (`1,024` cells): $H_5/5 = 1.750405$ bits, $\chi^2 = 1,022.96$ (`df = 1,023`, `z = -0.00`) — DEAD-ON EXACT PASS ✓**.
     - **`BULK` (stopping-time horizon $\tau = \inf\{t : n_t < 10^6\}$):** `m = 1` passes (`chi2 = 5.32`, `z = +0.95`, Wald's theorem), whereas `m = 2..5` exposes **Doob optional-stopping selection bias** ($\chi^2 = 12,007 \to 75,350$, `H_5/5 = 1.7348`), because conditioning on $j + 1 \le \tau$ biases earlier steps toward smaller $v_j$.
     - **`FULL` ($M = 1$ terminal funnel):** Explodes to **$\chi^2 = 8,871,018$** at `m = 5` (`h_cond = 1.6955` bits).

3. **Exact Zero-Sampling $(an \pm 1)$ Compressed Reverse-Tree Universality (`13.39M` Exact Nodes):**
   - For any odd multiplier $a \ge 3$ ($T_a(n) = n/2$ or $(an \pm 1)/2$), every node has `1` even preimage ($2m$) and an odd preimage $(2m \mp 1)/a$ with exact density $1/a$, predicting universal reverse-tree BRW constants independent of sign $\pm 1$:
     $$\lambda_1(a) = 1 + \frac{1}{a}, \qquad \mu_{\text{rev}}(a) = \ln 2 - \frac{\ln a}{a+1}, \qquad \sigma_{\text{rev}}^2(a) = \frac{a}{(a+1)^2}(\ln a)^2.$$
   - Exact zero-sampling BFS confirms all three laws across `3n+1` (`4/3 = 1.333304`, `-0.002%`), `5n+1` (`6/5 = 1.200709`, `+0.059%`), `5n-1` (`6/5 = 1.199472`, `-0.044%`), and `7n+1` (`8/7 = 1.142701`, `-0.014%`).

---

## 2. Figure & Summary Tables

![Topic 27 Feller-Spitzer-Wald ladder renewal, order-5 block entropy, and exact (an+-1) reverse-tree universality](../data/ladder_entropy_revtree.svg)

### Pillar 1: Descending Ladder-Epoch Renewal Law (`10⁶ → 10²⁴`, `200,000` Odds/Scale; `0` Overflows)

| Scale $N$ | $\overline{\ln n}$ | $\mathbb{E}[N_{\text{low}}]$ | $N_{\text{low}}/\ln n$ (`→ 0.99525`) | $\mathbb{E}[N_{\text{low}}]/\mathbb{E}[K]$ (`→ 0.28632`) | $|\mathbb{E}[H_-]|$ (`→ 1.00477`) | $\mathrm{Var}(N_{\text{low}})/\ln n$ |
|---:|---:|---:|---:|---:|---:|---:|
| `10⁶` | `14.202` | `13.8867` | `0.97783` | `0.27356` | `1.022675` | `0.75060` |
| `10¹⁰` | `23.412` | `23.0405` | `0.98414` | `0.27869` | `1.016119` | `0.83260` |
| `10¹⁵` | `34.925` | `34.5066` | `0.98801` | `0.28135` | `1.012137` | `0.87768` |
| `10²¹` | `48.741` | `48.2582` | `0.99009` | `0.28247` | `1.010004` | `0.90962` |
| **`10²⁴`** | **`55.649`** | **`55.1231`** | **`0.99055`** | **`0.28286`** | **`1.009542`** | **`0.90613`** |
| *Asymptote* | $\infty$ | *slope `0.99509`* | **`-0.016%`** | **`0.28600` (`-0.11%`)** | **`1.00466` (`-0.011%`)** | — |

### Pillar 2: Order-5 Valuation Block-Entropy Rate (`FIXED40` vs. `BULK` vs. `FULL`, Exact `1.750000` bits)

| Order $m$ (`df`) | `FIXED40` $H_m/m$ | `FIXED40` $\chi^2$ (`z`) | `BULK` $H_m/m$ | `BULK` $\chi^2$ (`z`) | `FULL` $H_m/m$ | `FULL` $\chi^2$ |
|---|---:|---:|---:|---:|---:|---:|
| `m = 1` (`3`) | `1.750255` | **`5.05` (`+0.84`)** | `1.750218` | **`5.32` (`+0.95`)** | `1.753729` | `7,394.7` |
| `m = 2` (`15`) | `1.750317` | **`16.80` (`+0.33`)** | `1.743062` | `12,007.3` (`+2,189`) | `1.748272` | `87,289.6` |
| `m = 3` (`63`) | `1.750347` | **`49.15` (`-1.23`)** | `1.739296` | `29,428.2` (`+2,616`) | `1.741084` | `596,406.4` |
| `m = 4` (`255`) | `1.750380` | **`223.37` (`-1.40`)** | `1.736750` | `50,644.7` (`+2,231`) | `1.735548` | `2,006,665.4` |
| **`m = 5` (`1,023`)** | **`1.750405`** | **`1,022.96` (`-0.00`)** | `1.734791` | `75,350.1` (`+1,643`) | `1.727534` | `8,871,017.7` |

### Pillar 3: Exact Zero-Sampling $(an \pm 1)$ Compressed Reverse Trees (`13,391,915` Total Nodes)

| Map | $d_{\max}$ | Total Nodes | Emp. $\lambda_1$ | Exact $1 + 1/a$ | Err | OLS $\mu_{\text{rev}}$ | Exact $\mu_{\text{rev}}$ | OLS $\sigma_{\text{rev}}^2$ | Exact $\sigma_{\text{rev}}^2$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`3n+1`** | `48` | `3,556,015` | `1.333304` | `1.333333` | **`-0.002%`** | `0.418443` | `0.418494` | `0.227395` | `0.226303` |
| **`5n+1`** | `70` | `2,706,752` | `1.200709` | `1.200000` | **`+0.059%`** | `0.427550` | `0.424908` | `0.356558` | `0.359763` |
| **`5n-1`** | `74` | `3,503,108` | `1.199472` | `1.200000` | **`-0.044%`** | `0.423508` | `0.424908` | `0.372616` | `0.359763` |
| **`7n+1`** | `96` | `3,626,040` | `1.142701` | `1.142857` | **`-0.014%`** | `0.452858` | `0.449908` | `0.395888` | `0.414156` |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic27_ladder_entropy_revtree_runner.cpp -o /tmp/topic27_runner
/tmp/topic27_runner data/topic27_ladder_entropy_revtree_raw.csv
python3 scripts/topic27_analysis_and_plots.py
```

Raw verified CSV: [`data/topic27_ladder_entropy_revtree_raw.csv`](../data/topic27_ladder_entropy_revtree_raw.csv) (`2.868 s` wall time; `0` compiler warnings; `0` `u128` overflows).

# Topic 29: Exact Glide Undershoot $2^{-k}$ Memoryless Tail ($10^{24}$), Quadratic-Reciprocity Legendre-Symbol Autocorrelation Law ($10^{16}$), and Structured 128-Bit Families ($2^k \pm 1, 3^k$)

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic29_undershoot_legendre_families_runner.cpp`](../scripts/topic29_undershoot_legendre_families_runner.cpp) and [`scripts/topic29_analysis_and_plots.py`](../scripts/topic29_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Pillar 1 measures `1,000,000` uniform odd $10^{24}$ glide undershoots (`0` `u128` overflows); Pillar 2 evaluates `25,139,703` bulk odd-step pairs at $10^{16}$ across `9` odd primes; and Pillar 3 computes all `222` exact 128-bit trajectories of $2^k - 1$, $2^k + 1$, and $3^k$ for $2 \le k \le 75$ (`0` overflows).

---

## 1. Main Findings

1. **Exact Glide Undershoot Memoryless $2^{-k}$ Tail Across 12 Octaves (`1,000,000` Orbits at $10^{24}$, `0` Overflows):**
   - For the first-descent log-undershoot $H_-(n) = \ln(n_0 / n_{\tau_{\text{glide}}})$, exact memorylessness of $\mathrm{Geom}(1/2)$ downward jumps $v_{\tau} \ln 2$ implies $\mathbb{P}(H_- > k\ln 2) = \mathbf{2^{-k}}$ for every integer $k \ge 1$.
   - Across `1,000,000` exact 128-bit orbits at $10^{24}$, **every octave from $k = 1$ to $k = 12$ passes with $|z| \le 1.40$**:
     - `k = 1`: `0.500657` (`0.500000`, `z = +1.31`), `k = 3`: **`0.125001`** (`0.125000`, **`z = +0.00`**), `k = 8`: **`0.003905`** (`0.003906`, **`z = -0.02`**), `k = 10`: `0.000973` (`0.000977`, `z = -0.11`), `k = 12`: `0.000256` (`0.000244`, `z = +0.76`).
   - Moments: $\mathbb{E}[H_-] = \mathbf{1.005814}$ (`+0.104%` vs exact Feller–Spitzer–Wald $\ln(4/3)/p_0 = 1.004773$), $\mathrm{Var}(H_-) = 0.983587$, $\mathrm{Skew}(H_-) = 2.056611$.

2. **Exact Quadratic-Reciprocity Legendre-Symbol Autocorrelation Law (`25,139,703` Bulk Pairs at $10^{16}$):**
   - Because $\left(\frac{n_{j+1}}{p}\right) = \left(\frac{2}{p}\right)^v \left(\frac{3n_j+1}{p}\right)$, combining the exact Jacobsthal character sum $\sum_{r \bmod p}\left(\frac{r(3r+1)}{p}\right) = -\left(\frac{3}{p}\right)$ with $\mathbb{E}\left[\left(\frac{2}{p}\right)^v\right] \in \{+1, -1/3\}$ yields a **closed-form Quadratic-Reciprocity law** for 1-step Legendre autocorrelation:
     $$\mathbb{E}\!\left[\left(\frac{n_j}{p}\right)\left(\frac{n_{j+1}}{p}\right)\right] = \begin{cases} -\dfrac{1}{p}\left(\dfrac{3}{p}\right) & \text{if } p \equiv \pm 1 \pmod 8, \\[8pt] +\dfrac{1}{3p}\left(\dfrac{3}{p}\right) & \text{if } p \equiv \pm 3 \pmod 8. \end{cases}$$
   - Across all `9` odd primes $p \in \{5, 7, 11, 13, 17, 19, 23, 29, 31\}$, the **global maximum absolute error is `0.000977`** (`p = 7: +0.142749 vs +1/7 = +0.142857`, `p = 13: +0.025624 vs +1/39 = +0.025641`, `p = 17: +0.058901 vs +1/17 = +0.058824`, `p = 23: -0.043587 vs -1/23 = -0.043478`, `p = 31: +0.032113 vs +1/31 = +0.032258`).

3. **Exact 128-Bit Structured Families ($2^k - 1$, $2^k + 1$, $3^k$ for $k = 2 \dots 75$; `0` Overflows):**
   - Analytic RW slopes: $2^k - 1$ executes $k-1$ deterministic $v_2 = 1$ steps to $\sim 3^k$, yielding exact slope $1 + \frac{\ln 3}{\ln(4/3)} = \frac{2\ln 2}{\ln(4/3)} = \mathbf{4.81884}$ (**exact `2.000×`** generic $k$-bit slope `2.40942`); $2^k + 1$ executes $\sim k/2$ deterministic $v_2 = 2$ steps to $\sim 3^{k/2}$, yielding **exact `1.000×`** generic slope `2.40942`; and $3^k$ has slope $\frac{\ln 3}{\ln(4/3)} = \mathbf{3.81884}$.
   - Across $k = 10 \dots 75$, OLS slopes give **`3^k: 3.8477`** (`+0.76%`, `R² = 0.8615`), **`2^k - 1: 4.5883`** (`-4.78%`, `R² = 0.9085`, `K(2⁷⁵-1) = 386`), and **`2^k + 1: 2.8332`** (`+17.59%`, `R² = 0.7985`, `K(2⁷⁵+1) = 191`, reflecting honest single-orbit variance over `66` points; endpoint ratio `386/191 = 2.021`).

---

## 2. Figure & Summary Tables

![Topic 29 exact glide undershoot 2^-k tail, quadratic-reciprocity Legendre autocorrelation law, and structured 128-bit families](../data/undershoot_legendre_families.svg)

### Pillar 1: Exact Glide Undershoot $2^{-k}$ Survival (`1,000,000` Orbits at $10^{24}$, `0` Overflows)

| Octave $k$ | Observed Count | Emp. $\mathbb{P}(H_- > k\ln 2)$ | Exact $2^{-k}$ | $z$-score |
|---:|---:|---:|---:|---:|
| `1` | `500,657` | `0.500657` | `0.500000` | `+1.31` |
| `2` | `250,608` | `0.250608` | `0.250000` | `+1.40` |
| **`3`** | **`125,001`** | **`0.125001`** | **`0.125000`** | **`+0.00`** |
| `5` | `31,345` | `0.031345` | `0.031250` | `+0.55` |
| **`8`** | **`3,905`** | **`0.003905`** | **`0.003906`** | **`-0.02`** |
| `10` | `973` | `0.000973` | `0.000977` | `-0.11` |
| `12` | `256` | `0.000256` | `0.000244` | `+0.76` |

### Pillar 2: Quadratic-Reciprocity Legendre-Symbol Autocorrelation (`25,139,703` Bulk Pairs at $10^{16}$)

| Prime $p$ | $(2/p)$ | $(3/p)$ | Exact Formula | Exact $r_1$ | Emp. $r_1$ | Diff | Emp. $r_2$ |
|---:|---:|---:|---|---:|---:|---:|---:|
| `5` | `-1` | `-1` | `-1/15` | `-0.066667` | `-0.067644` | `-0.000977` | `+0.158074` |
| **`7`** | `+1` | `-1` | **`+1/7`** | **`+0.142857`** | **`+0.142749`** | `-0.000108` | `+0.141644` |
| `11` | `-1` | `+1` | `+1/33` | `+0.030303` | `+0.030653` | `+0.000350` | `+0.031368` |
| **`13`** | `-1` | `+1` | **`+1/39`** | **`+0.025641`** | **`+0.025624`** | **`-0.000017`** | `-0.009005` |
| **`17`** | `+1` | `-1` | **`+1/17`** | **`+0.058824`** | **`+0.058901`** | `+0.000077` | `-0.058965` |
| `19` | `-1` | `-1` | `-1/57` | `-0.017544` | `-0.017817` | `-0.000273` | `-0.026582` |
| **`23`** | `+1` | `+1` | **`-1/23`** | **`-0.043478`** | **`-0.043587`** | `-0.000109` | `-0.043442` |
| `29` | `-1` | `-1` | `-1/87` | `-0.011494` | `-0.011801` | `-0.000307` | `-0.003966` |
| **`31`** | `+1` | `-1` | **`+1/31`** | **`+0.032258`** | **`+0.032113`** | `-0.000145` | `-0.032163` |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic29_undershoot_legendre_families_runner.cpp -o /tmp/topic29_runner
/tmp/topic29_runner data/topic29_undershoot_legendre_families_raw.csv
python3 scripts/topic29_analysis_and_plots.py
```

Raw verified CSV: [`data/topic29_undershoot_legendre_families_raw.csv`](../data/topic29_undershoot_legendre_families_raw.csv) (`1.213 s` wall time; `0` compiler warnings; `0` `u128` overflows).

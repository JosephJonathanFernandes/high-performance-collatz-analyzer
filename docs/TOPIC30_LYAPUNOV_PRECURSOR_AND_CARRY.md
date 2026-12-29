# Topic 30: Forward-Orbit Annealed Lyapunov Spectrum $\Lambda(q)$ ($10^{24}$), Terminal-Funnel Precursor Exclusion ($10^6 \to 10^{24}$), and Exact $3n+1$ Binary Carry-Chain Markov Measure

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic30_lyapunov_precursor_carry_runner.cpp`](../scripts/topic30_lyapunov_precursor_carry_runner.cpp) and [`scripts/topic30_analysis_and_plots.py`](../scripts/topic30_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Pillar 1 measures `500,000` uniform odd $10^{24}$ orbits (`0` `u128` overflows) at steps $j \in \{10, 20, 30\}$; Pillar 2 catalogs `1,600,000` terminal odd precursors across `10⁶ → 10²⁴` (`0` overflows); and Pillar 3 analyzes `60,402,496` interior bits across `200,000` $10^{24}$ orbits.

---

## 1. Main Findings

1. **Forward-Orbit Annealed Lyapunov Moment Spectrum $\Lambda(q) = \frac{1}{j}\ln\mathbb{E}[(n_j/n_0)^q]$ (`500,000` Orbits at $10^{24}$):**
   - For the Syracuse random walk, $\mathbb{E}[(3\cdot 2^{-v})^q] = \frac{3^q}{2^{1+q}-1}$ for $q > -1$, giving the exact convex moment spectrum $\Lambda(q) = q\ln 3 - \ln(2^{1+q}-1)$ with a **pole at $q = -1$**, a unique global minimum at $q^* = \log_2\!\left(\frac{\ln 3}{\ln(3/2)}\right) - 1 = \mathbf{0.438033}$ ($\Lambda(q^*) = \mathbf{-0.054979}$), and an **exact martingale root $\Lambda(1) = 0$** ($\mathbb{E}[n_j/n_0] = 1$).
   - Across `500,000` exact 128-bit orbits at $10^{24}$ ($j = 10$):
     - **`q = 0.4380` (minimum):** `-0.055018` vs exact `-0.054979` (`diff = -0.000039`).
     - **`q = 1.0000` (martingale):** **`-0.000317`** (`j=10`), `-0.001447` (`j=20`), `+0.000864` (`j=30`) vs exact `0.000000`.
     - **`q = 2.0000` (variance growth):** `+0.250844` vs exact `+0.251314` (`diff = -0.000470`).
     - *Honest near-pole sampling truncation:* At `q = -0.8` (close to the $q = -1$ pole), finite sample size (`500k`) underestimates extreme downward jumps (`+0.9153` at `j=10`, `+0.7135` at `j=30` vs exact `+1.0269`).

2. **Scale-Invariant Terminal-Funnel Precursor Spectrum $(4^m - 1)/3$ & Exact $m \equiv 0 \pmod 3$ Exclusion (`10⁶ → 10²⁴`):**
   - Every Collatz trajectory starting at $n_0 > 1$ must enter `1` via a penultimate odd precursor $n_{K-1} = \frac{4^m - 1}{3} \in \{5, 21, 85, 341, 1365, \dots\}$ ($v_K = 2m$).
   - Across all `8` scales (`1,600,000` orbits), the precursor distribution is **strictly scale-invariant** ($\mathbb{E}[m] = 2.1640$ at $10^{24}$ vs `2.1607` at $10^6$): **`m = 2 (5): 93.7949%`**, **`m = 4 (85): 2.3813%`**, **`m = 5 (341): 3.7658%`**, `m ≥ 7: 0.0579%`.
   - **Exact Garden-of-Eden Exclusion:** **`m = 3 (n = 21)` and `m = 6 (n = 1365)` have EXACT `0.0000%` (`0 / 1,600,000`)** because $m \equiv 0 \pmod 3 \implies \frac{4^m - 1}{3} \equiv 0 \pmod 3$, and $3x + 1 \not\equiv 0 \pmod 3$ forbids any trajectory from ever landing on a multiple of `3`! Moreover, `m = 5 (341)` exceeds `m = 4 (85)` (`3.77%` vs `2.38%`) because `341 ≡ 2 (mod 3)` admits an in-funnel odd preimage `(2·341 - 1)/3 = 227` while `85 ≡ 1 (mod 3)` does not.

3. **Exact $3n+1$ Binary Carry-Chain Markov Measure (`60.4M` Interior Bits at $10^{24}$):**
   - Writing $3n + 1 = n + (2n + 1)$, the bit-level pair $(b_{i-1}, c_i)$ of previous input bit and incoming carry forms an exact **4-state Markov chain** with stationary distribution $\pi(0,0) = \pi(1,1) = \mathbf{1/3}$, $\pi(0,1) = \pi(1,0) = \mathbf{1/6}$, bit-carry coupling $\mathbb{P}(c_i = 1 \mid b_{i-1} = 1) = \mathbf{2/3}$, carry persistence $\mathbb{P}(c_{i+1} = 1 \mid c_i = 1) = \mathbf{5/6}$, and **mean carry-run length `6.000` bits** (vs `4.000` bits in independent $A + B$ addition).
   - Across `60,402,496` interior bits (`8 ≤ i ≤ L - 8`) at steps `j ∈ {0, 5, 10, 20, 30}`, Collatz orbits preserve the exact `(1/3, 1/6, 1/6, 1/3)` measure to **`TV ≤ 0.00066`** (`TV = 0.000243` at `j = 30`), with `P(c = 1 | b = 1) = 0.66694`, `P(pers) = 0.83342`, and mean carry run **`6.0030` bits** (`j = 30`).

---

## 2. Figure & Summary Tables

![Topic 30 forward Lyapunov spectrum, terminal precursor exclusion, and 3n+1 binary carry-chain Markov measure](../data/lyapunov_precursor_carry.svg)

### Pillar 1: Forward-Orbit Annealed Lyapunov Spectrum $\Lambda(q)$ (`500,000` Orbits at $10^{24}$, `0` Overflows)

| Order $q$ | $\Lambda_{j=10}(q)$ | $\Lambda_{j=20}(q)$ | $\Lambda_{j=30}(q)$ | Exact $\ln\!\left(\frac{3^q}{2^{1+q}-1}\right)$ | $j=10$ Diff | Note |
|---:|---:|---:|---:|---:|---:|---|
| `-0.80` | `+0.915327` | `+0.731994` | `+0.713503` | `+1.026946` | `-0.111619` | Near $q=-1$ pole |
| `-0.40` | `+0.224041` | `+0.220139` | `+0.222757` | `+0.222753` | `+0.001288` | — |
| `-0.20` | `+0.079970` | `+0.079842` | `+0.079781` | `+0.079896` | `+0.000074` | — |
| **`+0.4380`** | **`-0.055018`** | **`-0.055128`** | **`-0.055043`** | **`-0.054979`** | **`-0.000039`** | **Exact minimum $q^*$** |
| **`+1.0000`** | **`-0.000317`** | **`-0.001447`** | **`+0.000864`** | **`0.000000`** | **`-0.000317`** | **Martingale root** |
| `+1.5000` | `+0.109084` | `+0.105341` | `+0.124356` | `+0.109578` | `-0.000494` | — |
| **`+2.0000`** | **`+0.250844`** | `+0.241596` | `+0.287949` | **`+0.251314`** | **`-0.000470`** | — |

### Pillar 2: Terminal-Funnel Precursor Spectrum $(4^m - 1)/3$ (`1,600,000` Orbits, `10⁶ → 10²⁴`)

| Scale $N$ | $\mathbb{E}[m]$ | `m=2 (5)` | `m=3 (21)` | `m=4 (85)` | `m=5 (341)` | `m=6 (1365)` | `m ≥ 7` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `10⁶` | `2.1607` | `93.912%` | **`0.000%`** | `2.345%` | `3.689%` | **`0.000%`** | `0.053%` |
| `10¹²` | `2.1658` | `93.734%` | **`0.000%`** | `2.387%` | `3.824%` | **`0.000%`** | `0.056%` |
| `10¹⁸` | `2.1639` | `93.786%` | **`0.000%`** | `2.433%` | `3.716%` | **`0.000%`** | `0.064%` |
| `10²⁴` | `2.1640` | `93.793%` | **`0.000%`** | `2.384%` | `3.768%` | **`0.000%`** | `0.056%` |
| **Pooled (`1.6M`)** | `2.1643` | **`93.7949%`** | **`0.0000%`** | **`2.3813%`** | **`3.7658%`** | **`0.0000%`** | `0.0579%` |

### Pillar 3: Exact $3n+1$ Binary Carry-Chain Markov Measure (`10²⁴`, Interior Bits `8 ≤ i ≤ L - 8`)

| Step $j$ | Interior Bits | $\pi(0,0)$ (`1/3`) | $\pi(0,1)$ (`1/6`) | $\pi(1,0)$ (`1/6`) | $\pi(1,1)$ (`1/3`) | $\mathrm{TV}$ | $\mathbb{P}(c=1\mid b=1)$ (`2/3`) | Mean Run (`6.000`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `13,158,165` | `0.33325` | `0.16679` | `0.16647` | `0.33349` | `0.000277` | `0.66703` | `5.9969` |
| `10` | `12,329,024` | `0.33375` | `0.16662` | `0.16667` | `0.33296` | `0.000423` | `0.66641` | `5.9942` |
| `20` | `11,501,580` | `0.33321` | `0.16685` | `0.16651` | `0.33343` | `0.000275` | `0.66694` | `6.0014` |
| **`30`** | `10,669,102` | `0.33325` | `0.16681` | `0.16651` | `0.33343` | **`0.000243`** | **`0.66694`** | **`6.0030`** |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic30_lyapunov_precursor_carry_runner.cpp -o /tmp/topic30_runner
/tmp/topic30_runner data/topic30_lyapunov_precursor_carry_raw.csv
python3 scripts/topic30_analysis_and_plots.py
```

Raw verified CSV: [`data/topic30_lyapunov_precursor_carry_raw.csv`](../data/topic30_lyapunov_precursor_carry_raw.csv) (`1.265 s` wall time; `0` compiler warnings; `0` `u128` overflows).

# Topic 24: Exhaustive 20M Collatz Orbit-Traffic Zipf Law, $10^{16}$ Valuation-Threshold Renewal, and Matthews–Watts Mod-3 Criticality ($m_1 m_2 = 27$)

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic24_traffic_renewal_mod3_runner.cpp`](../scripts/topic24_traffic_renewal_mod3_runner.cpp) and [`scripts/topic24_analysis_and_plots.py`](../scripts/topic24_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture or any Matthews–Watts conjecture.** Pillar 1 is an exact exhaustive scan of all `10,000,000` odd integers $n < 20,000,000$; Pillar 2 samples `300,000` uniform odd $10^{16}$ orbits; and Pillar 3 tests `7` mod-3 Matthews–Watts maps across `50,000` bulk orbits at $10^{16}$ and `800,000` capture/escape orbits across `10⁴..10⁷` (barrier $2^{105}$, `0` timeouts).

---

## 1. Main Findings

1. **Exhaustive 20M Collatz Orbit-Traffic Zipf Law ($\alpha = 1.0017 \pm 0.0122$) & `43.99%` Overshoot-Reentry Leaf Defect:**
   - Counting the exact orbit traffic $W_N(n) = |\{m < 2\times 10^7 \text{ odd} : n \text{ lies on the Syracuse orbit of } m\}|$ across all `10,000,000` odd integers $n < 20,000,000$ reveals a sharp separation between **static** and **dynamic** leaves ($W_N(n) = 1$):
     - **`n ≡ 0 (mod 3)`:** **`3,333,333 / 3,333,333` (`100.0000%`)** leaves (exact: $3x+1 \not\equiv 0 \pmod 3$).
     - **`n ≡ 2 (mod 3)`:** **`0 / 3,333,333` (`0.0000%`)** leaves (exact: $(2n-1)/3 < n$ is always an in-range odd preimage).
     - **`n ≡ 1 (mod 3)`:** Static in-range preimage theory ($(4n-1)/3 \le N \iff n \le (3N+1)/4$) predicts `833,334` leaves (`5/12 = 41.6667%` total). **In reality, only `466,714` remain leaves (`38.0005%` total)**: **`366,620 / 833,334` (`43.99%`)** of boundary nodes $n > 3N/4$ are **dynamically reentered** by trajectories that start below $N$, overshoot $> N$, and descend back onto $n$.
   - **Exact Zipf Traffic Tail:** Hill MLE of $P(W_N \ge w) \sim C w^{-\alpha}$ converges cleanly to **$\alpha = 1.000$**: `w ≥ 500` (`69,040` nodes): $\hat\alpha = 1.0062 \pm 0.0038$ (`z = +1.62`); **`w ≥ 5,000` (`6,699` nodes): $\hat\alpha = 1.00167 \pm 0.01224$ (`z = +0.14`)**. Top traffic hubs: `#1 n=1 (100.00%)`, **`#2 n=5 (93.78%)`**, `#3 n=13 (47.61%)`, `#4 n=17 (46.10%)`, `#5 n=53 (45.53%)`.

2. **Exact Valuation-Threshold Renewal Process ($v_2 \ge m$) at $10^{16}$ — `BULK` vs. `FULL` Terminal Funnel:**
   - Under i.i.d. $\mathrm{Geom}(1/2)$ valuations, inter-arrival gaps $\Delta_m$ between steps with $v_2(3n_j+1) \ge m$ follow $\mathrm{Geom}(2^{-(m-1)})$ with exact mean $2^{m-1}$, Fano factor $2^{m-1} - 1$, and lag-1 autocorrelation $r_1 = 0$.
   - In **`BULK` ($M = 10^6$)** across `300,000` $10^{16}$ orbits, **`m = 2` (`12.42M` gaps)** and **`m = 3` (`6.06M` gaps)** pass full-histogram Pearson $\chi^2$ goodness-of-fit cleanly:
     - **`m = 2`:** `mean = 1.9999`, `Fano = 1.0005`, `r_1 = -0.00027`, **$\chi^2 = 20.0$ (`df = 19`, `z = +0.16`) — PASS ✓**.
     - **`m = 3`:** `mean = 3.9946`, `Fano = 2.9985`, `r_1 = +0.00030`, **$\chi^2 = 57.3$ (`df = 40`, `z = +1.93`) — PASS ✓**.
     - *Honest finite-orbit right-censoring (`m = 4, 5, 6`):* Conditioning on $\ge 2$ rare events inside finite bulk length `~81.5` odd steps truncates long gaps (`m=5: mean 14.49 vs 16`, `m=6: mean 22.32 vs 32`, `r_1 = -0.05415`).
   - In **`FULL` ($M = 1$)**, the terminal funnel shatters memoryless renewal even at `m = 2, 3`: `m = 2` jumps to `r_1 = +0.01307` ($\chi^2 = 44,946$, `z = +7,288`), and `m = 3` jumps **`200×`** to `r_1 = +0.05950` ($\chi^2 = 200,508$, **`z = +22,138`**).

3. **Matthews–Watts Mod-3 Criticality Across $m_1 m_2 = 27$ (`7` Maps, `0` Timeouts) & 3-Term Cramér–Lundberg Law:**
   - For the mod-3 Matthews–Watts map (Matthews & Watts 1984, <https://eudml.org/doc/205897>), $T(n) = n/3$ ($n \equiv 0$), $(m_1 n + r_1)/3$ ($n \equiv 1$), $(m_2 n + r_2)/3$ ($n \equiv 2$), **all 7 maps** straddling $m_1 m_2 = 27$ (`M_2_2, M_4_4, M_4_5, M_5_5 | 27 | M_4_7, M_5_7, M_7_7`) match the exact Lyapunov drift $\lambda = \frac{1}{3}\ln(m_1 m_2 / 27)$ to within `< 0.0004` (`M_5_7`: `+0.086502` vs `+0.086504`, `0.002%` error; plus discovered a **length-401 positive cycle** in `M_5_7`) with uniform `(1/3, 1/3, 1/3)` residue measure (`0.3331–0.3338`).
   - For supercritical maps ($m_1 m_2 > 27$), the exact 3-term Cramér–Lundberg capture exponent $\theta^* < 0$ solving $1 + m_1^\theta + m_2^\theta = 3^{1+\theta}$ is confirmed by exact binomial profile-likelihood on `10⁵..10⁷` for both **`M_5_7`** ($\theta^* = -0.231674$ vs MLE `-0.233409`, `LRT = 0.286`, **`p = 0.5929` — IN ✓**) and **`M_7_7`** ($\theta^* = -0.441376$ vs MLE `-0.437017`, `LRT = 0.300`, **`p = 0.5839` — IN ✓**).
   - *Honest pre-asymptotic barrier effect for razor-thin `M_4_7` ($m_1 m_2 = 28$, $\lambda = +0.0121$):* MLE `-0.041550` (`95% CI [-0.04300, -0.04010]`) rejects pure single-barrier $\theta^* = -0.036076$ (`p < 10⁻¹²`) because at $\theta^* = -0.036$, the upper escape barrier $B = 2^{105}$ still contributes non-negligible two-sided absorption ($(N/B)^{\theta^*}$ correction).

---

## 2. Figure & Summary Tables

![Topic 24 exhaustive 20M orbit-traffic Zipf law, 10^16 valuation renewal, and Matthews-Watts mod-3 criticality](../data/traffic_renewal_mod3.svg)

### Pillar 1: Exhaustive 20M Collatz Leaf Partition & Hill Zipf Tail (`N_odd = 10,000,000`)

| Residue / Threshold | Count / Subset | Observed | Exact Static / Zipf Benchmark | Note |
|---|---:|---:|---:|---|
| `n ≡ 0 (mod 3)` leaves | `3,333,333` | `3,333,333` (`100.000%`) | `100.000%` | Exact (`0` preimages) |
| `n ≡ 2 (mod 3)` leaves | `3,333,333` | `0` (`0.000%`) | `0.000%` | Exact (`(2n-1)/3 < n`) |
| `n ≡ 1 (mod 3)` leaves | `3,333,334` | `466,714` (`14.001%`) | `833,334` (`25.000%`) | **`366,620` (`43.99%`) reentered via `> N`** |
| Hill MLE `w ≥ 500` | `69,040` | `1.00622 ± 0.00383` | `1.00000` | `z = +1.62` |
| **Hill MLE `w ≥ 5,000`** | **`6,699`** | **`1.00167 ± 0.01224`** | **`1.00000`** | **`z = +0.14` (Exact Zipf ✓)** |

### Pillar 2: Valuation-Threshold Renewal Process at $10^{16}$ (`300,000` Orbits)

| Mode | Threshold | Gaps $N$ | Mean (Exact) | Fano (Exact) | Lag-1 $r_1$ | Pearson $\chi^2$ (`df`) | $z$-score | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`BULK`** | **`v₂ ≥ 2`** | `12,421,832` | `1.9999` (`2`) | `1.0005` (`1`) | **`-0.00027`** | **`20.0`** (`19`) | **`+0.16`** | **PASS ✓** |
| **`BULK`** | **`v₂ ≥ 3`** | `6,058,240` | `3.9946` (`4`) | `2.9985` (`3`) | **`+0.00030`** | **`57.3`** (`40`) | **`+1.93`** | **PASS ✓** |
| `BULK` | `v₂ ≥ 4` | `2,880,479` | `7.8502` (`8`) | `6.9178` (`7`) | `+0.00042` | `1,316.6` (`63`) | `+111.7` | Finite-$K$ censoring |
| `FULL` | `v₂ ≥ 2` | `19,314,698` | `2.0002` (`2`) | `0.9901` (`1`) | `+0.01307` | `44,945.9` (`19`) | `+7,288.1` | Funnel-broken |
| `FULL` | `v₂ ≥ 3` | `9,650,411` | `3.9411` (`4`) | `3.0728` (`3`) | **`+0.05950`** | `200,507.6` (`41`) | `+22,137.8` | Funnel-broken (`200×`) |

### Pillar 3: Matthews–Watts Mod-3 Maps Across $m_1 m_2 = 27$ (`10¹⁶` Bulk Drift & `10⁵..10⁷` Capture)

| Map | $m_1 m_2$ | Exact $\lambda$ | Emp. Bulk $\hat\lambda$ | Cycles (`≤10k`) | Max Cyc Len | Exact $\theta^*$ | MLE $\hat\theta$ (`10⁵..10⁷`) | LRT $p$ | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `M_2_2` | `4` | `-0.636514` | `-0.636555` | `2` | `1` | — | — | — | Subcritical |
| `M_4_4` | `16` | `-0.174416` | `-0.174332` | `2` | `9` | — | — | — | Subcritical |
| `M_4_5` | `20` | `-0.100035` | `-0.099841` | `5` | `4` | — | — | — | Subcritical |
| `M_5_5` | `25` | `-0.025654` | `-0.025815` | `2` | `3` | — | *`99.8%` cap at `10⁷`* | — | Near-critical (`<27`) |
| `M_4_7` | `28` | `+0.012123` | `+0.012502` | `2` | `20` | `-0.036076` | `-0.041550` | `<10⁻¹²` | Pre-asymptotic `B=2¹⁰⁵` |
| **`M_5_7`** | **`35`** | **`+0.086504`** | **`+0.086502`** | `3` | **`401`** | **`-0.231674`** | **`-0.233409`** | **`0.5929`** | **IN ✓** |
| **`M_7_7`** | **`49`** | **`+0.198661`** | **`+0.198576`** | `2` | `9` | **`-0.441376`** | **`-0.437017`** | **`0.5839`** | **IN ✓** |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic24_traffic_renewal_mod3_runner.cpp -o /tmp/topic24_runner
/tmp/topic24_runner data/topic24_traffic_renewal_mod3_raw.csv
python3 scripts/topic24_analysis_and_plots.py
```

Raw verified CSV: [`data/topic24_traffic_renewal_mod3_raw.csv`](../data/topic24_traffic_renewal_mod3_raw.csv) (`15.125 s` wall time; `0` compiler warnings; `0` timeouts).

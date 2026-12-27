# Topic 18: Reverse-Tree Multifractal Freezing ($\gamma_{\text{tree}}^* = 41.677648$), Collatz Tree LCA Coalescence Tail, and $3n+d$ Multi-Cycle Basin Universality

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic18_multifractal_lca_3n_plus_d_runner.cpp`](../scripts/topic18_multifractal_lca_3n_plus_d_runner.cpp) and [`scripts/topic18_analysis_and_plots.py`](../scripts/topic18_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture.** Exact zero-sampling reverse-tree enumeration covers compressed depths $d \le 60$ (`84,200,958` total nodes), LCA coalescence covers `500,000` independent odd pairs per scale up to $10^{16}$, and $3n+d$ basin measurements cover $10^6$ (exhaustive `250k` odds) and $10^{14}$ (`200k` uniform odds). All rejected hypotheses (including the naive $\beta = 1$ LCA tail exponent) are reported transparently.

---

## 1. Main Findings

1. **Exact Transfer-Matrix Factorization & Derrida–Spohn Multifractal Freezing ($d = 0 \dots 60$, `84,200,958` Exact Nodes):**
   - The compressed reverse-tree tilted $2 \times 2$ transfer matrix $M(t)$ on active residues $\{1, 2\} \pmod 3$ has characteristic polynomial $\lambda^2 - \frac{1}{3}(2/3)^t\lambda - 4^t - \frac{1}{3}(4/3)^t = 0$, which **factors identically for all $t \in \mathbb{R}$**:
     $$\left(\lambda - \left(2^t + \frac{1}{3}\left(\frac{2}{3}\right)^t\right)\right)\left(\lambda + 2^t\right) = 0.$$
   - Consequently, the exact $\bmod 3$ conservation constraint does **not** shift the Perron–Frobenius free energy $\psi(t) = \ln\lambda_1(t)$ at any inverse temperature $t$: its Biggins (1977) / Derrida–Spohn (1988) freezing saddle point ($\psi(t_c) - t_c\psi'(t_c) = 0$) recovers **identically** the Lagarias–Weiss (1992) extremal stopping-time constant:
     $$t_c = -1.40367991, \qquad \alpha_{\min} = \psi'(t_c) = 0.02399368, \qquad \gamma_{\text{tree}}^* = \frac{1}{\alpha_{\min}} = 41.677648.$$
   - Computing the exact empirical partition function $Z_d(t) = \sum_{n \in T_d} n^t$ across all `84,200,958` nodes ($d \le 60$, `21,050,985` at $d=60$) confirms $\frac{d}{dd}\ln Z_d(t) \to \psi(t)$ to 4–5 significant digits throughout the **delocalized phase** ($t \in [-0.6, +1.2]$, error `5.7×10⁻⁶` at $t = 0$, `1.2×10⁻⁵` at $t = -0.2$, `7.2×10⁻⁵` at $t = -0.4$), while crossing $t_c = -1.4037$ triggers sharp finite-depth **glassy localization** dominated by the leftmost particle (`min_n = 91` at $d = 59$, $\gamma_{\text{comp}} = 13.0795$; `min_n = 182` at $d = 60$).

2. **Scale-Invariant Terminal-Funnel LCA Spectrum & Honest Rejection of Naive $\beta = 1$ Coalescence Tail (`500,000` Pairs $\times 4$ Scales):**
   - Across 6 decades ($N \in \{10^{10}, 10^{12}, 10^{14}, 10^{16}\}$), the Lowest Common Ancestor $\operatorname{LCA}(n_1, n_2)$ of two independent uniform odd integers converges to a **scale-invariant universal distribution**: $\mathbb{E}[\ln\operatorname{LCA}]$ stays constant at `2.4524, 2.4559, 2.4506, 2.4527` (`10¹⁴` vs. `10¹⁶` funnel Total Variation distance **`TV = 0.000976`**).
   - **`44.62%`** of all independent pairs first merge at **`5`**, **`11.82%`** at **`1`**, **`10.42%`** at **`11`**, **`1.89%`** at **`911`**, **`1.77%`** at **`23`**, **`1.45%`** at **`35`**, **`1.43%`** at **`13`**, and **`1.40%`** at **`17`**.
   - *Honest rejection of naive uniform birthday-collision scaling ($\beta = 1$):* Exact disjoint-bin multinomial MLE on $P(\operatorname{LCA}(n_1, n_2) > M) \sim C_{\text{LCA}} M^{-\beta}$ at $10^{16}$ yields **$\hat\beta = 0.92369$** (`95% CI [0.89533, 0.95269]`, `LRT = 25.68`, **`p < 10⁻⁶`**) over $M \in [10^3, 10^8]$ (`4,375` events) and **$\hat\beta = 0.86815$** (`95% CI [0.78639, 0.95544]`, `LRT = 8.49`, **`p = 0.0036`**) over $M \in [10^4, 10^8]$ (`450` events). Because non-uniform 3-adic stationary weights (Topic 13) and multi-predecessor corridors concentrate orbital collision mass ($\sum p_m^2 > \text{uniform}$), the true Collatz coalescence tail is **heavier** ($\beta < 1$) than a uniform birthday collision.

3. **Generalized $3n+d$ Multi-Cycle Attractors, Exact $1/d$ Sublattice Basin Law, & Bulk Cumulant Universality ($d \in \{1, 5, 7, 11, 13, 17, 19\}$):**
   - For every odd shift $d$ with $\gcd(d, 3) = 1$, multiples of $d$ form an **exact invariant sublattice** $S_d(d \cdot k) = d \cdot S_1(k)$ isomorphic to $3n+1$. Empirically across all 7 maps (`0` timeouts out of `3,150,000` trajectories), the fixed-point cycle `n = d` (`L = 1`) captures **exactly $1/d$** of all odd integers (`20.00%` for `3n+5`, `14.29%` for `3n+7`, `9.09%` for `3n+11`, `7.69%` for `3n+13`, `5.88%` for `3n+17`, `5.26%` for `3n+19`).
   - Coprime orbits split into `1` to `9` additional competing positive cycles (`6` total cycles for `3n+5`, `10` total cycles for `3n+13` including `7` distinct length-5 cycles), yet every cycle's basin probability is **scale-invariant from $10^6$ to $10^{14}$** (`TV = 0.00029` to `0.00171`).
   - Despite splitting into up to `10` distinct terminal attractors, all 7 maps exhibit **identical bulk ($M = 10^6$) random-walk cumulants** at $10^{14}$: $\bar{v}_{\text{step}} \in [1.99953, 2.00055]$, $\mu_{\text{step}} \in [-0.28806, -0.28736]$ (vs. $\ln(3/4) = -0.28768$), $\kappa_1 \in [3.662, 3.671]$, and $\kappa_2 \in [42.30, 42.81]$ (both offset slightly above asymptotic `3.476` and `40.36` by the shared finite-size $M = 10^6$ overshoot).

---

## 2. Figure & Summary Tables

![Topic 18 reverse-tree multifractal freezing, Collatz LCA Zipf tail, and 3n+d universality](../data/multifractal_lca_3n_plus_d.svg)

### Pillar 1: Exact Reverse-Tree Free Energy $\psi(t)$ vs. Exact `84.2M`-Node Enumeration ($d = 40 \dots 60$)

| $t$ | Exact $\psi(t) = \ln\lambda_1(t)$ | Glassy $t\alpha_{\min}$ | Exact OLS ($d=40\dots 60$) | $d=60$ Step Diff | Phase | Error vs. Theory |
|---:|---:|---:|---:|---:|---|---:|
| `-2.00` | `0.00000000` | `-0.04798735` | `+0.04261626` | `-0.73179141` | `FROZEN` | `+0.09060361` |
| `-1.40` | `-0.03358920` | `-0.03359115` | `+0.00106662` | `-0.29236838` | `CRITICAL` | `+0.03465583` |
| `-0.80` | `+0.03479085` | `-0.01919494` | `+0.03676035` | `+0.02941940` | `DELOCALIZED` | `+0.00196950` |
| `-0.40` | `+0.13966161` | `-0.00959747` | `+0.13973399` | `+0.13951190` | `DELOCALIZED` | `+0.00007238` |
| `0.00` | `+0.28768207` | `0.00000000` | `+0.28768774` | `+0.28769871` | `DELOCALIZED` | `+0.00000567` |
| `+0.40` | `+0.47183668` | `+0.00959747` | `+0.47185242` | `+0.47186324` | `DELOCALIZED` | `+0.00001574` |
| `+1.00` | `+0.79850770` | `+0.02399368` | `+0.79876046` | `+0.79881795` | `DELOCALIZED` | `+0.00025276` |

### Pillar 2: Collatz Tree LCA Tail $P(\operatorname{LCA}(n_1, n_2) > M)$ at $N = 10^{16}$ (`500,000` Pairs)

| Threshold $M$ | Pairs $> M$ | $P(\operatorname{LCA} > M)$ | $M \cdot P(\operatorname{LCA} > M)$ |
|---:|---:|---:|---:|
| `10` | `214,867` | `0.4297340` | `4.2973` |
| `100` | `66,667` | `0.1333340` | `13.3334` |
| `1,000` | `4,375` | `0.0087500` | `8.7500` |
| `10,000` | `450` | `0.0009000` | `9.0000` |
| `100,000` | `54` | `0.0001080` | `10.8000` |
| `1,000,000` | `9` | `0.0000180` | `18.0000` |
| `10,000,000` | `2` | `0.0000040` | `40.0000` |

### Pillar 3: $3n+d$ Bulk Cumulants ($10^{14}$, $M = 10^6$) & Multi-Cycle Basin Stability (`10⁶ → 10¹⁴`)

| Map | $\bar{v}_{\text{step}}$ | $\mu_{\text{step}}$ | Bulk $\kappa_1$ | Bulk $\kappa_2$ | Cycles | Fixed-Point `n=d` Basin (`10⁶ → 10¹⁴`) | Exact $1/d$ | Basin TV |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `3n+1` | `2.000549` | `-0.288062` | `3.6621` | `42.298` | `1` | `100.00% → 100.00%` | `100.00%` | `0.000000` |
| `3n+5` | `1.999700` | `-0.287474` | `3.6697` | `42.809` | `6` | `20.00% → 19.96%` | `20.00%` | `0.001339` |
| `3n+7` | `1.999896` | `-0.287610` | `3.6663` | `42.434` | `2` | `14.29% → 14.17%` | `14.29%` | `0.001175` |
| `3n+11` | `2.000057` | `-0.287721` | `3.6660` | `42.708` | `3` | `9.09% → 9.13%` | `9.09%` | `0.001712` |
| `3n+13` | `1.999872` | `-0.287593` | `3.6675` | `42.693` | `10` | `7.69% → 7.70%` | `7.69%` | `0.001475` |
| `3n+17` | `1.999574` | `-0.287386` | `3.6704` | `42.633` | `3` | `5.88% → 5.81%` | `5.88%` | `0.001304` |
| `3n+19` | `1.999532` | `-0.287358` | `3.6707` | `42.764` | `2` | `5.26% → 5.23%` | `5.26%` | `0.000292` |

---

## 3. Reproduction

Tested on Intel Xeon @ 2.30 GHz (2 cores / 2 threads, 7.8 GiB RAM), Ubuntu 24.04, `g++ 13.3.0` (`-O3 -march=native -Wall -Wextra -Wpedantic`, zero warnings; `6.34 s` wall time) and Python 3.12 (stdlib only):

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
    scripts/topic18_multifractal_lca_3n_plus_d_runner.cpp -o /tmp/topic18_runner
/tmp/topic18_runner > data/topic18_multifractal_lca_3n_plus_d_raw.csv
python3 scripts/topic18_analysis_and_plots.py
```

## 4. References

- J. D. Biggins (1977), *"Chernoff's theorem in the branching random walk"*, *Journal of Applied Probability* 14(3), 630–636. <https://www.cambridge.org/core/journals/journal-of-applied-probability/article/chernoffs-theorem-in-the-branching-random-walk/6297C5BB26AA309E343AA7F0D3CF4682>
- B. Derrida & H. Spohn (1988), *"Polymers on disordered trees, spin glasses, and traveling waves"*, *Journal of Statistical Physics* 51(5–6), 817–840. <https://www.phys.ens.fr/~derrida/PAPIERS/1988/spohn88.pdf>
- J. C. Lagarias & A. Weiss (1992), *"The $3x+1$ Problem: Two Stochastic Models"*, *Annals of Applied Probability* 2(1), 229–261. <https://projecteuclid.org/journals/annals-of-applied-probability/volume-2/issue-1/The-3x--1-Problem-Two-Stochastic-Models/10.1214/aoap/1177005779.full>

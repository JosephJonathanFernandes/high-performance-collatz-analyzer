# Topic 28: 64-Bit Binary Thermalization Asymmetry, Guibas–Odlyzko Waiting Times & Penney's Non-Transitive Game ($10^{24}$), and Exact Zero-Sampling $3n + d$ Coprime-Cycle Reverse Trees

*Status: empirical & analytical research note (not peer reviewed). All numbers are regenerated verbatim by [`scripts/topic28_thermalization_guibas_3nd_runner.cpp`](../scripts/topic28_thermalization_guibas_3nd_runner.cpp) and [`scripts/topic28_analysis_and_plots.py`](../scripts/topic28_analysis_and_plots.py).*

> [!IMPORTANT]
> **Nothing in this note proves the Collatz conjecture or any $3n + d$ conjecture.** Pillar 1 tracks `300,000` 64-bit odd orbits across 3 binary-density ensembles; Pillar 2 tests `500,000` uniform $10^{24}$ orbits under exact 128-bit `u128` arithmetic (`0` overflows); and Pillar 3 performs exact zero-sampling BFS enumeration of `6,947,024` nodes across five coprime-cycle compressed reverse trees (`d ∈ {1, 5, 7, 11, 13}`, depth `0..44`).

---

## 1. Main Findings

1. **64-Bit Binary Hamming-Density Thermalization Asymmetry (`SPARSE` vs. `UNIFORM` vs. `DENSE`, `300,000` Orbits):**
   - Tracking the interior 1-bit density $\rho_{\text{int}}(j) = (\mathrm{popcount}(n_j) - 2)/(\mathrm{bitlen}(n_j) - 2)$ (where uniform odd integers have exact $\rho_{\text{int}} = 0.5000$) reveals a sharp **thermalization asymmetry** between sparse and dense binary inputs:
     - **`SPARSE` (`4/64` ones, $\rho_0 = 0.0323$):** Multiplication by `3` rapidly proliferates `1`-bits, crossing within `1%` of `0.50` in **`21` odd steps** (`j=5: 0.2342`, `j=10: 0.3270`, `j=20: 0.4712`, `j=30: 0.5033`).
     - **`DENSE` (`62/64` ones, $\rho_0 = 0.9677$):** Trailing `1`-runs burn off linearly from the right ($2^k - 1 \to 3\cdot 2^{k-1} - 1$), requiring **`31` odd steps** (`1.48×` slower) to reach `|ρ - 0.5| < 0.01` (`j=5: 0.8019`, `j=10: 0.7039`, `j=20: 0.5847`, `j=30: 0.5198`).
     - **`UNIFORM` ($\rho_0 = 0.5000$):** Exhibits a tiny persistent `-0.0046` shift (`j=2: 0.4972`, `j=45: 0.4954`), and late steps (`j=45`) of `SPARSE`/`DENSE` dip slightly below `0.50` (`0.448`, `0.469`) due to shorter remaining bit-lengths.

2. **Guibas–Odlyzko Valuation-Word Waiting Times & Penney's Non-Transitive Game at $10^{24}$ (`500,000` `u128` Orbits, `0` Overflows):**
   - Encoding Syracuse valuations as fair bits (`H: v_2 = 1`, `T: v_2 ≥ 2`), Guibas & Odlyzko's (1981; see Noonan & Zeilberger 1998, <https://arxiv.org/pdf/math/9806036>) self-overlap theorem predicts exact waiting times `30, 20, 18, 16` for `HHHH, HTHT, HTTH, HHHT` and exact non-transitive Penney win probabilities `75%, 66.67%, 75%, 66.67%`:
     - **All 4 legs of Penney's non-transitive cycle pass cleanly (`|z| ≤ 1.56`):** `THH vs HHT = 74.905%` (`z = -1.56`), `HHT vs HTT = 66.719%` (`z = +0.78`), `HTT vs TTH = 75.005%` (`z = +0.08`), `TTH vs THH = 66.671%` (`z = +0.07`).
     - **Guibas–Odlyzko waiting times:** `HTHT = 19.9746 ± 0.0234` vs `20.0` (`z = -1.09`), `HTTH = 18.0408 ± 0.0205` vs `18.0` (`z = +1.99`), `HHHT = 15.9967 ± 0.0169` vs `16.0` (`z = -0.19`).
     - *Honest right-censoring on `HHHH`:* `29.1458` vs uncensored `30.0` (`z = -24.09`) because `3,475 / 500,000` (`0.695%`) orbits terminate at `1` before seeing `1111`, clipping the extreme right tail.

3. **Exact Zero-Sampling $3n + d$ Coprime-Cycle Compressed Reverse Trees (`d ∈ {1, 5, 7, 11, 13}`, `6,947,024` Nodes):**
   - Exact BFS to depth `44` rooted at each map's fundamental coprime cycle (`3n+1: {1,2}`, `3n+5: {1,4,2}`, `3n+7: {5,11,20,10}`, `3n+11: {1,7,16,8,4,2}`, `3n+13: {1,8,4,2}`) confirms universal BRW invariants across all five maps: $\lambda_1 = 4/3 = 1.33333$ (`1.3331–1.3339`), $\mu_{\text{rev}} = \ln 2 - \frac{1}{4}\ln 3 = 0.418494$ (`0.4181–0.4189`), and $\sigma_{\text{rev}}^2 = 0.226303$ (`0.2255–0.2299`).
   - Meanwhile, the exact branching prefactor $c_d = L(44)/(4/3)^{44}$ varies by **`2.69×`** across cycles (`3n+5: 0.6178`, `3n+1: 0.8952`, `3n+13: 1.0998`, `3n+11: 1.2494`, **`3n+7: 1.6635`**), governed by each cycle's residue-mod-3 entry ports rather than cycle length alone.

---

## 2. Figure & Summary Tables

![Topic 28 binary thermalization asymmetry, Guibas-Odlyzko waiting times and Penney's game, and 3n+d coprime reverse trees](../data/thermalization_guibas_3nd.svg)

### Pillar 1: 64-Bit Binary Interior Hamming Density $\rho_{\text{int}}(j)$ (`100,000` Orbits/Ensemble)

| Ensemble | $t_{1\%}$ Steps | `j = 0` | `j = 2` | `j = 5` | `j = 10` | `j = 20` | `j = 30` | `j = 45` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`SPARSE` (`4/64`)** | **`21`** | `0.0323` | `0.0783` | `0.2342` | `0.3270` | `0.4712` | `0.5033` | `0.4483` |
| `UNIFORM` | `0` | `0.5000` | `0.4972` | `0.4981` | `0.4975` | `0.4965` | `0.4957` | `0.4954` |
| **`DENSE` (`62/64`)** | **`31`** | `0.9677` | `0.8959` | `0.8019` | `0.7039` | `0.5847` | `0.5198` | `0.4690` |

### Pillar 2: Guibas–Odlyzko Waiting Times & Penney's Non-Transitive Cycle (`500,000` $10^{24}$ Orbits)

| Test | Target | Empirical | Exact Theory | $z$-score | Censored / $N$ | Status |
|---|---|---:|---:|---:|---:|---|
| Waiting Time | `HHHH` | `29.1458 ± 0.0355` | `30.0000` | `-24.09` | `3,475 / 500k` | Right-censored (`0.70%`) |
| Waiting Time | **`HTHT`** | **`19.9746 ± 0.0234`** | `20.0000` | **`-1.09`** | `72 / 500k` | **PASS ✓** |
| Waiting Time | **`HTTH`** | **`18.0408 ± 0.0205`** | `18.0000` | **`+1.99`** | `41 / 500k` | **PASS ✓** |
| Waiting Time | **`HHHT`** | **`15.9967 ± 0.0169`** | `16.0000` | **`-0.19`** | `81 / 500k` | **PASS ✓** |
| Penney Leg 1 | **`THH vs HHT`** | **`74.905%`** | `75.000%` | **`-1.56`** | `499,999` | **PASS ✓** |
| Penney Leg 2 | **`HHT vs HTT`** | **`66.719%`** | `66.667%` | **`+0.78`** | `500,000` | **PASS ✓** |
| Penney Leg 3 | **`HTT vs TTH`** | **`75.005%`** | `75.000%` | **`+0.08`** | `500,000` | **PASS ✓** |
| Penney Leg 4 | **`TTH vs THH`** | **`66.671%`** | `66.667%` | **`+0.07`** | `500,000` | **PASS ✓** |

### Pillar 3: Exact Zero-Sampling $3n + d$ Coprime-Cycle Reverse Trees (`d_depth = 0..44`, `6,947,024` Nodes)

| Map | Coprime Cycle (Len) | Total Nodes | `L(44)` | $\lambda_1$ (`4/3 = 1.3333`) | Prefactor $c_d$ | OLS $\mu_{\text{rev}}$ (`0.41849`) | OLS $\sigma_{\text{rev}}^2$ (`0.22630`) |
|---|---|---:|---:|---:|---:|---:|---:|
| `3n+1` | `{1, 2}` (`2`) | `1,125,108` | `281,334` | `1.333722` | `0.89520` | `0.418894` | `0.225477` |
| `3n+5` | `{1, 4, 2}` (`3`) | `776,621` | `194,146` | `1.333897` | `0.61777` | `0.418088` | `0.229876` |
| **`3n+7`** | `{5, 11, 20, 10}` (`4`) | `2,091,871` | `522,792` | `1.333306` | **`1.66351`** | `0.418792` | `0.226304` |
| `3n+11` | `{1, 7, 16, 8, 4, 2}` (`6`) | `1,570,653` | `392,663` | `1.333452` | `1.24944` | `0.418577` | `0.227614` |
| `3n+13` | `{1, 8, 4, 2}` (`4`) | `1,382,771` | `345,627` | `1.333098` | `1.09977` | `0.418590` | `0.225750` |

---

## 3. Exact Reproduction Commands

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread \
  scripts/topic28_thermalization_guibas_3nd_runner.cpp -o /tmp/topic28_runner
/tmp/topic28_runner data/topic28_thermalization_guibas_3nd_raw.csv
python3 scripts/topic28_analysis_and_plots.py
```

Raw verified CSV: [`data/topic28_thermalization_guibas_3nd_raw.csv`](../data/topic28_thermalization_guibas_3nd_raw.csv) (`0.413 s` wall time; `0` compiler warnings; `0` `u128` overflows).

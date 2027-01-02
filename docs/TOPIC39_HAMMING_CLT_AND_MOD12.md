# Topic 39: Hamming-Weight Drift ($10^{24}$), Mod-12 Joint Law & $3n+d$ Cycle Trapping

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-39-hamming-drift-3nd-clt-mod12`  
**Plot:** [data/hamming_clt_mod12.svg](../data/hamming_clt_mod12.svg)  
**Raw Data:** [data/topic39_hamming_clt_mod12_raw.csv](../data/topic39_hamming_clt_mod12_raw.csv)

---

## Summary

1. **Hamming-Weight Drift ($10^{24}$ Bulk, `30,597,792` steps, $n > 10^6$):**
   - $\mathbb{E}[\Delta \mathrm{pop}] = -0.207415$ bits/step vs exact random-bit drift $-\frac{1}{2}\log_2(4/3) = -0.207519$ bits/step (step SD `4.147513`).
2. **Mod-12 Joint Stationary Law ($10^{24}$ Bulk, `30,597,792` steps):**
   - $P(n \equiv 1 \pmod{12}) = 0.166590$ (exact $1/6 = 0.166667$)
   - $P(n \equiv 5 \pmod{12}) = 0.333345$ (exact $1/3 = 0.333333$)
   - $P(n \equiv 7 \pmod{12}) = 0.166715$ (exact $1/6 = 0.166667$)
   - $P(n \equiv 11 \pmod{12}) = 0.333350$ (exact $1/3 = 0.333333$)
3. **$3n+d$ Stopping-Time CLT & Cycle Trapping ($10^{16}$, `100,000` coprime orbits/$d$, cap `1000`):**
   - `3n+1`: $\mathbb{E}[K] = 134.8659$, $\sigma = 39.0517$, $\gamma_1 = +0.60249$, $\gamma_2 = +0.60481$
   - `3n+7`: $\mathbb{E}[K] = 126.9234$, $\sigma = 37.1072$, $\gamma_1 = +0.71130$, $\gamma_2 = +0.87686$
   - `3n+5`, `3n+11`, `3n+13`: non-trivial cycles above $d$ trap orbits at `k = 1000` ($\mathbb{E}[K] = 703.23, 515.92, 511.44$; negative excess kurtosis $-1.52, -1.94, -1.94$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic39_hamming_clt_mod12_runner.cpp -o /tmp/topic39_runner
/tmp/topic39_runner > data/topic39_hamming_clt_mod12_raw.csv
python3 scripts/topic39_analysis_and_plots.py
```

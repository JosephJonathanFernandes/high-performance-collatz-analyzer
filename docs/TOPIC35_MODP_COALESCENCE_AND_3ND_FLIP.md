# Topic 35: $\pmod p$ Equidistribution ($10^{24}$), Orbit Coalescence & $3n+d$ Mod-3 Flip

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-35-mod-p-equidistribution-and-coalescence`  
**Plot:** [data/modp_coalescence_3nd.svg](../data/modp_coalescence_3nd.svg)  
**Raw Data:** [data/topic35_modp_coalescence_3nd_raw.csv](../data/topic35_modp_coalescence_3nd_raw.csv)

---

## Summary

1. **$\pmod p$ Equidistribution ($10^{24}$ Bulk, `30,578,878` steps, $n > 10^6$):**
   - $p=5$ ($\mathrm{df}=4$): $\chi^2 = 0.2307$ ($z = -1.3326$) — **PASS**
   - $p=7$ ($\mathrm{df}=6$): $\chi^2 = 0.0308$ ($z = -1.7232$) — **PASS**
   - $p=11$ ($\mathrm{df}=10$): $\chi^2 = 10.0923$ ($z = +0.0206$) — **PASS**
   - $p=13$ ($\mathrm{df}=12$): $\chi^2 = 20.7976$ ($z = +1.7958$) — **PASS**
2. **Orbit Coalescence Above $10^3$ (`50,000` random pairs/scale):**
   - `1e6`: `258 / 50,000` (`0.00516`), mean $\log_{10} n_{\text{coll}} = 3.63951$
   - `1e12`: `230 / 50,000` (`0.00460`), mean $\log_{10} n_{\text{coll}} = 3.60531$
   - `1e18`: `243 / 50,000` (`0.00486`), mean $\log_{10} n_{\text{coll}} = 3.70401$
3. **$3n+d$ Mod-3 $(1/3, 2/3)$ Flip ($10^{16}$, `8.89M` bulk steps/$d$):**
   - $d \equiv 1 \pmod 3$ (`3n+1`, `3n+7`, `3n+13`): $P(n \equiv 1 \pmod 3) = 0.333590, 0.333360, 0.333304$ (exact $1/3$).
   - $d \equiv 2 \pmod 3$ (`3n+5`, `3n+11`): $P(n \equiv 1 \pmod 3) = 0.666519, 0.666515$ (exact flipped $2/3$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic35_modp_coalescence_3nd_runner.cpp -o /tmp/topic35_runner
/tmp/topic35_runner > data/topic35_modp_coalescence_3nd_raw.csv
python3 scripts/topic35_analysis_and_plots.py
```

# Topic 38: Stopping-Time Extremes ($10^6 \to 10^{24}$), $3n+d$ Benford Universality & Valuation ACF

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-38-extremes-3nd-benford-and-acf`  
**Plot:** [data/extremes_3nd_benford_acf.svg](../data/extremes_3nd_benford_acf.svg)  
**Raw Data:** [data/topic38_extremes_benford_acf_raw.csv](../data/topic38_extremes_benford_acf_raw.csv)

---

## Summary

1. **Stopping-Time Extremal Envelope $K/\ln N$ ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `1e6`: $[K_{\min}, K_{\max}] = [2, 229]$ ($[0.13364, 15.30185] \ln N$)
   - `1e12`: $[19, 338]$ ($[0.66016, 11.74385] \ln N$)
   - `1e18`: $[36, 524]$ ($[0.84514, 12.30147] \ln N$)
   - `1e24`: $[61, 521]$ ($[1.08133, 9.23562] \ln N$)
2. **$3n+d$ Benford's Law Universality ($10^{16}$, `~8.89M` bulk steps/$d$, $n > 10^6$):**
   - `3n+1`: `TV = 0.000389`, `3n+5`: `0.000473`, `3n+7`: `0.000158`, `3n+11`: `0.000483`, `3n+13`: `0.000217`.
3. **2-Adic Valuation Autocorrelation $\rho(\tau)$ at $10^{24}$ (`~30M` bulk pairs):**
   - $\rho(1) = -0.019266$, $\rho(2) = -0.022577$, $\rho(3) = -0.024323$, $\rho(4) = -0.025804$, $\rho(5) = -0.027154$.

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic38_extremes_benford_acf_runner.cpp -o /tmp/topic38_runner
/tmp/topic38_runner > data/topic38_extremes_benford_acf_raw.csv
python3 scripts/topic38_analysis_and_plots.py
```

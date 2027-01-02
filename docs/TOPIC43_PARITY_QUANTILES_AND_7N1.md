# Topic 43: Binary Parity ACF ($10^{24}$), Stopping-Time Quantiles & $7n+1$ Growth

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-43-parity-acf-quantiles-and-7n1`  
**Plot:** [data/parity_quantiles_7n1.svg](../data/parity_quantiles_7n1.svg)  
**Raw Data:** [data/topic43_parity_quantiles_7n1_raw.csv](../data/topic43_parity_quantiles_7n1_raw.csv)

---

## Summary

1. **Binary Parity ACF $\rho(\tau)$ ($10^{24}$ Bulk, `~30.36M` steps, $n > 10^6$):**
   - $P(v_t = 1) = 0.499842$, $\rho(1) = 0.006623$, $\rho(2) = 0.008810$, $\rho(3) = 0.010176$, $\rho(4) = 0.011477$.
2. **Stopping-Time Quantiles $(Q_{10}, Q_{50}, Q_{90}, Q_{99})$ ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `1e6`: `(26, 53, 87, 121)`, $(Q_{90} - Q_{10})/\sqrt{\ln N} = 15.7683$
   - `1e12`: `(62, 99, 148, 197)`, `16.0304`
   - `1e18`: `(101, 147, 205, 264)`, `15.9348`
   - `1e24`: `(141, 195, 262, 328)`, `16.1101`
3. **$7n+1$ Supercritical Growth Rate ($10^{12}$, `99,992` orbits, $K = 60$):**
   - $\mu_7 = +0.559038$ (exact $\ln(7/4) = +0.559616$), $\sigma_7 = 0.126313$ (exact $\sqrt{2(\ln 2)^2/60} = 0.126551$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic43_parity_quantiles_7n1_runner.cpp -o /tmp/topic43_runner
/tmp/topic43_runner > data/topic43_parity_quantiles_7n1_raw.csv
python3 scripts/topic43_analysis_and_plots.py
```

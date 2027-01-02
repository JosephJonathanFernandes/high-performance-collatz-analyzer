# Topic 49: Binary Parity Entropy ($10^{24}$), $(3n+1, 5n+1, 7n+1)$ Mod-3 Law & Stopping-Time CV

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-49-binary-mod3-and-cv`  
**Plot:** [data/binary_mod3_cv.svg](../data/binary_mod3_cv.svg)  
**Raw Data:** [data/topic49_binary_mod3_cv_raw.csv](../data/topic49_binary_mod3_cv_raw.csv)

---

## Summary

1. **Binary Parity Block-Entropy $H(b_1, \dots, b_L)/L$ ($10^{24}$ Bulk, `29,998,785` 4-blocks, $n > 10^6$):**
   - `L=1`: `0.999923`, `L=2`: `0.999930`, `L=3`: `0.999940`, `L=4`: `0.999955` bits/step (exact `1.000000`).
2. **$(3n+1, 5n+1, 7n+1)$ Mod-3 Residue Distribution ($10^{12}$, `100,000` odds each, $K = 60$):**
   - `3n+1`: `(0.00000, 0.33398, 0.66602)`
   - `5n+1`: `(0.33336, 0.33340, 0.33324)` (exact `(1/3, 1/3, 1/3)`)
   - `7n+1`: `(0.33333, 0.33338, 0.33329)` (exact `(1/3, 1/3, 1/3)`)
3. **Stopping-Time Coefficient of Variation $\mathrm{CV}(K) = \sigma(K)/\mathbb{E}[K]$ ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `0.44170` ($10^6$) $\to$ `0.32878` ($10^{12}$) $\to$ `0.27299` ($10^{18}$) $\to$ `0.23827` ($10^{24}$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic49_binary_mod3_cv_runner.cpp -o /tmp/topic49_runner
/tmp/topic49_runner > data/topic49_binary_mod3_cv_raw.csv
python3 scripts/topic49_analysis_and_plots.py
```

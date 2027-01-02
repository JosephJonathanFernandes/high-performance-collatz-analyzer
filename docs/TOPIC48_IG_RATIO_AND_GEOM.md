# Topic 48: Inverse-Gaussian Ratio $\gamma_2/\gamma_1^2 \to 5/3$, $P(v_2 \ge 2)$ & $(3n+1, 5n+1, 7n+1)$ $\mathrm{Geom}(1/2)$

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-48-ig-ratio-v2-and-supercritical-geom`  
**Plot:** [data/ig_ratio_geom.svg](../data/ig_ratio_geom.svg)  
**Raw Data:** [data/topic48_ig_ratio_geom_raw.csv](../data/topic48_ig_ratio_geom_raw.csv)

---

## Summary

1. **$P(v_2 \ge 2)$ Convergence ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `0.500050` ($10^6$), `0.500148` ($10^{12}$), `0.500018` ($10^{18}$), `0.500026` ($10^{24}$) (exact `0.500000`).
2. **Inverse-Gaussian Skewness-Kurtosis Ratio $\gamma_2 / \gamma_1^2$ ($10^6 \to 10^{24}$):**
   - `1.05750` ($10^6$) $\to$ `1.57978` ($10^{12}$) $\to$ `1.70844` ($10^{18}$) $\to$ `1.60953` ($10^{24}$) (exact $\mathrm{IG}$ ratio $5/3 = 1.66667$).
3. **$(3n+1, 5n+1, 7n+1)$ $\mathrm{Geom}(1/2)$ Universality ($10^{12}$, `100,000` odds each, $K = 60$):**
   - `3n+1`: $P(v_2=1) = 0.499731$, $\mathbb{E}[v_2] = 1.999004$
   - `5n+1`: $P(v_2=1) = 0.500233$, $\mathbb{E}[v_2] = 2.000577$
   - `7n+1`: $P(v_2=1) = 0.499734$, $\mathbb{E}[v_2] = 2.000793$

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic48_ig_ratio_geom_runner.cpp -o /tmp/topic48_runner
/tmp/topic48_runner > data/topic48_ig_ratio_geom_raw.csv
python3 scripts/topic48_analysis_and_plots.py
```

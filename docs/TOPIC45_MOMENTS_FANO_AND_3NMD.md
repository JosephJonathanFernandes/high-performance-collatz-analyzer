# Topic 45: 2-Adic Moments ($10^{24}$), Wald Fano Factor $\mathrm{Var}(K)/\mathbb{E}[K]$ & $3n-d$ Bulk Drift

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-45-moments-wald-fano-and-3nmd`  
**Plot:** [data/moments_fano_3nmd.svg](../data/moments_fano_3nmd.svg)  
**Raw Data:** [data/topic45_moments_fano_3nmd_raw.csv](../data/topic45_moments_fano_3nmd_raw.csv)

---

## Summary

1. **2-Adic Valuation Moments ($10^{24}$ Bulk, `30,586,967` steps, $n > 10^6$):**
   - $\mathbb{E}[v_t] = 2.000004$ (exact `2.000000`)
   - $\mathrm{Var}(v_t) = 1.999641$ (exact `2.000000`)
   - $\mathbb{E}[2^{-v_t}] = 0.333327$ (exact `1/3 = 0.333333`)
2. **Wald Fano Factor $\mathrm{Var}(K)/\mathbb{E}[K]$ ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `10.7238` ($10^6$) $\to$ `11.0786` ($10^{12}$) $\to$ `11.2781` ($10^{18}$) $\to$ `11.3516` ($10^{24}$), approaching exact Wald asymptote $2 / (2 - \log_2 3)^2 = 11.6106$.
3. **$3n-d$ Bulk Step-Drift ($10^{12}$, `100,000` coprime orbits/$d$, $n > 10^6$):**
   - `3n-1`: `-0.287589`, `3n-5`: `-0.288045`, `3n-7`: `-0.288483`, `3n-11`: `-0.288210` (exact $\ln(3/4) = -0.287682$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic45_moments_fano_3nmd_runner.cpp -o /tmp/topic45_runner
/tmp/topic45_runner > data/topic45_moments_fano_3nmd_raw.csv
python3 scripts/topic45_analysis_and_plots.py
```

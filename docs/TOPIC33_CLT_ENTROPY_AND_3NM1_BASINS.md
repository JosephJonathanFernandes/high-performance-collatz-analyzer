# Topic 33: Stopping-Time CLT, 2-Adic Mutual Information & $3n-1$ Cycle Basins

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-33-stopping-time-clt-and-2adic-tree`  
**Plot:** [data/clt_entropy_basin.svg](../data/clt_entropy_basin.svg)  
**Raw Data:** [data/topic33_clt_entropy_basin_raw.csv](../data/topic33_clt_entropy_basin_raw.csv)

---

## Summary

1. **Stopping-Time CLT ($10^6 \to 10^{24}$, `200,000` odds/scale, `0` overflows):**
   - `1e6`: $\mathbb{E}[K] = 54.7879$, $\sigma = 24.1797$, skewness $\gamma_1 = 0.64527$, excess kurtosis $\gamma_2 = 0.41655$.
   - `1e12`: $\mathbb{E}[K] = 102.8404$, $\sigma = 33.9005$, $\gamma_1 = 0.64923$, $\gamma_2 = 0.71140$.
   - `1e18`: $\mathbb{E}[K] = 150.9212$, $\sigma = 41.2780$, $\gamma_1 = 0.56915$, $\gamma_2 = 0.53176$.
   - `1e24`: $\mathbb{E}[K] = 198.9463$, $\sigma = 47.7151$, $\gamma_1 = 0.51698$, $\gamma_2 = 0.44478$.
2. **2-Adic Bulk Entropy & Mutual Information ($10^{16}, 10^{24}$, $n > 10^6$):**
   - `1e16` (`17,568,612` pairs): $H(v) = 1.984624$ bits, mutual information $I(v_t; v_{t+1}) = 0.000003$ bits.
   - `1e24` (`30,362,702` pairs): $H(v) = 1.984638$ bits, mutual information $I(v_t; v_{t+1}) = 0.000001$ bits.
3. **$3n-1$ Cycle Basins (`100,000` odd integers in $[10^6, 10^6 + 200,000)$):**
   - Cycle `{1}`: `32,412` (`32.412%`)
   - Cycle `{5, 7}`: `32,918` (`32.918%`)
   - Cycle `17`: `34,670` (`34.670%`)
   - Unresolved (`>500` steps): `0` (`0.000%`)

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic33_clt_entropy_basin_runner.cpp -o /tmp/topic33_runner
/tmp/topic33_runner > data/topic33_clt_entropy_basin_raw.csv
python3 scripts/topic33_analysis_and_plots.py
```

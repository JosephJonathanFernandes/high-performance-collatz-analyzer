# Topic 50: 2-Adic MGF $\mathbb{E}[e^{t v}]$ ($10^{24}$), Skewness Scaling $\gamma_1 \sqrt{\ln N}$ & $(3n+1, 5n+1, 7n+1)$ Benford

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-50-mgf-skew-scaling-and-an1-benford`  
**Plot:** [data/mgf_skew_benford.svg](../data/mgf_skew_benford.svg)  
**Raw Data:** [data/topic50_mgf_skew_benford_raw.csv](../data/topic50_mgf_skew_benford_raw.csv)

---

## Summary

1. **2-Adic Moment Generating Function $\mathbb{E}[e^{t v_t}]$ ($10^{24}$ Bulk, `30,584,446` steps, $n > 10^6$):**
   - `t=0.1`: `1.23507` (exact `1.23506`), `t=0.2`: `1.56877` (`1.56872`), `t=0.3`: `2.07656` (`2.07625`), `t=0.4`: `2.93697` (`2.93565`), `t=0.5`: `4.68211` (`4.69348`).
2. **Skewness Scaling $\gamma_1 \sqrt{\ln N}$ ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `2.47930` ($10^6$) $\to$ `3.41533` ($10^{12}$) $\to$ `3.78835` ($10^{18}$) $\to$ `3.92542` ($10^{24}$).
3. **$(3n+1, 5n+1, 7n+1)$ Benford's Law ($10^{12}$, `100,000` odds each, $K = 60$):**
   - `3n+1`: `TV = 0.004460`, `5n+1`: `0.003689`, `7n+1`: `0.003719`.

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic50_mgf_skew_benford_runner.cpp -o /tmp/topic50_runner
/tmp/topic50_runner > data/topic50_mgf_skew_benford_raw.csv
python3 scripts/topic50_analysis_and_plots.py
```

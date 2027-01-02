# Topic 44: 2-Adic TV Convergence ($10^6 \to 10^{24}$), $\mathbb{E}[K]/\ln N$ Scaling & $3n-1$ vs $3n+1$ Bulk Drift

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-44-tv-convergence-and-3nm1-drift`  
**Plot:** [data/tv_k_ratio_3nm1.svg](../data/tv_k_ratio_3nm1.svg)  
**Raw Data:** [data/topic44_tv_k_ratio_3nm1_raw.csv](../data/topic44_tv_k_ratio_3nm1_raw.csv)

---

## Summary

1. **2-Adic TV Distance Convergence ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `1e6` (`10.96M` steps): `TV = 0.018602`
   - `1e12` (`20.55M` steps): `TV = 0.009821`
   - `1e18` (`30.21M` steps): `TV = 0.006842`
   - `1e24` (`39.77M` steps): `TV = 0.005083`
2. **Stopping-Time Mean Ratio $\mathbb{E}[K]/\ln N$ ($10^6 \to 10^{24}$):**
   - `3.66262` ($10^6$) $\to$ `3.57045` ($10^{12}$) $\to$ `3.54553` ($10^{18}$) $\to$ `3.52534` ($10^{24}$), approaching exact $1/\ln(4/3) = 3.47606$.
3. **$3n+1$ vs $3n-1$ Bulk Step-Drift ($10^{12}$, `100,000` odds each, $n > 10^6$):**
   - `3n+1` (`5.67M` steps): $\mu_{\text{step}} = -0.288483$
   - `3n-1` (`5.69M` steps): $\mu_{\text{step}} = -0.287811$ (exact $\ln(3/4) = -0.287682$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic44_tv_k_ratio_3nm1_runner.cpp -o /tmp/topic44_runner
/tmp/topic44_runner > data/topic44_tv_k_ratio_3nm1_raw.csv
python3 scripts/topic44_analysis_and_plots.py
```

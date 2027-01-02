# Topic 46: 2-Adic KL Divergence ($10^6 \to 10^{24}$), Step-vs-Traj Drift Gap & $3n-1$ Mod-12 Flip

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-46-kl-drift-gap-and-3nm1-mod12`  
**Plot:** [data/kl_drift_gap_3nm1.svg](../data/kl_drift_gap_3nm1.svg)  
**Raw Data:** [data/topic46_kl_drift_gap_raw.csv](../data/topic46_kl_drift_gap_raw.csv)

---

## Summary

1. **2-Adic KL Divergence $D_{\mathrm{KL}}(P_{\text{emp}} \| \mathrm{Geom}(1/2))$ ($10^6 \to 10^{24}$, `200,000` odds/scale):**
   - `1e6` (`10.96M` steps): `5.4226e-03` bits
   - `1e12` (`20.56M` steps): `1.5436e-03` bits
   - `1e18` (`30.20M` steps): `7.2299e-04` bits
   - `1e24` (`39.80M` steps): `4.2693e-04` bits
2. **Step-vs-Trajectory Drift Gap $\mu_{\text{step}} - \mu_{\text{traj}}$ ($10^6 \to 10^{24}$):**
   - `0.072494` ($10^6$) $\to$ `0.034409` ($10^{12}$) $\to$ `0.022856` ($10^{18}$) $\to$ `0.017180` ($10^{24}$).
3. **$3n-1$ Mod-12 Joint Stationary Law ($10^{12}$ Bulk, `5,704,832` steps, $n > 10^6$):**
   - $\{1, 5, 7, 11\} \pmod{12}$: `(0.333732, 0.166539, 0.333240, 0.166489)`, exact flipped `(1/3, 1/6, 1/3, 1/6)`.

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic46_kl_drift_gap_runner.cpp -o /tmp/topic46_runner
/tmp/topic46_runner > data/topic46_kl_drift_gap_raw.csv
python3 scripts/topic46_analysis_and_plots.py
```

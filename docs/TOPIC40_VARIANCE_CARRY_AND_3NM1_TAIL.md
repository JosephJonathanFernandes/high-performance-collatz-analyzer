# Topic 40: Step-Drift Variance $2(\ln 2)^2$, Carry-Bit Fraction & $3n-1$ Peak Tail

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-40-step-variance-and-3nm1-tail`  
**Plot:** [data/variance_carry_3nm1.svg](../data/variance_carry_3nm1.svg)  
**Raw Data:** [data/topic40_variance_carry_3nm1_raw.csv](../data/topic40_variance_carry_3nm1_raw.csv)

---

## Summary

1. **Step-Drift Variance $\mathrm{Var}(X_t)$ ($10^{12} \to 10^{24}$, `200,000` odds/scale, $n > 10^6$):**
   - `1e12` (`11.37M` steps): `0.961272`
   - `1e18` (`20.99M` steps): `0.960916`
   - `1e24` (`30.57M` steps): `0.961263` (exact i.i.d. $\mathrm{Geom}(1/2)$ value $2(\ln 2)^2 = 0.960906$).
2. **Carry-Bit Fraction in $3n+1$ ($10^{24}$ Bulk, `30,613,546` steps):**
   - Mean carry-bit fraction per step = `0.484004` (vs `0.500000` random-bit reference).
3. **$3n-1$ Peak-Ratio Tail Exponent $\alpha$ ($10^{16}$, `200,000` odds):**
   - $R \cdot P(M(n)/n > R) = 2.69450, 2.49575, 2.50350, 2.45500, 2.36000$ across $R \in \{10, 25, 50, 100, 500\}$, giving $\alpha = 1.03021$ (Cramér-Lundberg $\alpha = 1$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic40_variance_carry_3nm1_runner.cpp -o /tmp/topic40_runner
/tmp/topic40_runner > data/topic40_variance_carry_3nm1_raw.csv
python3 scripts/topic40_analysis_and_plots.py
```

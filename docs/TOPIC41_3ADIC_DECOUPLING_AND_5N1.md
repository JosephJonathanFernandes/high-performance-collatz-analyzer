# Topic 41: 3-Adic Valuations ($10^{24}$), Mod-3 / 2-Adic Decoupling & $5n+1$ Growth

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-41-3adic-geom-decoupling-and-5n1`  
**Plot:** [data/3adic_decoupling_5n1.svg](../data/3adic_decoupling_5n1.svg)  
**Raw Data:** [data/topic41_3adic_decoupling_5n1_raw.csv](../data/topic41_3adic_decoupling_5n1_raw.csv)

---

## Summary

1. **3-Adic Valuations $v_3(n-1)$ vs $v_3(n+1)$ ($10^{24}$ Bulk, `30.50M` steps, $n > 10^6$):**
   - $v_3(n-1)$ ($n \equiv 1 \pmod 3$, `10,156,535` steps): `k=1`: `0.620328`, `k=2`: `0.269866`, `k=3`: `0.075676`, `k=4`: `0.034130`.
   - $v_3(n+1)$ ($n \equiv 2 \pmod 3$, `20,345,474` steps): `k=1`: `0.475914`, `k=2`: `0.257274`, `k=3`: `0.131976`, `k=4`: `0.134837`.
2. **Mod-3 / 2-Adic Decoupling ($10^{24}$ Bulk, `30.50M` steps):**
   - $P(v_2 = 1 \mid n \equiv 1 \pmod 3) = 0.499711$
   - $P(v_2 = 1 \mid n \equiv 2 \pmod 3) = 0.500047$ (exact `0.500000`).
3. **$5n+1$ Escape-Trajectory Growth Rate ($10^{12}$, `99,999` orbits, $K = 100$):**
   - $\mu_5 = +0.222901$ (exact $\ln(5/4) = +0.223144$), $\sigma_5 = 0.098256$ (exact $\sqrt{2(\ln 2)^2/100} = 0.098026$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic41_3adic_decoupling_5n1_runner.cpp -o /tmp/topic41_runner
/tmp/topic41_runner > data/topic41_3adic_decoupling_5n1_raw.csv
python3 scripts/topic41_analysis_and_plots.py
```

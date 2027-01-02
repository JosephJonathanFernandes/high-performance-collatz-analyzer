# Topic 47: Valuation Spectrum $S(\omega)$ ($10^{24}$), Joint $(n \bmod 3, v_2)$ & $(3n+1, 5n+1, 7n+1)$ Carry

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-47-spectrum-joint-mod3-and-carry`  
**Plot:** [data/spectrum_joint_carry.svg](../data/spectrum_joint_carry.svg)  
**Raw Data:** [data/topic47_spectrum_joint_carry_raw.csv](../data/topic47_spectrum_joint_carry_raw.csv)

---

## Summary

1. **Valuation Spectral Density $S(\omega)$ ($10^{24}$ Bulk, `200,000` orbits, $n > 10^6$):**
   - $S(\pi/4) = 2.10228$, $S(\pi/2) = 2.10462$, $S(3\pi/4) = 2.09944$, $S(\pi) = 2.09579$ (flat white-noise spectrum, $\Delta S < 0.009$).
2. **Joint $(n \bmod 3, v_2)$ Independence ($10^{24}$ Bulk, `30,536,295` steps):**
   - $\chi^2 = 2.4360$ ($\mathrm{df} = 3$, $z = -0.2303$) — **PASS**.
3. **$(3n+1, 5n+1, 7n+1)$ Carry-Bit Fraction ($10^{12}$, `100,000` odds each, $K = 60$):**
   - `3n+1`: `0.544056`, `5n+1`: `0.509341`, `7n+1`: `0.512294`.

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic47_spectrum_joint_carry_runner.cpp -o /tmp/topic47_runner
/tmp/topic47_runner > data/topic47_spectrum_joint_carry_raw.csv
python3 scripts/topic47_analysis_and_plots.py
```

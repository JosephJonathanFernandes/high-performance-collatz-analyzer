# Topic 36: Glide-Time Scale Invariance, $10^{24}$ Survival Tail & $3n-1$ Bulk $\mathrm{Geom}(1/2)$

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-36-glide-survival-and-3nm1-geom`  
**Plot:** [data/glide_survival_3nm1.svg](../data/glide_survival_3nm1.svg)  
**Raw Data:** [data/topic36_glide_survival_3nm1_raw.csv](../data/topic36_glide_survival_3nm1_raw.csv)

---

## Summary

1. **Glide-Time $G(n)$ Scale Invariance (`200,000` odds/scale):**
   - $10^{16}$: $\mathbb{E}[G(n)] = 3.50622$, $P(G=1) = 0.50203$, $P_{99} = 27$, $\max G = 133$.
   - $10^{24}$: $\mathbb{E}[G(n)] = 3.48918$, $P(G=1) = 0.50128$, $P_{99} = 27$, $\max G = 133$.
2. **$10^{24}$ Stopping-Time Survival Tail $P(K > T)$ (`200,000` odds):**
   - $T=150$: `0.850070`, $T=200$: `0.452430`, $T=250$: `0.140690`, $T=300$: `0.027195`, $T=350$: `0.003735`.
3. **$3n-1$ Bulk $\mathrm{Geom}(1/2)$ Law ($10^{16}$, `8,894,832` bulk steps, $n > 10^6$):**
   - $v=1$: `0.500155` (`0.500000`), $v=2$: `0.249816` (`0.250000`), $v=3$: `0.125023` (`0.125000`), $v=4$: `0.062526` (`0.062500`), $v=5$: `0.031229` (`0.031250`), $v=6$: `0.015602` (`0.015625`).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic36_glide_survival_3nm1_runner.cpp -o /tmp/topic36_runner
/tmp/topic36_runner > data/topic36_glide_survival_3nm1_raw.csv
python3 scripts/topic36_analysis_and_plots.py
```

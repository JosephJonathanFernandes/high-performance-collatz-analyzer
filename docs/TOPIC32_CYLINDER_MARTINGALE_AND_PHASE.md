# Topic 32: 2-Adic Cylinder Law, Martingale Peak Tail ($\alpha = 1$) & $(3n+1, 5n+1, 7n+1)$ Phase Transition

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-32-cylinder-martingale-tail`  
**Plot:** [data/cylinder_martingale_phase.svg](../data/cylinder_martingale_phase.svg)  
**Raw Data:** [data/topic32_cylinder_martingale_raw.csv](../data/topic32_cylinder_martingale_raw.csv)

---

## Summary

1. **2-Adic Cylinder Law & Conditional Residual Stopping Time ($10^{16}, 10^{24}$):** Conditioning on the first $m=8$ odd-step valuations $s_8 = \sum_{j=1}^8 v_j \in [10, 24]$ (`200,000` odds/scale, `0` overflows), the residual odd-step count $\mathbb{E}[K - 8 \mid s_8 = s]$ is linear in $s$ with slope `-2.43139` ($R^2 = 0.999650$) at $10^{16}$ and `-2.44396` ($R^2 = 0.998465$) at $10^{24}$, matching the exact renewal slope $-\ln 2 / \ln(4/3) = -2.40942$.
2. **Martingale Peak Tail $P(M(n)/n > R) \sim C / R$ ($10^{16}, 10^{24}$):** Across `400,000` orbits at $10^{16}$ and `200,000` orbits at $10^{24}$ (`0` overflows), $R \cdot P(M(n)/n > R)$ stays flat around `2.44 - 2.70` across $R \in [5, 1000]$, yielding power-law tail exponents $\alpha = 1.00878$ ($R^2 = 0.999768$) at $10^{16}$ and $\alpha = 1.00148$ ($R^2 = 0.999742$) at $10^{24}$, confirming the Cramér-Lundberg martingale exponent $\alpha = 1$.
3. **$(3n+1, 5n+1, 7n+1)$ Drift Phase Transition ($10^{12}$, $K_{\max} = 150$, `100,000` orbits each):**
   - `3n+1`: `91,279` terminated, `8,721` (`0.08721`) exceeded `150` steps, $\mu_{\text{emp}} = -0.283270$ (vs $\ln(3/4) = -0.287682$).
   - `5n+1`: `0` terminated, `100,000` (`1.00000`) escaped, $\mu_{\text{emp}} = +0.222661$ (vs $\ln(5/4) = +0.223144$).
   - `7n+1`: `0` terminated, `100,000` (`1.00000`) escaped, $\mu_{\text{emp}} = +0.559869$ (vs $\ln(7/4) = +0.559616$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic32_cylinder_martingale_runner.cpp -o /tmp/topic32_runner
/tmp/topic32_runner > data/topic32_cylinder_martingale_raw.csv
python3 scripts/topic32_analysis_and_plots.py
```

# Topic 31: $(V, K)$ Covariance Law, Valuation Markov Chain & $3n+d$ Bulk Universality

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-31-vr-markov-3nd-universality`  
**Plot:** [data/vr_markov_3nd.svg](../data/vr_markov_3nd.svg)  
**Raw Data:** [data/topic31_vr_markov_3nd_raw.csv](../data/topic31_vr_markov_3nd_raw.csv)

---

## Summary

We test three structural predictions of the 2-adic / renewal model of odd-accelerated Collatz dynamics:

1. **Joint $(V, K)$ Covariance & Variance Scaling ($10^6 \to 10^{24}$):** Across `200,000` odd starting values per scale (`0` overflows), the total valuation excess $V - 2K$ has normalized variance $\mathrm{Var}(V - 2K)/\mathbb{E}[K] \to 1.98480$ (exact i.i.d. $\mathrm{Geom}(1/2)$ value $2.00000$, $R^2 = 0.9236$ in $1/\ln n$ for $N \ge 10^{10}$) and covariance ratio $\mathrm{Cov}(K, V - 2K)/\mathrm{Var}(K) \to -0.415027$ (exact $\log_2(3/4) = -0.415037$, $R^2 = 0.9645$).
2. **$6 \times 6$ Valuation Transition Matrix ($10^{16}$, $\mathrm{df}=30$):** Testing consecutive valuation pairs $(v_t, v_{t+1})$ for $v \in \{1, 2, 3, 4, 5, \ge 6\}$ against independence ($P(v) = 2^{-v}$) yields $\chi^2 = 43.86$ ($z = +1.79$) in the fixed-40 window (`11,699,637` pairs) and $\chi^2 = 32.21$ ($z = +0.29$) in the bulk (`25,156,250` pairs), whereas the full-trajectory sample (`38,956,792` pairs) breaks independence ($\chi^2 = 389482.69$, $z = +50278.13$) due to the terminal funnel.
3. **$3n+d$ Bulk Universality ($10^{16}$, $d \in \{1, 5, 7, 11, 13\}$):** Across `100,000` coprime odd orbits per $d$ (`0` overflows), all five systems share the same bulk drift $\mu_{\text{step}} \approx -0.287682 = \ln(3/4)$ within $\pm 0.00057$, mean step count $\mathbb{E}[K] \approx 84.89$, and normalized cumulants $\kappa_2/\ln b \approx 41.7$ and $\kappa_3/\ln b \approx 1160$.

---

## 1. Joint $(V, K)$ Covariance & Variance Scaling ($10^6 \to 10^{24}$)

For an odd trajectory of $K$ odd steps with total 2-adic valuation $V = \sum_{t=1}^K v_t$, the stopping condition $\ln n_K \approx 0$ gives $V \ln 2 \approx \ln n_0 + K \ln 3$.

| Scale | $V/K$ | $\mathrm{Var}(V - 2K)/\mathbb{E}[K]$ | $\mathrm{Cov}(K, V - 2K)/\mathrm{Var}(K)$ |
| :--- | :---: | :---: | :---: |
| $10^6$ | `1.99386` | `1.80446` | `-0.414068` |
| $10^{12}$ | `1.99653` | `1.89880` | `-0.414590` |
| $10^{18}$ | `1.99802` | `1.92663` | `-0.414714` |
| $10^{24}$ | `1.99774` | `1.94913` | `-0.414797` |

- $1/\ln n$ asymptotes ($N \ge 10^{10}$):
  - $\mathrm{Var}(V - 2K)/\mathbb{E}[K] \to 1.98480$ (exact `2.00000`, $R^2 = 0.9236$)
  - $\mathrm{Cov}(K, V - 2K)/\mathrm{Var}(K) \to -0.415027$ (exact $\log_2(3/4) = -0.415037$, $R^2 = 0.9645$)

---

## 2. $6 \times 6$ Valuation Transition Matrix ($10^{16}$, $\mathrm{df}=30$)

| Window | Pairs | $\chi^2$ ($\mathrm{df}=30$) | $z$-score | Status |
| :--- | :---: | :---: | :---: | :---: |
| `FIXED40` | `11,699,637` | `43.86` | `+1.79` | **PASS ✓** |
| `BULK` | `25,156,250` | `32.21` | `+0.29` | **PASS ✓** |
| `FULL` | `38,956,792` | `389482.69` | `+50278.13` | Funnel-broken |

---

## 3. $3n+d$ Bulk Universality ($10^{16}$, `100,000` coprime orbits per $d$)

| System | $\mathbb{E}[K]$ | $\kappa_2/\ln b$ | $\kappa_3/\ln b$ | $\mu_{\text{step}}$ | $\Delta$ vs $\ln(3/4)$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $3n+1$ | `84.8943` | `41.695` | `1180.1` | `-0.287438` | `+0.000244` |
| $3n+5$ | `84.7987` | `42.044` | `1198.1` | `-0.287814` | `-0.000132` |
| $3n+7$ | `84.8522` | `41.463` | `1124.1` | `-0.287589` | `+0.000093` |
| $3n+11$ | `84.9276` | `41.457` | `1160.7` | `-0.287324` | `+0.000358` |
| $3n+13$ | `84.9830` | `41.948` | `1189.1` | `-0.287112` | `+0.000570` |

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic31_vr_markov_3nd_runner.cpp -o /tmp/topic31_runner
/tmp/topic31_runner > data/topic31_vr_markov_3nd_raw.csv
python3 scripts/topic31_analysis_and_plots.py
```

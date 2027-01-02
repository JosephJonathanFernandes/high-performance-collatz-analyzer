# Topic 42: Reverse-Tree Mod-3 Split, Extreme 2-Adic Contractions ($10^{24}$) & $5n+d$ Universality

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-42-reverse-tree-extreme-v2-and-5nd`  
**Plot:** [data/tree_v2_5nd.svg](../data/tree_v2_5nd.svg)  
**Raw Data:** [data/topic42_tree_v2_5nd_raw.csv](../data/topic42_tree_v2_5nd_raw.csv)

---

## Summary

1. **Reverse Collatz Tree Mod-3 Split ($n \le 10^7$, depth $\le 16$, `107,115` nodes):**
   - $n \equiv 0 \pmod 3$ (leaves): `0.332848`, $n \equiv 1 \pmod 3$: `0.333165`, $n \equiv 2 \pmod 3$: `0.333987` (exact $(1/3, 1/3, 1/3)$).
2. **Extreme 2-Adic Contractions ($10^{24}$ Bulk, `30,553,038` steps, $n > 10^6$):**
   - $v=8$: `3.8978e-03` (`3.9063e-03`), $v=10$: `9.7804e-04` (`9.7656e-04`), $v=12$: `2.4567e-04` (`2.4414e-04`), $v=14$: `6.0747e-05` (`6.1035e-05`), $v=16$: `1.5678e-05` (`1.5259e-05`).
3. **$5n+d$ Supercritical Growth Rate ($10^{12}$, `50,000` coprime orbits/$d$, $K = 100$):**
   - `5n+1`: $\mu_5 = 0.223209$, `5n+3`: `0.223387`, `5n+7`: `0.222099`, `5n+9`: `0.222695` (exact $\ln(5/4) = +0.223144$, $\sigma = 0.098026$).

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic42_tree_v2_5nd_runner.cpp -o /tmp/topic42_runner
/tmp/topic42_runner > data/topic42_tree_v2_5nd_raw.csv
python3 scripts/topic42_analysis_and_plots.py
```

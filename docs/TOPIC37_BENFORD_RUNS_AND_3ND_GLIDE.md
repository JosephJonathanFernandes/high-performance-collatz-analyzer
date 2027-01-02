# Topic 37: Benford's Law ($10^{24}$), Up/Down Run-Length Law & $3n+d$ Glide Universality

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-37-benford-runs-and-3nd-glide`  
**Plot:** [data/benford_runs_glide.svg](../data/benford_runs_glide.svg)  
**Raw Data:** [data/topic37_benford_runs_glide_raw.csv](../data/topic37_benford_runs_glide_raw.csv)

---

## Summary

1. **Benford's Law ($10^{24}$ Bulk, `30,587,463` iterates, $n > 10^6$):**
   - Total variation distance from $\log_{10}(1 + 1/d)$ is `0.000212` (`d=1`: `0.301198` vs `0.301030`, `d=2`: `0.176098` vs `0.176091`, `d=9`: `0.045784` vs `0.045757`).
2. **Up/Down Run-Length Law ($10^{24}$ Bulk, `15,389,199` runs):**
   - Mean run length $\mathbb{E}[L] = 1.987593$ (exact `2.000000`), with $P(L=1)=0.502161$, $P(L=2)=0.250522$, $P(L=3)=0.124790$.
3. **$3n+d$ Glide-Time Universality ($10^{16}$, `100,000` coprime orbits/$d$):**
   - `3n+1`: $\mathbb{E}[G] = 3.50832$, $P(G=1) = 0.50088$
   - `3n+5`: $\mathbb{E}[G] = 3.47778$, $P(G=1) = 0.50070$
   - `3n+7`: $\mathbb{E}[G] = 3.48343$, $P(G=1) = 0.50238$
   - `3n+11`: $\mathbb{E}[G] = 3.49442$, $P(G=1) = 0.49972$
   - `3n+13`: $\mathbb{E}[G] = 3.52342$, $P(G=1) = 0.49717$

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic37_benford_runs_glide_runner.cpp -o /tmp/topic37_runner
/tmp/topic37_runner > data/topic37_benford_runs_glide_raw.csv
python3 scripts/topic37_analysis_and_plots.py
```

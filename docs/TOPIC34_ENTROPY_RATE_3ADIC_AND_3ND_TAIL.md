# Topic 34: Block-Entropy Rate $h_{\text{KS}}$, 3-Adic $(1/3, 2/3)$ Law & $3n+d$ Peak-Tail Universality

**Status:** Computational research note (not peer-reviewed).  
**Branch:** `topic-34-entropy-rate-3adic-and-3nd-tail`  
**Plot:** [data/entropy_3adic_3nd_tail.svg](../data/entropy_3adic_3nd_tail.svg)  
**Raw Data:** [data/topic34_entropy_3adic_tail_raw.csv](../data/topic34_entropy_3adic_tail_raw.csv)

---

## Summary

1. **Block-Entropy Rate $H(v_1, \dots, v_L)/L$ ($10^{24}$, `30,007,223` 4-blocks, 6-bin $v \in \{1..5, \ge 6\}$):**
   - $L=1$: `1.917926` bits/step
   - $L=2$: `1.918756` bits/step
   - $L=3$: `1.919982` bits/step
   - $L=4$: `1.924297` bits/step (exact i.i.d. 6-bin maximum $1.9179$ bits/step; zero multi-step correlation).
2. **3-Adic Bulk Residue $(1/3, 2/3)$ Law ($n > 10^6$):**
   - $10^{16}$ (`17,760,172` steps): $n \equiv 0 \pmod 3$: `0`, $P(n \equiv 1 \pmod 3) = 0.333415$, $P(n \equiv 2 \pmod 3) = 0.666585$.
   - $10^{24}$ (`30,567,025` steps): $n \equiv 0 \pmod 3$: `0`, $P(n \equiv 1 \pmod 3) = 0.333320$, $P(n \equiv 2 \pmod 3) = 0.666680$.
   - Exact mechanism: $(3n+1)/2^v \equiv 2^{-v} \pmod 3$, which is $2 \pmod 3$ for odd $v$ ($P = 2/3$) and $1 \pmod 3$ for even $v$ ($P = 1/3$).
3. **$3n+d$ Peak-Ratio Tail Exponent $\alpha \approx 1$ ($10^{16}$, `100,000` coprime orbits/$d$):**
   - `3n+1`: $\alpha = 1.01629$
   - `3n+5`: $\alpha = 1.01949$
   - `3n+7`: $\alpha = 1.02337$
   - `3n+11`: $\alpha = 1.02770$
   - `3n+13`: $\alpha = 1.02616$

---

## Reproduction

```bash
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic34_entropy_3adic_tail_runner.cpp -o /tmp/topic34_runner
/tmp/topic34_runner > data/topic34_entropy_3adic_tail_raw.csv
python3 scripts/topic34_analysis_and_plots.py
```

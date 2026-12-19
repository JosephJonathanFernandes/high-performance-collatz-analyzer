# Perturbed (`+1`) Syracuse Random Walk vs. Exact 128-Bit Collatz Shells

> **Status:** `research notes, not peer reviewed`  
> **Reproducibility:** Every number and both vector figures below are regenerated deterministically by:
> ```bash
> python3 scripts/topic7_second_order_and_plots.py
> ```
> **Scope:** Tests whether adding the exact `+1` perturbation $\ln(1 + 1/(3e^{\text{pos}}))$ to the discrete Syracuse random walk closes the gap to exact 128-bit Collatz disjoint shells, and quantifies the second-order $O(1/x^2)$ residual. Nothing here proves the Collatz conjecture.

---

## 1. Pure vs. Perturbed (`+1`) Discrete Syracuse Random Walk

Comparing three models across 50,000 deterministic simulations per $x = \ln n$ (`seed = 20261219`):
1. **Zero-parameter Inverse Gaussian benchmark:** $\ln(3/4) - 2(\ln 2)^2/x$
2. **Pure discrete Syracuse RW:** $X_j = \ln 3 - V_j\ln 2$, $V_j \stackrel{\text{i.i.d.}}{\sim} \operatorname{Geom}(1/2)$
3. **Perturbed (`+1`) Syracuse RW:** Adds $\Delta\varepsilon_j = \ln(1 + 1/(3e^{\text{pos}}))$ at every step (for $\text{pos} < 35$)

| $x = \ln n$ | Zero-Param IG | Pure RW $\mathbb{E}[S/\tau]$ | Perturbed RW $\mathbb{E}[S/\tau]$ | RW $\langle \varepsilon/\tau \rangle$ | Pure $-$ IG | $x^2 \cdot (\text{Pure} - \text{IG})$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10.0$ | $-0.383773$ | $-0.390819$ | $-0.388943$ | $0.019101$ | $-0.007046$ | $-0.7046$ |
| $12.0$ | $-0.367758$ | $-0.371850$ | $-0.370644$ | $0.016331$ | $-0.004092$ | $-0.5893$ |
| $15.0$ | $-0.351742$ | $-0.356209$ | $-0.354442$ | $0.013183$ | $-0.004467$ | $-1.0051$ |
| $20.0$ | $-0.335727$ | $-0.336598$ | $-0.336514$ | $0.010072$ | $-0.000871$ | $-0.3482$ |
| $25.0$ | $-0.326118$ | $-0.327697$ | $-0.326968$ | $0.008103$ | $-0.001578$ | $-0.9865$ |
| $30.0$ | $-0.319712$ | $-0.320138$ | $-0.319837$ | $0.006841$ | $-0.000425$ | $-0.3827$ |

---

## 2. Direct Comparison Against Exact 128-Bit Collatz Shell `(50B, 100B]`

At the largest exact disjoint shell `(50B, 100B]` (mean $\ln n = 25.0216$, 25,000,000,000 odd integers):

| Model / Measurement | Mean Drift per Odd Step | Gap vs. Real Collatz |
|---|---:|---:|
| Zero-parameter IG ($\ln(3/4) - \sigma^2/x$) | $-0.326085$ | $+0.000178$ |
| Pure discrete Syracuse RW ($x = 25.0$) | $-0.327697$ | $+0.001790$ |
| Perturbed (`+1`) Syracuse RW ($x = 25.0$) | $-0.326968$ | **$+0.001061$** *(41% smaller)* |
| **Real exact 128-bit Collatz `(50B, 100B]`** | **$-0.325907$** | $0$ |

**Important methodological caveat on $\langle \varepsilon/\tau \rangle$ vs. $\langle \varepsilon/K \rangle$:** In the continuous perturbed RW, `pos` can approach `0` ($e^{\text{pos}} \approx 1$) before stopping, giving $\langle \varepsilon/\tau \rangle = 0.008103$. In real Collatz trajectories, every intermediate odd iterate is strictly $\ge 3$ and terminates at $n = 1$, giving $\langle \varepsilon/K \rangle = 0.001933$. A discrete-state integer-floor approximation would further tighten the small-$n$ boundary behavior.

---

## 3. Vector Figures

![Disjoint-Shell Collatz Drift Scaling](../data/disjoint_shell_scaling.svg)

![Exact Renewal Overshoot Cancellation & Real Collatz Shells](../data/renewal_cancellation.svg)

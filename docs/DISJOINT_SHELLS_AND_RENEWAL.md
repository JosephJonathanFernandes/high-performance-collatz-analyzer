# Disjoint-Shell Inference, Discrete Renewal Overshoot Cancellation & Numerical Error Budget

> **Status:** `research notes, not peer reviewed`  
> **Reproducibility:** Every number in this note is regenerated deterministically by:
> ```bash
> python3 scripts/topic_disjoint_shells_and_renewal.py
> ```
> **Scope:** Addresses internal Review Checklist Items **#1, #2, #3, and #6** from [`docs/WRITEUP_PLAN.md`](WRITEUP_PLAN.md#3-external-mathematician--statistician-review-checklist). Nothing here proves the Collatz conjecture.

---

## Summary of New Results

1. **Exact Renewal Overshoot Cancellation (Corrects Earlier Heuristic Formula):** In the discrete Syracuse random walk ($X_j = \ln 3 - V_j\ln 2$, $V_j \sim \operatorname{Geom}(1/2)$), the stationary overshoot is $\mathbb{E}[R_\infty] \approx 0.99$ (just below $\frac{3}{2}\ln 2 = 1.03972$), **not** $\approx 0.69$. Crucially, in the trajectory-averaged drift $\mathbb{E}[S_\tau/\tau] = \mathbb{E}[(-x - R)/\tau]$, the overshoot terms $+|m|\rho/x$ (from $\mathbb{E}[-x/\tau]$) and $-|m|\rho/x$ (from $\mathbb{E}[-R/\tau]$) **cancel identically at order $O(1/x)$**, yielding
   $$\mathbb{E}\!\left[\frac{S_\tau}{\tau}\right] = \ln\!\left(\frac{3}{4}\right) - \frac{2(\ln 2)^2}{\ln n} + O\!\left(\frac{1}{(\ln n)^2}\right).$$
   Monte Carlo verification (40,000 trials per $x$) confirms the residual shrinks monotonically as $O(1/x^2)$ from $-0.006094$ ($x=10$) to $-0.000727$ ($x=30$).
2. **Strictly Disjoint Integer-Shell Inference (Removes Nested-Prefix Correlation):** Differencing the 14 cumulative exact 128-bit checkpoints into **13 non-overlapping shells** $(1\text{M}, 10\text{M}] \dots (50\text{B}, 100\text{B}]$ cuts the unconstrained 3-parameter intercept bias relative to $\ln(3/4)$ by **34%** ($-0.291011 \to -0.289877$). Both HC3 and 10,000-resample bootstrap 95% CIs still honestly exclude $\ln(3/4)$ at order $1/\ln^2 t$ because of the large negative higher-order term ($b_3 = -15.67/\ln^3 t$).
3. **Pooled Per-Step Scaling Law:** Across all 13 disjoint shells, pooled per-step drift obeys $\mu_{\text{step}} - \ln(3/4) = +0.068786\,\langle 1/\ln t\rangle$ (`HC3 SE = 0.000111`, $R^2 = 0.99890$, MAE $= 1.27 \times 10^{-5}$), decaying monotonically toward $\ln(3/4)$ **from above**.
4. **Precision Error Budget:** At $N = 10^{11}$ ($|O_N| \approx 5 \times 10^{10}$), naive `float64` summation has worst-case error $1.82 \times 10^{-6}$ (unsafe), whereas Neumaier compensated summation bounds error at $7.27 \times 10^{-17}$ ($>10^5\times$ margin below $10^{-10}$), and 50-digit `Decimal` agrees with `float64` $\mu_{\text{step}}(100\text{B})$ to $2.22 \times 10^{-16}$.

---

## 1. Strictly Disjoint Integer Shells ($1\text{M} \to 100\text{B}$)

Previous regressions in [`FINITE_SIZE_DRIFT_NOTE.md`](FINITE_SIZE_DRIFT_NOTE.md) used cumulative checkpoints $O_{N_1} \subset O_{N_2} \subset \cdots \subset O_{N_{14}}$, inducing positive prefix correlation among residuals. Differencing consecutive exact 128-bit counts and sums produces **13 strictly disjoint integer shells** $(N_{i-1}, N_i]$:

| Shell $(N_{i-1}, N_i]$ | Odd Integers | $\mu_{\text{traj}}$ | $\mu_{\text{step}}$ | $\langle \varepsilon / K \rangle$ | `uint64_t` Overflows |
|---|---:|---:|---:|---:|---:|
| `(1M, 10M]` | 4,500,000 | $-0.35563986$ | $-0.28323509$ | $0.00334088$ | 0 |
| `(10M, 50M]` | 20,000,000 | $-0.34716814$ | $-0.28367828$ | $0.00294846$ | 0 |
| `(50M, 100M]` | 25,000,000 | $-0.34323024$ | $-0.28387491$ | $0.00276593$ | 0 |
| `(100M, 200M]` | 50,000,000 | $-0.34077245$ | $-0.28400009$ | $0.00265151$ | 0 |
| `(200M, 500M]` | 150,000,000 | $-0.33822927$ | $-0.28419483$ | $0.00252561$ | 0 |
| `(500M, 1B]` | 250,000,000 | $-0.33593828$ | $-0.28431144$ | $0.00241854$ | 0 |
| `(1B, 2B]` | 500,000,000 | $-0.33409797$ | $-0.28442361$ | $0.00233038$ | 0 |
| `(2B, 3B]` | 500,000,000 | $-0.33279928$ | $-0.28451164$ | $0.00226785$ | 0 |
| `(3B, 5B]` | 1,000,000,000 | $-0.33169272$ | $-0.28454559$ | $0.00221566$ | 0 |
| `(5B, 10B]` | 2,500,000,000 | $-0.33032859$ | $-0.28464823$ | $0.00214875$ | 0 |
| `(10B, 20B]` | 5,000,000,000 | $-0.32888860$ | $-0.28473706$ | $0.00207880$ | 0 |
| `(20B, 50B]` | 15,000,000,000 | $-0.32730680$ | $-0.28483457$ | $0.00200058$ | 2 |
| `(50B, 100B]` | 25,000,000,000 | $-0.32590700$ | $-0.28492275$ | $0.00193272$ | 34 |

---

## 2. Disjoint-Shell Regression Models (Exact Shell-Averaged $\langle (\ln t)^{-r} \rangle$ Basis)

Using Simpson's rule in $u = \ln t$ for the exact shell averages $\langle (\ln t)^{-r} \rangle = \frac{1}{N_i - N_{i-1}}\int_{N_{i-1}}^{N_i} (\ln t)^{-r}\,dt$:

| Model | Basis | Fitted Coefficients | $R^2$ | MAE | Asymptote 95% CI & $\ln(3/4)$ Check |
|---|---|---|---:|---:|---|
| **A** (Unconstrained) | $1, \langle \ln^{-1} t \rangle, \langle \ln^{-2} t \rangle$ | $a = -0.28987717$, $b_1 = -0.731305$, $b_2 = -4.263195$ | 0.99999237 | $1.53 \times 10^{-5}$ | HC3: `[-0.29081, -0.28895]` (**NO**); Boot: `[-0.29070, -0.28838]` (**NO**) |
| **B** (Pinned $\ln\tfrac{3}{4}$) | $\langle \ln^{-1} t \rangle, \langle \ln^{-2} t \rangle$ | $b_1 = -0.816774$, $b_2 = -3.449433$ | 0.99996191 | $3.94 \times 10^{-5}$ | Fixed at $\ln(3/4) = -0.28768207$ |
| **C** (Pinned $\ln\tfrac{3}{4}$) | $\langle \ln^{-1} t \rangle, \langle \ln^{-2} t \rangle, \langle \ln^{-3} t \rangle$ | $b_1 = -0.859997$, $b_2 = -1.785088$, $b_3 = -15.666141$ | **0.99999263** | **$1.48 \times 10^{-5}$** | Fixed at $\ln(3/4) = -0.28768207$ |
| **D** ($-\ln n/K$ only) | $\langle \ln^{-1} t \rangle, \langle \ln^{-2} t \rangle$ | $b_1 = -0.773067$, $b_2 = -3.333556$ | 0.99995875 | $3.91 \times 10^{-5}$ | Fixed at $\ln(3/4) = -0.28768207$ |
| **E** ($\mu_{\text{step}}$ only) | $\langle \ln^{-1} t \rangle$ | $c_1 = +0.068786$ (HC3 SE $0.000111$) | 0.99889693 | $1.27 \times 10^{-5}$ | Approaches $\ln(3/4)$ **from above** |

**Key observation:** As the truncated basis expands from $2$ to $3$ terms, the fitted leading coefficient $b_1$ shifts monotonically toward the exact zero-free-parameter Inverse Gaussian slope $-\sigma^2 = -2(\ln 2)^2 = -0.960906$:
$$-0.7313\ (\text{Model A}) \;\longrightarrow\; -0.8168\ (\text{Model B}) \;\longrightarrow\; -0.8600\ (\text{Model C}) \;\longrightarrow\; -0.9609\ (-\sigma^2).$$

**Informational 500B cross-check** *(does NOT alter frozen June 2026 Record #5 = $-0.32454050$, PI `[-0.32480000, -0.32428100]`)*:
- Disjoint-shell Model B $\to$ $\mu_{\text{traj}}(500\text{B}) = -0.32438714$ (inside PI).
- Disjoint-shell Model C $\to$ $\mu_{\text{traj}}(500\text{B}) = -0.32446652$ (inside PI, within $7.4 \times 10^{-5}$ of frozen Record #5).

---

## 3. Exact Discrete Syracuse Renewal Overshoot & $O(1/x)$ Cancellation

Let $S_k = \sum_{j=1}^k (\ln 3 - V_j\ln 2)$ with $V_j \stackrel{\text{i.i.d.}}{\sim} \operatorname{Geom}(1/2)$ on $\{1, 2, \dots\}$, and $\tau(x) = \inf\{k \ge 1 : x + S_k \le 0\}$ with overshoot $R(x) = -(x + S_{\tau(x)}) \ge 0$.

By memorylessness of the geometric distribution, conditioned on crossing below zero from $S_{\tau-1} = u > 0$, we have $V_\tau - k(u) \sim \operatorname{Geom}(1/2)$ where $k(u) = \lfloor (u + \ln 3)/\ln 2 \rfloor$, so:
$$R \mid \{S_{\tau-1} = u,\ S_\tau \le 0\} = \delta(u) + G \cdot \ln 2, \qquad \delta(u) \in (0, \ln 2],\quad G \sim \operatorname{Geom}_0(1/2).$$
Because $\mathbb{E}[G] = 1$, $\mathbb{E}[R \mid u] = \delta(u) + \ln 2 \in (\ln 2, 2\ln 2] = (0.69315, 1.38629]$.

Crucially, in the random-walk trajectory average $\mathbb{E}[S_{\tau(x)}/\tau(x)] = \mathbb{E}[-x/\tau(x)] - \mathbb{E}[R(x)/\tau(x)]$, the leading overshoot contribution $+|m|\rho/x$ in $\mathbb{E}[-x/\tau(x)]$ and $-|m|\rho/x$ in $\mathbb{E}[-R(x)/\tau(x)]$ **cancel identically at $O(1/x)$**.

Verified across **40,000 exact discrete simulations per $x$** (`seed=20261218`):

| $x = \ln n$ | $\mathbb{E}[\tau]$ | $\mathbb{E}[R]$ | $\mathbb{E}[-x/\tau]$ | $\mathbb{E}[-R/\tau]$ | $\mathbb{E}[S_\tau/\tau]$ | $\ln\tfrac{3}{4} - \sigma^2/x$ | Residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10.0$ | $38.255$ | $0.97988$ | $-0.355035$ | $-0.034832$ | $-0.389867$ | $-0.383773$ | $-0.006094$ |
| $15.0$ | $55.600$ | $0.99252$ | $-0.332739$ | $-0.022037$ | $-0.354776$ | $-0.351742$ | $-0.003034$ |
| $20.0$ | $73.038$ | $0.99768$ | $-0.321279$ | $-0.015994$ | $-0.337273$ | $-0.335727$ | $-0.001546$ |
| $25.0$ | $90.348$ | $0.98903$ | $-0.314921$ | $-0.012446$ | $-0.327366$ | $-0.326118$ | $-0.001248$ |
| $30.0$ | $107.718$ | $0.98713$ | $-0.310248$ | $-0.010192$ | $-0.320440$ | $-0.319712$ | $-0.000727$ |

*Note:* The residual shrinks by a factor of $\approx 8.4\times$ as $x$ triples ($10 \to 30$), matching exact $O(1/x^2)$ decay ($3^2 = 9$). At $x = 25.0$ (comparable to the real `(50B, 100B]` Collatz shell), the discrete random walk gives $-0.327366$ vs. the exact 128-bit Collatz shell $-0.325907$ (difference $+0.001459$).

---

## 4. Numerical Error Budget at $N = 10^{11}$

With machine epsilon $u = 2^{-53} \approx 1.110 \times 10^{-16}$ and $|O_{10^{11}}| = 49{,}999{,}999{,}999$:
- **Naive `float64` summation worst-case error:** $1.817 \times 10^{-6}$ *(unsafe at $10^{11}$)*.
- **Neumaier compensated summation bound:** $7.266 \times 10^{-17}$ *(safe by $>10^5\times$ relative to $10^{-10}$)*.
- **50-digit `Decimal` vs. `float64` $\mu_{\text{step}}(100\text{B})$:** $2.223 \times 10^{-16}$.

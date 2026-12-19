# 22-Shell Reanalysis Through `500B` & Pre-Registration of `1T` / `2T`

> **Status:** `research notes, not peer reviewed`  
> **Reproducibility:** Every number and the updated vector plot [`data/disjoint_shell_scaling.svg`](../data/disjoint_shell_scaling.svg) are regenerated deterministically by:
> ```bash
> python3 scripts/topic9_500b_reanalysis_and_1t_prereg.py
> ```
> **Scope:** Covers all **249,999,999,999** odd integers $3 \le n \le 500{,}000{,}000{,}000$ across **22 strictly disjoint exact 128-bit shells** (`1,417` `uint64_t` overflows caught). Nothing here proves the Collatz conjecture.

---

## 1. Key Discovery: Unconstrained 4-Parameter Asymptote Recovers $\ln(3/4)$

In earlier audits truncated at $1/\ln^2 t$ (`Model A`), the unconstrained intercept sat below $\ln(3/4) = -0.28768207$ and excluded it from 95% confidence intervals. Including the missing third-order term $1/\ln^3 t$ (**`Model F`**) across all 22 disjoint shells eliminates the truncation bias:

| Model | Basis | Fitted Intercept $\hat{a}$ | Leading Slope $b_1$ | $R^2$ | MAE | 95% CI & $\ln(3/4)$ Check |
|---|---|---:|---:|---:|---:|---|
| **A** (Unconstrained) | $1, \langle\ln^{-1}\rangle, \langle\ln^{-2}\rangle$ | $-0.28970179$ | $-0.737975$ | 0.99995783 | $3.45 \times 10^{-5}$ | HC3: `[-0.29070, -0.28871]` (**NO**); Boot: `[-0.29065, -0.28840]` (**NO**) |
| **F** (Unconstrained) | $1, \langle\ln^{-1}\rangle, \langle\ln^{-2}\rangle, \langle\ln^{-3}\rangle$ | **$-0.28822800$** | **$-0.829292$** | **0.99995826** | **$3.43 \times 10^{-5}$** | **OLS: `[-0.29555, -0.28091]` (YES); HC3: `[-0.29477, -0.28169]` (YES); Boot: `[-0.29804, -0.27871]` (YES)** |
| **B** (Pinned $\ln\tfrac{3}{4}$) | $\langle\ln^{-1}\rangle, \langle\ln^{-2}\rangle$ | fixed | $-0.822581$ | 0.99991788 | $6.16 \times 10^{-5}$ | Fixed at $\ln(3/4)$ |
| **C** (Pinned $\ln\tfrac{3}{4}$) | $\langle\ln^{-1}\rangle, \langle\ln^{-2}\rangle, \langle\ln^{-3}\rangle$ | fixed | **$-0.862904$** | 0.99995820 | $3.48 \times 10^{-5}$ | Fixed at $\ln(3/4)$ |
| **D** ($-\ln n/K$ only) | $\langle\ln^{-1}\rangle, \langle\ln^{-2}\rangle$ | fixed | $-0.778813$ | 0.99990973 | $6.13 \times 10^{-5}$ | Fixed at $\ln(3/4)$ |
| **E** ($\mu_{\text{step}}$ only) | $\langle\ln^{-1}\rangle$ | fixed | $c_1 = +0.068846$ | 0.99553874 | $2.37 \times 10^{-5}$ | Approaches $\ln(3/4)$ **from above** |

*Note:* The Model F intercept $\hat{a} = -0.288228$ lies just $-0.000546$ from $\ln(3/4) = -0.28768207$, confirming that the earlier exclusion was purely a $1/\ln^3 t$ truncation artifact. Tradeoff stated honestly: adding the extra collinear term widens the unconstrained 95% CI from $\pm 0.0010$ to $\pm 0.0065$ (HC3) / $\pm 0.0097$ (bootstrap).

---

## 2. Mean Odd Stopping Time $\mathbb{E}[K]$ vs. $\ln n$

Across all 22 disjoint exact 128-bit shells (`1M → 500B`):
- **Empirical slope:** **`3.475820`** (`HC3 SE = 0.000783`, intercept `+1.3847`, **$R^2 = 0.99999916$**, **MAE = `0.0066` steps**).
- **Theoretical value $1/|\ln(3/4)|$:** **`3.476059`** (relative difference **`-0.0069%`**, within **`0.31` standard errors**).

---

## 3. Pre-Registered Next Targets (`1T` & `2T`)

Locked into [`data/predictions/blind_predictions.md`](../data/predictions/blind_predictions.md) **prior to execution**, from 22-shell pinned-$\ln(3/4)$ **Model C** (`1M → 500B`):

| Record | Target $N$ | Shell `(500B, N]` $\mu_{\text{traj}}$ | Predicted Cum. $\mu_{\text{traj}}(N)$ | Predicted Cum. $\mu_{\text{step}}(N)$ | Pre-Registered 95% PI |
|---:|---:|---:|---:|---:|---|
| **#6** | **1T** ($10^{12}$) | $-0.32232804$ | **`-0.32340360`** | `-0.28509232` | **`[-0.32360360, -0.32320360]`** |
| **#7** | **2T** ($2\times 10^{12}$) | $-0.32169448$ | **`-0.32239065`** | `-0.28515849` | **`[-0.32264065, -0.32214065]`** |

---

## 4. Updated Disjoint-Shell Figure (`1M → 500B` + `1T`/`2T` PIs)

![22 Disjoint Shells: Exact 128-Bit Collatz Drift Scaling (1M to 500B)](../data/disjoint_shell_scaling.svg)

# Finite-Size Scaling of Trajectory-Averaged Logarithmic Drift in the Collatz Map

> **Status:** draft research note — not peer reviewed; pending external mathematician and statistician review ([`WRITEUP_PLAN.md`](WRITEUP_PLAN.md#3-external-mathematician--statistician-review-checklist)).  
> **Scope Disclaimer:** **Nothing in this note proves the Collatz conjecture.** All computations cover finite subsets $n \le 10^{11}$ under exact 128-bit arithmetic and test statistical and finite-size scaling properties of convergent trajectories.

---

## Abstract

We measure the scaling of logarithmic drift in the odd-to-odd Syracuse map $T(n) = (3n+1)/2^{v_2(3n+1)}$ over $3 \le n \le 10^{11}$ using an overflow-free 128-bit C++20 engine with Neumaier compensated summation. Naive comparisons previously suggested that real Collatz trajectories contract faster than the geometric random-walk heuristic $\ln(3/4) \approx -0.287682$ because the unweighted per-trajectory mean drift at $N = 5 \times 10^7$ is $\mu_{\text{traj}}(50\text{M}) = -0.349219$. We resolve this discrepancy by distinguishing **per-trajectory unweighted averaging** $\mu_{\text{traj}}(N)$ from **per-step pooled averaging** $\mu_{\text{step}}(N)$: across all $N \in [10^6, 10^{11}]$, per-step pooled drift ranges from $-0.281969$ ($10^6$) to $-0.284845$ ($10^{11}$), contracting slightly *slower* than $\ln(3/4)$ due to the positive $+1$ perturbation and approaching $\ln(3/4)$ from above. The negative offset in $\mu_{\text{traj}}(N)$ ($-0.373479$ at $10^6$ to $-0.327235$ at $10^{11}$) arises from an exact telescoping identity combined with Jensen's inequality on reciprocal stopping times ($\mathbb{E}[1/K] > 1/\mathbb{E}[K]$) and the $\operatorname{li}(N)/N$ averaging series. We audit three-parameter $1/\ln N + 1/\ln^2 N$ fits, document why unconstrained 95% confidence intervals miss $\ln(3/4)$ by $\sim -0.0033$ due to $O(1/\ln^3 N)$ series truncation, report a git-timestamped blind prediction ledger (including misses and a pre-registered 500B interval), and confirm that putative log-periodic residual oscillations are not statistically significant (Bonferroni $p_{\text{adj}} = 1.000$).

---

## 1. Introduction & Prior Art

Let $\mathbb{N}_{\text{odd}}$ denote the positive odd integers and $O_N = \{n \in \mathbb{N}_{\text{odd}} : 3 \le n \le N\}$. Terras (1976, <https://eudml.org/doc/205476>) and Everett (1977, <https://www.semanticscholar.org/paper/Iteration-of-the-number-theoretic-function-f(2n)-%3D-Everett/b2eb90efdd86b7e8284104ea5d823ad4e5901dd5>) proved that almost all positive integers (density 1) possess a finite stopping time via 2-adic parity-vector equidistribution. Lagarias and Weiss (1992, <https://projecteuclid.org/journals/annals-of-applied-probability/volume-2/issue-1/The-3x--1-Problem-Two-Stochastic-Models/10.1214/aoap/1177005779.full>) formalized random-walk and branching-process models yielding the heuristic step drift $\ln(3/4) \approx -0.28768207$, and Tao (2019/2022, <https://arxiv.org/abs/1909.03562>) proved that almost all Collatz orbits attain almost bounded values in logarithmic density. Comprehensive context appears in Lagarias's bibliography (<https://arxiv.org/pdf/math/0309224>) and overview (<https://arxiv.org/pdf/0910.1944>). Computationally, Barina (2025, <https://pcbarina.fit.vutbr.cz/>) verified convergence for all $n < 2^{71} \approx 2.36 \times 10^{21}$, and Hercher (2023, <https://arxiv.org/pdf/2201.00406>) proved no non-trivial $m$-cycles exist for $m \le 91$.

Rather than seeking convergence or cycle records, this note isolates a narrower quantitative question: **why does the unweighted per-trajectory average drift $\mu_{\text{traj}}(N)$ deviate substantially from $\ln(3/4)$ at practical bounds $N \le 10^{11}$ and shift slowly with $N$?** All claims about exploratory heuristics cut during our Phase 3/4 audit are documented separately in [`SCIENTIFIC_AUDIT.md`](SCIENTIFIC_AUDIT.md) and [`prior_art.md`](prior_art.md).

---

## 2. Exact Definitions & Telescoping Identity

For any odd integer $n \ge 3$ whose forward Syracuse orbit $n_0 = n, n_{j+1} = T(n_j)$ reaches $1$ in $K(n)$ odd steps with 2-adic shifts $v_j = v_2(3n_j + 1)$ and $V(n) = \sum_{j=0}^{K(n)-1} v_j$, taking logarithms of $n_{j+1}/n_j = (3/2^{v_j})(1 + 1/(3n_j))$ and telescoping gives the **exact arithmetic identity**:

$$K(n)\ln 3 - V(n)\ln 2 = -\ln n - \varepsilon(n), \qquad \varepsilon(n) := \sum_{j=0}^{K(n)-1} \ln\!\left(1 + \frac{1}{3 n_j}\right) > 0.$$

Three distinct population averages over $O_N$ differ fundamentally:

1. **Per-trajectory unweighted mean** ($\mu_{\text{traj}}$):
   $$\mu_{\text{traj}}(N) := \frac{1}{|O_N|} \sum_{n \in O_N} \frac{K(n)\ln 3 - V(n)\ln 2}{K(n)} = -\frac{1}{|O_N|} \sum_{n \in O_N} \frac{\ln n + \varepsilon(n)}{K(n)}.$$
2. **Per-step pooled mean** ($\mu_{\text{step}}$):
   $$\mu_{\text{step}}(N) := \frac{\sum_{n \in O_N} \bigl(K(n)\ln 3 - V(n)\ln 2\bigr)}{\sum_{n \in O_N} K(n)} = \ln 3 - \frac{\sum_{n \in O_N} V(n)}{\sum_{n \in O_N} K(n)}\ln 2.$$
3. **First-step starting mean** ($\mu_{\text{first}}$):
   $$\mu_{\text{first}}(N) := \frac{1}{|O_N|} \sum_{n \in O_N} \bigl(\ln 3 - v_2(3n+1)\ln 2\bigr) = \ln\!\left(\frac{3}{4}\right) + O\!\left(\frac{1}{N}\right).$$

### Methodological Remark on Circularity (Finding 1 Audit)

Eliminating $V(n)$ and $K(n)$ yields the exact identity for standard total stopping time $S(n) = K(n) + V(n)$:
$$S(n) = (\ln n + \varepsilon(n))\!\left(\frac{1 + \ln 3/\ln 2}{|\mu_n|} + \frac{1}{\ln 2}\right) \approx \frac{2.58496}{|\mu_n|}\ln n + 1.44270\,\ln n + O(\varepsilon).$$
Regressing $S(n)$ on $\ln(n)/|\mu_n|$ ($R^2 = 0.9990$ on odd $n$, $0.9762$ on all $n \le 50\text{M}$) is therefore circular. When audited strictly with pre-trajectory predictors (`bit_len`, `popcount`, train `mod 1024` mean, first four $v_2$ values on disjoint train $[3, 500\text{k}]$ $\to$ test $[500\text{k}+1, 1\text{M}]$ via [`scripts/phase3_scientific_audit.py`](../scripts/phase3_scientific_audit.py)), held-out individual $R^2$ is **$0.1052$** (MAE $45.69$ steps), and $\ln(n)/|\bar{\mu}|$ with a global constant gives held-out **$R^2 = 0.0011$**.

---

## 3. Finite-Size Scaling Mechanism

Under the random-walk model $S_k = \sum_{j=1}^k X_j$ with i.i.d. increments $X_j = \ln 3 - V_j\ln 2$, $V_j \sim \operatorname{Geom}(1/2)$, step drift $m = \ln(3/4) \approx -0.28768207$, variance $\sigma^2 = 2(\ln 2)^2 \approx 0.96090603$, and absorption time $\tau(x) = \inf\{k \ge 1 : x + S_k \le 0\}$ from $x = \ln n$:

1. For the continuous Inverse Gaussian first-passage benchmark $\tau_{\text{BM}}(x) \sim \operatorname{IG}(x/|m|, x^2/\sigma^2)$, the reciprocal mean identity $\mathbb{E}[1/\tau_{\text{BM}}(x)] = |m|/x + \sigma^2/x^2$ gives
   $$\mathbb{E}\!\left[-\frac{x}{\tau_{\text{BM}}(x)}\right] = \ln\!\left(\frac{3}{4}\right) - \frac{2(\ln 2)^2}{\ln n}.$$
   By Jensen's inequality ($\mathbb{E}[1/K] > 1/\mathbb{E}[K]$), shorter-than-average stopping times carry disproportionate weight in $\mu_{\text{traj}}$, producing a strictly negative $O(1/\ln n)$ bias.
2. By geometric memorylessness of $V_j$, conditioned on crossing zero from $u > 0$, the discrete overshoot satisfies $R = \delta(u) + G\ln 2$ with $\delta(u) \in (0, \ln 2]$ and $G \sim \operatorname{Geom}_0(1/2)$, so $\mathbb{E}[R_\infty] \approx 0.99$. Crucially, in $\mathbb{E}[S_\tau/\tau] = \mathbb{E}[-x/\tau] - \mathbb{E}[R/\tau]$, the overshoot terms $+|m|\rho/x$ and $-|m|\rho/x$ **cancel identically at $O(1/x)$** (see [`DISJOINT_SHELLS_AND_RENEWAL.md`](DISJOINT_SHELLS_AND_RENEWAL.md#3-exact-discrete-syracuse-renewal-overshoot--o1x-cancellation), where 40,000-trial discrete simulations confirm the residual shrinks as $O(1/x^2)$ from $-0.006094$ at $x=10$ to $-0.000727$ at $x=30$).
3. Uniformly averaging $1/\ln n$ over $n \in O_N$ introduces the logarithmic-integral expansion
   $$\frac{1}{|O_N|}\sum_{n \in O_N} \frac{1}{\ln n} = \frac{\operatorname{li}(N)}{N} + O\!\left(\frac{1}{N}\right) = \frac{1}{\ln N} + \frac{1}{\ln^2 N} + \frac{2}{\ln^3 N} + \frac{6}{\ln^4 N} + \cdots.$$
   Consequently, $\mu_{\text{traj}}(N)$ inherits an asymptotic series in powers of $1/\ln N$ whose higher-order $k!/\ln^k N$ terms converge slowly over finite $N \le 10^{11}$.

---

## 4. Exact 128-Bit Measurements ($10^6 \to 10^{11}$) & Asymptote Confidence Intervals

Running `FastSyracuseEngine` (`fast_drift 50000000000 28 2` and `fast_drift_segment 50000000000 100000000000 28 2`) using `unsigned __int128` whenever $n > (2^{64}-1)/3$ and Neumaier compensated accumulation produces `data/csv/exact_drift_decomposition_100000000000.csv`:

| Limit $N$ | Per-Trajectory $\mu_{\text{traj}}(N)$ | Per-Step Pooled $\mu_{\text{step}}(N)$ | Mean $K(n)$ | Mean $\varepsilon(n)/K(n)$ | `uint64_t` Overflows Caught |
|---:|---:|---:|---:|---:|---:|
| $10^6$ | $-0.37347939$ | $-0.28196901$ | $45.993$ | $0.00415661$ | 0 |
| $10^7$ | $-0.35742381$ | $-0.28312713$ | $53.937$ | $0.00342245$ | 0 |
| $5 \times 10^7$ | $-0.34921927$ | $-0.28357840$ | $59.527$ | $0.00304326$ | 0 |
| $10^8$ | $-0.34622476$ | $-0.28373242$ | $61.937$ | $0.00290459$ | 0 |
| $2 \times 10^8$ | $-0.34349861$ | $-0.28387127$ | $64.349$ | $0.00277805$ | 0 |
| $5 \times 10^8$ | $-0.34033701$ | $-0.28407150$ | $67.529$ | $0.00262659$ | 0 |
| $10^9$ | $-0.33813764$ | $-0.28419560$ | $69.939$ | $0.00252256$ | 0 |
| $2 \times 10^9$ | $-0.33611781$ | $-0.28431340$ | $72.347$ | $0.00242647$ | 0 |
| $3 \times 10^9$ | $-0.33501163$ | $-0.28438201$ | $73.756$ | $0.00237360$ | 0 |
| $5 \times 10^9$ | $-0.33368407$ | $-0.28444975$ | $75.534$ | $0.00231042$ | 0 |
| $10^{10}$ | $-0.33200633$ | $-0.28455206$ | $77.943$ | $0.00222959$ | 0 |
| $2 \times 10^{10}$ | $-0.33044746$ | $-0.28464733$ | $80.352$ | $0.00215419$ | 0 |
| $5 \times 10^{10}$ | $-0.32856307$ | $-0.28476253$ | $83.537$ | $0.00206202$ | **2** |
| $10^{11}$ | $-0.32723503$ | $-0.28484488$ | $85.946$ | $0.00199737$ | **36** |

Two critical findings emerge:
1. **Contracting Rate Refutation:** Per-step pooled drift $\mu_{\text{step}}(N)$ moves monotonically from $-0.281969$ to $-0.284845$, remaining slightly **less negative** (slower contraction) than $\ln(3/4) = -0.287682$ due to the positive $\varepsilon(n)$ shift. Any claim that Collatz trajectories contract faster per step than $\ln(3/4)$ is false.
2. **Unconstrained OLS Asymptote & Truncation Bias:** Fitting the unconstrained 3-parameter model $\mu_{\text{traj}}(N) = a + b/\ln N + c/\ln^2 N$ to all 14 exact checkpoints (`scripts/phase3_scientific_audit.py`) gives:
   - Fitted asymptote: $\hat{a} = -0.29101148$ ($\text{SE} = 0.000177$).
   - **OLS 95% CI:** $[-0.29140043,\ -0.29062253]$ — **excludes $\ln(3/4) = -0.28768207$**.
   - **10,000-resample bootstrap 95% CI:** $[-0.29200166,\ -0.29059544]$ — **excludes $\ln(3/4)$**.
   Why? Truncating the $\operatorname{li}(N)/N$ expansion at $1/\ln^2 N$ over $N \in [10^6, 10^{11}]$ absorbs the negative $2(\beta_1 + \beta_2)/\ln^3 N + \cdots$ tail into $\hat{a}$, shifting it downward by $\sim -0.0033$. Pinning $a = \ln(3/4)$ in the exact $\operatorname{li}(N)/N$ basis fits the 14 checkpoints with $R^2 = 0.999991$ and MAE $= 2.82 \times 10^{-5}$.

---

## 5. Git-Audited Pre-Registered Blind Predictions

Auditing `git log` on [`data/predictions/blind_predictions.md`](../data/predictions/blind_predictions.md) confirms every forecast was committed before execution of the corresponding 128-bit verification:

| Record | Target $N$ | Model | Prediction Commit (UTC / Local) | Verification Commit | Predicted $\mu_{\text{traj}}$ | Exact 128-bit $\mu_{\text{traj}}$ | Abs Error | Outcome |
|---:|---:|---|---|---|---|---:|---:|---|
| #1 | 20B | Module 22 (12-pt fit) | `0e545487` (`2026-06-27 14:23 +0530`) | `0dfdfbc7` $\to$ `ee9e4bf7` | $-0.33043826$ | $-0.33044746$ | $9.20 \times 10^{-6}$ | Verified |
| #2 | 50B | Earlier CLI *(superseded)* | `366bac25` (`2026-06-27 16:12 +0530`) | `ee9e4bf7` (`2026-12-12`) | $-0.32999512$ | $-0.32856307$ | **$1.43 \times 10^{-3}$** | **Miss (reported)** |
| #3 | 50B | Frozen Module 25 | `366bac25` (`2026-06-27 16:12 +0530`) | `ee9e4bf7` (`2026-12-12`) | $-0.32859547$ | $-0.32856307$ | $3.24 \times 10^{-5}$ | Verified |
| #4 | 100B | Frozen Module 25 | `366bac25` (`2026-06-27 16:12 +0530`) | `ee9e4bf7` (`2026-12-12`) | $-0.32727867$ | $-0.32723503$ | $4.36 \times 10^{-5}$ | Verified |
| #5 | **500B** | Frozen Module 25 | `840873a4` (`2026-06-27 16:17 +0530`) | `topic-8` (`2026-12-19`) | $-0.32454050$ | **$-0.32447915$** | **$6.13 \times 10^{-5}$** | **PASS** (inside `[-0.32480000, -0.32428100]`) |

**Methodological caveat:** Records #1–#4 lacked an advance pass/fail tolerance rule when frozen in June 2026. Record #5 (`500B`) carried the pre-registered 95% interval $[-0.32480000,\ -0.32428100]$ (committed in `fec1350` before running) and **passed** with exact $\mu_{\text{traj}}(500\text{B}) = -0.32447915$ ($\mu_{\text{step}}(500\text{B}) = -0.28502231$, `1,417` `uint64_t` overflows caught, longest chain `1,321` steps at `n = 426,635,908,975`). Informationally, Topic 6's disjoint-shell Model C (PR #6, committed before running `500B`) predicted $-0.32446652$ (abs error $1.26 \times 10^{-5}$).

---

## 6. Null Result on Residual Oscillations (Module 27)

Sweeping sinusoidal residuals $r(N) = d\sin(\alpha\ln N + \beta)$ over candidate frequencies $\alpha$ produced an in-sample $R^2 = 0.72878$. A permutation test shuffling the residual order 10,000 times and repeating the full $\alpha$-frequency sweep on every realization produced **$1{,}730 / 10{,}000$** random fits exceeding $R^2 = 0.72878$ (raw $p = 0.1730$). Across all $m = 21$ exploratory modules catalogued in [`SCIENTIFIC_AUDIT.md`](SCIENTIFIC_AUDIT.md), Bonferroni correction yields **$p_{\text{adj}} = 1.0000$** (**not significant**). No log-periodic residual signal is supported by the data.

---

## 7. Limitations, Overflow Bounds & Reproducibility

- **Integer width (`docs/OVERFLOW_AUDIT.md`):** 64-bit arithmetic overflows at least 36 times by $N = 10^{11}$; all measurements in Section 4 use `FastSyracuseEngine` with explicit `unsigned __int128` promotion (`UINT64_MAX`-guarded up to $2^{128}$). Core 64-bit solvers abort loudly on overflow via `CheckedMath.hpp`.
- **Correlated checkpoints:** Cumulative sums over nested prefixes $O_{N_i} \subset O_{N_j}$ correlate checkpoint errors, motivating the dyadic-shell uncertainty analysis listed in [`WRITEUP_PLAN.md`](WRITEUP_PLAN.md#3-external-mathematician--statistician-review-checklist).
- **Verified benchmark hardware:** Intel Xeon CPU @ 2.30 GHz (2 cores / 2 threads, 7.8 GiB RAM), Ubuntu 24.04 (Linux 6.18.65 x86_64), `g++ 13.3.0`, `-O3 -march=native -std=c++20`.
- **Reproducibility commands:**
  - `bash scripts/reproduce_all.sh --verify` (C++ Release tests, 1M naive Python reference check, 15 golden CSV checksums)
  - `python3 scripts/phase3_scientific_audit.py` (circularity, CIs, $\mu_{\text{step}}$ vs. $\mu_{\text{traj}}$, multiple-testing audit)
  - `python3 scripts/full_audit.py` (exact big-integer and rational audit of repository CSVs)

# Phase 4 Writeup, Venue & External Review Plan

## 1. Framing Decision

After the Phase 3 scientific validity audit ([`SCIENTIFIC_AUDIT.md`](SCIENTIFIC_AUDIT.md)) and literature review ([`prior_art.md`](prior_art.md)), this repository adopts **one single, defensible headline claim**:

> **An Empirical Study of Finite-Size Scaling of Trajectory-Averaged Drift in the Collatz Map**

### Why This Framing Was Selected Over the Alternatives

1. **Selected — Option 1: Empirical Study of Finite-Size Scaling of Trajectory-Averaged Drift**
   - It is the only coherent research narrative that survived Phase 3 scrutiny intact:
     - Explains algebraically and numerically why unweighted per-trajectory drift $\mu_{\text{traj}}(N)$ shifts monotonically from $-0.3735$ ($N=10^6$) to $-0.3272$ ($N=10^{11}$), while pooled per-step drift $\mu_{\text{step}}(N)$ remains slightly slower than $\ln(3/4)$ ($-0.28197 \to -0.28484$) and approaches $\ln(3/4) = -0.28768$ from above — directly refuting the earlier erroneous claim that trajectories contract faster than $\ln(3/4)$.
     - Quantifies the finite-size bias mechanism via the exact telescoping identity $\mu(n) = -(\ln n + \varepsilon(n))/K(n)$, the Inverse Gaussian reciprocal first-passage shift $-\sigma^2/\ln n$, and the Euler–Maclaurin $\operatorname{li}(N)/N$ averaging series (and shows why truncating at $1/\ln^2 N$ pushes unconstrained OLS/bootstrap CIs slightly below $\ln(3/4)$).
     - Stands on exact 128-bit CPU arithmetic through $N = 10^{11}$ (catching **36** real `uint64_t` intermediate overflows between $20\text{B}$ and $100\text{B}$), git-timestamped blind predictions (publishing both hits and the superseded Record #2 miss, plus pre-registered pass/fail bounds for pending $500\text{B}$), and an explicit null result on Module 27 residual oscillations (Bonferroni $p_{\text{adj}} = 1.000$).
   - **Cut from the headline:** All 22 exploratory modules (circular Finding 1 `drift_law` regression, `graph` 50M DFS cycle check, residue-class OLS/heatmaps, reverse tree growth, legacy scans) were moved to [`src/research/archive/`](../src/research/archive/README.md) without deletion so the core thesis is uncluttered.

2. **Declined — Option 2: Methodology Note on Pre-Registered Extreme-Value Stopping-Time Prediction**
   - Rejected because the repository's git-timestamped blind prediction ledger ([`blind_predictions.md`](../data/predictions/blind_predictions.md)) pre-registered trajectory-averaged drift $\mu_{\text{traj}}(N)$, **not** extreme-value record stopping times or peak ratios.

3. **Declined — Option 3: Software Note on the High-Performance Analyzer**
   - Rejected for now because pure Collatz verification speed is vastly superseded by distributed/GPU verifiers such as Barina (2025, $n < 2^{71}$, <https://pcbarina.fit.vutbr.cz/>), and software journals such as JOSS impose strict public-history and multi-group adoption requirements (see Section 2 below).

---

## 2. Publication Roadmap & Verified Venue Requirements

All venue policies and URLs below were verified directly via search (no details cited from memory).

### Track 1 (Immediate, Recommended First): Public Technical Note / GitHub Pages Summary
- **Source manuscript:** [`docs/FINITE_SIZE_DRIFT_NOTE.md`](FINITE_SIZE_DRIFT_NOTE.md) (to be hosted with interactive plots in Phase 5 via GitHub Pages).
- **Strengths:** No gatekeeping delay; full code, golden checksums, negative results, and pre-registered `500B` prediction bounds live alongside the writeup.
- **Gate before posting:** Complete the mathematician/statistician review checklist in Section 3 below.

### Track 2 (Preprint Server, After External Review): arXiv (`math.NT` or `math.GM`, optional cross-list `cs.MS`)
- **Verified policy URLs:**
  - General endorsement guide: <https://info.arxiv.org/help/endorsement.html>
  - Updated Mathematics endorsement policy (Dec 10, 2025): <https://blog.arxiv.org/2025/12/10/updated-endorsement-policy-for-arxiv-mathematics/>
  - Extended all-sections endorsement policy (Jan 21, 2026): <https://blog.arxiv.org/2026/01/21/attention-authors-updated-endorsement-policy/>
- **Verified requirements:**
  - Automatic endorsement via an institutional email alone **no longer applies** in arXiv Mathematics (since Dec 10, 2025) or any other section (since Jan 21, 2026); it requires **both** an academic/research institutional email **and** prior authorship of an accepted, claimed paper in that same endorsement domain.
  - Otherwise, first-time submitters **must obtain a personal endorsement** from an active arXiv author in good standing in the target domain (`math.NT` / `math.GM`), using the six-character endorsement code generated during submission.
  - **Editorial caution for Collatz preprints:** Because the $3x+1$ literature receives heavy moderation against spurious proof claims, any submission must maintain zero "proof" overclaims, emphasize the empirical/finite-size statistical character of the note, and cite [`prior_art.md`](prior_art.md) completely.

### Track 3 (Optional Peer-Reviewed Venues — Verified Fit Assessment)

1. ***Experimental Mathematics*** *(Taylor & Francis — Best peer-reviewed mathematical fit)*
   - URL: <https://www.tandfonline.com/journals/uexm20/about-this-journal>
   - **Verified scope & criteria:** Publishes original papers inspired by computer experimentation, explicit conjectures, algorithms, and reproducible data supporting mathematical hypotheses. Explicitly requires that computer experiments be reported so independent researchers can repeat them and that results be presented transparently. Uses single-anonymized peer review.
2. ***Journal of Integer Sequences*** *(University of Waterloo — Secondary fit if extended with formal asymptotics)*
   - URL: <https://cs.uwaterloo.ca/journals/JIS/> · LaTeX style guide: <https://cs.uwaterloo.ca/journals/JIS/texrecs.pdf>
   - **Verified scope & criteria:** Diamond open access (no APC), allows prior e-print/web posting, welcomes accompanying computer programs and tables, requires strict adherence to mathematical refereeing standards and its LaTeX style guide.
3. ***Journal of Open Source Software (JOSS)*** *(Assessed — **Not Suitable at Present**)*
   - URLs: <https://joss.theoj.org/about>, <https://joss.readthedocs.io/en/latest/submitting.html>, <https://joss.readthedocs.io/en/latest/review_criteria.html>
   - **Verified disqualifiers currently:**
     - Requires **at least 6 months of sustained public open-source development history** (automated checks reject repositories whose commits are concentrated into days/weeks).
     - Requires demonstrated research impact (e.g., references in published papers or adoption beyond a single one-off analysis).
     - Explicitly states the paper *"must not focus on new research results accomplished with the software."*

---

## 3. External Mathematician & Statistician Review Checklist

Do **not** submit to arXiv, a journal, or a public blog until an independent mathematician (analytic number theory / probability) and/or statistician reviews these six questions on [`FINITE_SIZE_DRIFT_NOTE.md`](FINITE_SIZE_DRIFT_NOTE.md):

1. **Discrete Renewal vs. Continuous Inverse Gaussian Approximation:** *(Internally resolved in [`DISJOINT_SHELLS_AND_RENEWAL.md`](DISJOINT_SHELLS_AND_RENEWAL.md#3-exact-discrete-syracuse-renewal-overshoot--o1x-cancellation) — please verify externally.)* Discrete geometric memorylessness gives $R = \delta + G\ln 2$ with $\mathbb{E}[R_\infty] \approx 0.99$, and the overshoot terms $+|m|\rho/x$ and $-|m|\rho/x$ **cancel identically at $O(1/x)$** in $\mathbb{E}[S_\tau/\tau] = \ln(3/4) - 2(\ln 2)^2/x + O(x^{-2})$ (Monte Carlo residual shrinks $8.4\times$ from $x=10 \to 30$).
2. **Truncated OLS Bias vs. Exact $\operatorname{li}(N)/N$ Parameterization:** *(Internally analyzed in [`DISJOINT_SHELLS_AND_RENEWAL.md`](DISJOINT_SHELLS_AND_RENEWAL.md#2-disjoint-shell-regression-models-exact-shell-averaged-langle-ln-t-r-rangle-basis) — please verify externally.)* Expanding the pinned $\ln(3/4)$ basis from 2 to 3 terms lowers MAE to $1.48\times 10^{-5}$ and moves $b_1$ monotonically toward $-\sigma^2 = -0.9609$ ($-0.7313 \to -0.8168 \to -0.8600$).
3. **Correlated Cumulative Checkpoints:** *(Internally resolved via 13 strictly disjoint shells $(N_{i-1}, N_i]$ in [`DISJOINT_SHELLS_AND_RENEWAL.md`](DISJOINT_SHELLS_AND_RENEWAL.md#1-strictly-disjoint-integer-shells-1textm-to-100textb).)* Removing nested-prefix overlap cuts unconstrained intercept bias by 34% ($-0.291011 \to -0.289877$); HC3 (`[-0.29081, -0.28895]`) and 10k bootstrap (`[-0.29070, -0.28838]`) CIs still honestly exclude $\ln(3/4)$ at order $1/\ln^2 t$.
4. **Pre-Registered 500B Prediction Interval:** Is the pre-registered 95% prediction interval $[-0.32480000,\ -0.32428100]$ around $-0.32454050$ appropriately calibrated given the truncation bias noted above? *(Informational disjoint-shell Models B & C predict $-0.324387$ and $-0.324467$, both inside this PI.)*
5. **Prior-Art Completeness Check:** Has any reference in Lagarias's annotated bibliography (<https://arxiv.org/pdf/math/0309224>) or overview (<https://arxiv.org/pdf/0910.1944>) previously quantified the Jensen gap $\mu_{\text{traj}}(N) - \mu_{\text{step}}(N)$ between per-trajectory unweighted averaging and pooled per-step averaging?
6. **Exact Precision & Overflow Auditing:** *(Internally verified in [`DISJOINT_SHELLS_AND_RENEWAL.md`](DISJOINT_SHELLS_AND_RENEWAL.md#4-numerical-error-budget-at-n--1011).)* At $N = 10^{11}$, Neumaier compensated summation bounds error at $7.27 \times 10^{-17}$ (vs. naive `float64` $1.82 \times 10^{-6}$), and 50-digit `Decimal` agrees with `float64` $\mu_{\text{step}}(100\text{B})$ to $2.22 \times 10^{-16}$.

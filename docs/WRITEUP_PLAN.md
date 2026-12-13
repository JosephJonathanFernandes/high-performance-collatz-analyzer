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

1. **Discrete Renewal vs. Continuous Inverse Gaussian Approximation:** Does $\mathbb{E}[-x/\tau_{\text{BM}}(x)] = \ln(3/4) - 2(\ln 2)^2/x$ capture the leading $O(1/\ln n)$ finite-size slope accurately for the discrete Syracuse walk, and should the discrete renewal overshoot $\rho = \mathbb{E}[R_\infty]$ be computed explicitly via Spitzer's identity / Wiener–Hopf factorization?
2. **Truncated OLS Bias vs. Exact $\operatorname{li}(N)/N$ Parameterization:** Unconstrained 3-parameter OLS ($\mu_{\text{traj}}(N) = a + b/\ln N + c/\ln^2 N$) gives $\hat{a} = -0.291011$ with 95% CIs excluding $\ln(3/4) = -0.287682$ due to $O(1/\ln^3 N)$ truncation bias in $\operatorname{li}(N)/N$. Is pinning $a = \ln(3/4)$ in an exact $\operatorname{li}(N)/N$ basis or fitting a WLS/nonlinear asymptotic model statistically preferable?
3. **Correlated Cumulative Checkpoints:** Checkpoints $N_1 < N_2 < \dots < N_{14}$ share nested prefixes ($O_{N_1} \subset O_{N_2}$), so checkpoint residuals are positively correlated. How does block/sub-interval differencing (fitting on disjoint dyadic shells $(N_{i-1}, N_i]$) affect standard errors and the 10,000-resample bootstrap CI?
4. **Pre-Registered 500B Prediction Interval:** Is the pre-registered 95% prediction interval $[-0.32480000,\ -0.32428100]$ around $-0.32454050$ appropriately calibrated given the truncation bias noted above?
5. **Prior-Art Completeness Check:** Has any reference in Lagarias's annotated bibliography (<https://arxiv.org/pdf/math/0309224>) or overview (<https://arxiv.org/pdf/0910.1944>) previously quantified the Jensen gap $\mu_{\text{traj}}(N) - \mu_{\text{step}}(N)$ between per-trajectory unweighted averaging and pooled per-step averaging?
6. **Exact Precision & Overflow Auditing:** Confirm that 128-bit integer trajectory accumulation combined with Neumaier compensated floating-point summation keeps numerical drift accumulation error well below $10^{-10}$ across $|O_{10^{11}}| \approx 5 \times 10^{10}$ odd integers.

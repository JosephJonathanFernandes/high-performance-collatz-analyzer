# Archived Exploratory Research Modules (`src/research/archive/`)

These **22 exploratory headers** were moved from `src/research/` to `src/research/archive/` in **Phase 4** (`phase-4-project-framing`) when focusing the repository on its single defensible headline claim: **Finite-Size Scaling of Trajectory-Averaged Drift in the Collatz Map** ([`docs/FINITE_SIZE_DRIFT_NOTE.md`](../../../docs/FINITE_SIZE_DRIFT_NOTE.md)).

Per project rules, **nothing was deleted** — every CLI command remains wired in [`src/main.cpp`](../../main.cpp) and covered by deterministic golden-output regression checks in [`scripts/reproduce_all.sh`](../../../scripts/reproduce_all.sh).

## Why These Modules Were Cut from the Headline Claim

See [`docs/SCIENTIFIC_AUDIT.md`](../../../docs/SCIENTIFIC_AUDIT.md) and [`docs/prior_art.md`](../../../docs/prior_art.md) for the full evidence:

| Archived Module(s) | Reason Cut from Headline |
|---|---|
| `DriftLawAnalyzer.hpp` | **Circularity audit (Finding 1):** Regressing $S(n)$ on $\ln(n)/|\mu_n|$ uses $\mu_n$ from the same trajectory (post-hoc telescoping near-identity, $R^2 = 0.9990$); pre-trajectory features achieve only held-out $R^2 = 0.1052$ (and $0.0011$ for a global drift constant). |
| `GraphAnalyzer.hpp` | **Superseded cycle check (Finding 10):** 50M DFS check is vastly superseded by Barina (2025, $n < 2^{71}$) and Hercher (2023, no $m$-cycles with $m \le 91$). |
| `OddToOddAnalyzer.hpp`, `OddToOddDriftSpectrum.hpp`, `ResidueAnalyzer.hpp`, `ResidueEvolutionAnalyzer.hpp`, `TheoremCheckAnalyzer.hpp`, `V2MarkovAnalyzer.hpp` | **Secondary / known prior art (Findings 2, 4, 5, 6):** First-step $v_2$ equidistribution and Haar-measure independence follow from Terras (1976) / Everett (1977); Finding 2 disjoint out-of-sample $R^2$ drops from $0.8518 \to 0.2479$; Conjectures A & B remain empirical observations only. |
| `CollatzFeatureEngine.hpp`, `BinaryPatternAnalyzer.hpp`, `AdvancedBinaryAnalyzer.hpp`, `DifficultyPredictor.hpp`, `FeatureImportanceAnalyzer.hpp`, `HeatmapGenerator.hpp`, `OutlierEngine.hpp`, `OutlierTrajectoryAnalyzer.hpp` | **Exploratory 21-module sprawl (Finding 7 & outliers):** Descriptive binary-feature regressions and single-trajectory case studies outside the finite-size drift scaling thesis. |
| `ReverseTreeExplorer.hpp`, `GrowthEstimator.hpp`, `GrowthConvergenceAnalyzer.hpp` | **Secondary finding (Finding 8):** Reverse-tree growth constant ($k \approx 1.2637$) is orthogonal to trajectory drift scaling. |
| `NearCounterexampleDetector.hpp`, `StatisticalAnalyzer.hpp`, `ReportGenerator.hpp` | **Legacy utilities / superseded searches (Finding 9):** Legacy 64-bit counterexample scan (superseded by 128-bit `RecordSieveAnalyzer.hpp` and Roosendaal / Barina literature), basic summary helper, and legacy markdown report emitter. |

# The Collatz Map: A Computational Study of Drift and Stopping Times

> **Status:** `research notes, not peer reviewed`  
> 📖 **Walkthrough:** [EXPLAINED.md](EXPLAINED.md) · 📊 **Findings (1–10):** [docs/FINDINGS.md](docs/FINDINGS.md) · 🔬 **Scientific Audit:** [docs/SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md) · 📚 **Prior Art:** [docs/prior_art.md](docs/prior_art.md) · 🛡️ **Overflow Audit:** [docs/OVERFLOW_AUDIT.md](docs/OVERFLOW_AUDIT.md) · 📝 **Extended Notes:** [docs/RESEARCH_PAPER.md](docs/RESEARCH_PAPER.md)

This repository is a cross-platform C++20 toolkit for measuring stopping times, logarithmic drift, 2-adic/3-adic residue statistics, and extreme trajectory records of the [Collatz (3n+1) map](https://en.wikipedia.org/wiki/Collatz_conjecture) on CPU. Across ranges from $10^6$ to $10^{12}$, it measures how unweighted per-trajectory drift $\mu_{\text{traj}}(N)$ and per-step pooled drift $\mu_{\text{step}}(N)$ behave, how 2-adic/3-adic residue classes evolve, and where extreme peak-ratio and glide records occur. Its main empirical observation is that per-trajectory mean drift $\mu_{\text{traj}}(N)$ shifts monotonically from $-0.3735$ ($10^6$) to $-0.3272$ ($10^{11}$) as a finite-size Jensen-inequality effect ($\mathbb{E}[1/K] > 1/\mathbb{E}[K]$), whereas pooled per-step drift $\mu_{\text{step}}(N)$ moves smoothly toward the random-walk heuristic $\ln(3/4) \approx -0.2877$ from above ($-0.28197 \to -0.28484$).

---

## Abstract

This project began as a multi-threaded C++ benchmark for computing long Collatz trajectories and grew into a modular computational platform for exploring stopping-time statistics, residue-class structure, finite-size drift scaling, and lossless 2-adic record sieves. Detailed writeups of all 10 findings with Phase 3 audit outcomes are maintained in [docs/FINDINGS.md](docs/FINDINGS.md), full statistical tests and negative results are documented in [docs/SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md), and sourced literature comparisons are in [docs/prior_art.md](docs/prior_art.md).

## Scientific Caveats

> [!IMPORTANT]
> **Nothing in this repository proves the Collatz conjecture.**
> - All empirical checks cover finite ranges (up to $5 \times 10^7$ for legacy exploratory modules, $10^{11}$ for exact 128-bit drift decomposition, and $10^{12}$ for lossless 2-adic peak-ratio and glide sieves). By comparison, David Barina (2025, <https://pcbarina.fit.vutbr.cz/>) has verified convergence for all $n < 2^{71} \approx 2.36 \times 10^{21}$.
> - **Finding 1 circularity ([SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md#1-finding-1-circularity-test-stopping-time-vs-drift-law)):** $S(n) \approx A + B \ln(n)/|\mu_n|$ ($R^2 = 0.9762$ at 50M; $0.9990$ on odd $n$) uses $\mu_n$ from the *same* trajectory and is an **exact algebraic near-identity**, not a predictive law. Refitting strictly with pre-trajectory features on disjoint held-out data yields $R^2 = 0.1052$ (and $R^2 = 0.0011$ for a single global drift constant).
> - **Trajectory contraction rate:** Per-step pooled drift $\mu_{\text{step}}(N)$ is $-0.28358$ at 50M and $-0.28484$ at 100B — slightly *less* negative (slower) than $\ln(3/4) = -0.28768$. Real trajectories do **not** contract faster than the $\ln(3/4)$ heuristic; the $-0.3492$ figure reflects unweighted per-trajectory averaging $\mu_{\text{traj}}(N)$.
> - **Elementary lemmas only:** Finding 6 (formerly 5b) proves initial $(k-1)$-step $v_2(3n+1)$ valuations for $2^k - 1$ and first-step collapse for $(2^k - 1)/3$ (verified by brute-force big-int up to $k = 60$); global stopping-time extremality (Observations A & B) remains unproved.
> - **Verification status:** Core C++ correctness is continuously verified in CI (13/13 unit tests, naive Python cross-check for all $n \le 10^6$ + edge cases, 15/15 golden CSV checksums at $N = 10{,}000$, ASan+UBSan, and TSan via `scripts/reproduce_all.sh`). Legacy 50M runs outside the $N = 10{,}000$ CI suite retain `[50M legacy CSV]` labels alongside their CLI commands.

---

## Build, Test & Reproduce

Requires a C++20 compiler (`g++`, `clang++`, or MSVC — `__uint128_t` engines require GCC/Clang on 64-bit targets) and CMake $\ge 3.10$.

```bash
# 1. Configure, build (-Wall -Wextra -Wpedantic), run tests, 1M Python check, and verify 15 golden CSVs
bash scripts/reproduce_all.sh --verify

# 2. Run Phase 3 scientific validity audit (circularity, CIs, disjoint OOS, k<=60 big-int, multiple testing)
python3 scripts/phase3_scientific_audit.py

# 3. Independent Python arbitrary-precision & exact-rational audit of CSV datasets
python3 scripts/full_audit.py
```

```powershell
# Windows (PowerShell — core solvers only; 128-bit __uint128_t modules require GCC/Clang)
.\scripts\build.bat
```

### Example Commands

```bash
./build/collatz benchmark 50000000                    # Multi-threaded longest-chain benchmark
./build/collatz fast_drift 50000000 26 2              # 128-bit exact drift decomposition
./build/collatz sieve_verify 22 100000000000          # 2-adic Terras bijection & density check
./build/collatz record_sieve 100000000000 22 2        # Lossless 2-adic peak-ratio R(n) records
./build/collatz glide_sieve 100000000000 24 2         # Lossless 2-adic glide records
./build/collatz drift_law 50000000                    # Finding 1 telescoping identity / regression
./build/collatz drift_spectrum 50000000 1024          # Finding 2 residue-class drift spectrum
./build/collatz drift_convergence 50000000            # Finding 3 modulus-binning check
./build/collatz v2_markov 50000000                    # Finding 4 v2 transition matrix
./build/collatz residue_evolution 64 4096 50000000    # Finding 5 residue extremes
./build/collatz theorem_check 60                      # Finding 6 first-step v2 family check
```

---

## Headline Results

Full writeups, tables, and caveats for all 10 findings are in [docs/FINDINGS.md](docs/FINDINGS.md), and the full statistical audit is in [docs/SCIENTIFIC_AUDIT.md](docs/SCIENTIFIC_AUDIT.md).

### 1. Finite-Size Scaling & Definitions of Mean Drift (Finding 3, Modules 22/25/27/31)

Comparing **per-trajectory unweighted mean** $\mu_{\text{traj}}(N) = \frac{1}{|O_N|}\sum (K\ln 3 - V\ln 2)/K$ against **per-step pooled mean** $\mu_{\text{step}}(N) = \frac{\sum (K\ln 3 - V\ln 2)}{\sum K}$ (`python3 scripts/phase3_scientific_audit.py`):

| Limit $N$ | Per-Trajectory $\mu_{\text{traj}}(N)$ | Per-Step Pooled $\mu_{\text{step}}(N)$ | $\ln(3/4)$ Heuristic | `u64` Overflows Caught | Regeneration Command |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1M | −0.37347939 | −0.28196901 | −0.28768207 | 0 | `./build/collatz fast_drift 50000000000 28 2` |
| 50M | −0.34921927 | −0.28357840 | −0.28768207 | 0 | `./build/collatz fast_drift 50000000000 28 2` |
| 1B | −0.33813764 | −0.28419560 | −0.28768207 | 0 | `./build/collatz fast_drift 50000000000 28 2` |
| 20B | −0.33044746 | −0.28464733 | −0.28768207 | 0 | `./build/collatz fast_drift 50000000000 28 2` |
| 50B | −0.32856307 | −0.28476253 | −0.28768207 | 2 | `./build/collatz fast_drift 50000000000 28 2` |
| 100B | −0.32723503 | −0.28484488 | −0.28768207 | 36 | `./build/collatz fast_drift_segment 50000000000 100000000000 28 2` |

- **Drift-limit CI test:** Unconstrained 3-parameter OLS $\mu_{\text{traj}}(N) = a + b/\ln N + c/\ln^2 N$ on 14 exact 128-bit checkpoints ($1\text{M} \to 100\text{B}$) yields $\hat{a} = -0.291011$ (OLS 95% CI `[-0.29140, -0.29062]`; 10,000-resample bootstrap 95% CI `[-0.29200, -0.29060]`). Neither CI includes $\ln(3/4) = -0.287682$ because truncating the $\operatorname{li}(N)/N$ averaging series at $1/\ln^2 N$ absorbs omitted $O(1/\ln^3 N)$ terms into $a$; fixing $a = \ln(3/4)$ in the exact $\operatorname{li}(N)/N$ basis yields $R^2 = 0.999991$, MAE $= 2.82 \times 10^{-5}$.
- **Module 27 (oscillation test):** Residual frequency sweep gives $R^2 = 0.72878$ (`1,730 / 10,000` shuffled-residual permutations with full $\alpha$-sweep, raw $p = 0.173$, Bonferroni-adjusted $p_{\text{adj}} = 1.000$ across $m = 21$ exploratory modules) — **not significant**.

**Git-audited pre-registered predictions (`data/predictions/blind_predictions.md`, all records including misses):**

Git history verifies pre-commitment before execution (`0e545487` for 20B; `366bac25` for 50B & 100B, 5.5 months prior to 128-bit verification in `ee9e4bf7`; `840873a4` for 500B). **Caveat:** Records #1–#4 had no pass/fail tolerance committed in advance; explicit pass/fail criteria (`[-0.32480000, -0.32428100]`) have now been pre-registered for pending 500B.

| Rec | Target $N$ | Model | Predicted $\mu_{\text{traj}}$ | Exact 128-bit $\mu_{\text{traj}}$ | Abs Error | Status |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| #1 | 20B | Module 22 (12-pt fit) | −0.33043826 | −0.33044746 | $9.20 \times 10^{-6}$ | Verified (`0e545487` $\to$ `ee9e4bf7`) |
| #2 | 50B | Earlier CLI *(superseded)* | −0.32999512 | −0.32856307 | $1.43 \times 10^{-3}$ | **Miss (reported)** |
| #3 | 50B | Frozen Module 25 | −0.32859547 | −0.32856307 | $3.24 \times 10^{-5}$ | Verified (`366bac25` $\to$ `ee9e4bf7`) |
| #4 | 100B | Frozen Module 25 | −0.32727867 | −0.32723503 | $4.36 \times 10^{-5}$ | Verified (`366bac25` $\to$ `ee9e4bf7`) |
| #5 | 500B | Frozen Module 25 | −0.32454050 | — | — | Pending (95% PI: `[-0.32480000, -0.32428100]`) |

![Drift Convergence](data/drift_convergence.png)

### 2. Audited Empirical Findings & Visualizations (Findings 1, 2, 4, 5, 6, 8, 10)
- **Finding 1 (Circularity audit):** $S(n) = (\ln n + \varepsilon(n))\bigl((1+\log_2 3)/|\mu_n| + 1/\ln 2\bigr)$ gives circular post-hoc $R^2 = 0.9990$ ($0.9762$ at 50M), vs. strictly pre-trajectory held-out **$R^2 = 0.1052$** (`bit_len`, `popcount`, train `mod 1024`, first 4 $v_2$; MAE `45.69`) and global-drift held-out **$R^2 = 0.0011$** (MAE `47.77`).
- **Finding 2 (Disjoint out-of-sample mod-1024 audit):** Strictly disjoint train `[3, 500k]` $\to$ test `[500k+1, 1M]` preserves class rank correlation (**$r = 0.9145$**), but $R^2$ drops from `0.8518` (in-sample) to **`0.2479`** (MAE `14.24`) due to the $\ln n$ shift.
- **Finding 4 (`v2_markov 50000000`, `[50M legacy CSV]`):** $P(v_2=1 \mid v_2=1) = 49.99\%$ vs. $50.00\%$ geometric expectation.
- **Finding 6 (formerly 5b, First-Step $v_2$ Lemma):** Elementary $v_2(3n+1)$ formulas for $2^k-1$ and $(2^k-1)/3$ brute-force verified in Python big-int for $k = 2 \dots 60$; Conjectures A & B demoted to empirical observations.
- **Finding 8 (`tree 70` + `growth 30 70`, `[legacy CSV]`):** Reverse-tree growth constant $k = 1.263729$, 95% CI `[1.263743, 1.263788]`.
- **Finding 10 (Cycle check, `graph 50000000`):** Zero non-trivial cycles up to $n \le 50\text{M}$ (**local sanity check only, not novel** — Barina 2025 verified $n < 2^{71}$; Hercher 2023 ruled out $m$-cycles for $m \le 91$).

| | |
| :---: | :---: |
| ![Drift Law Fit](data/drift_law.png) | ![Stopping Time vs Logarithmic Drift](data/drift_scatter.png) |
| ![Global Markov Matrix](data/markov_matrix.png) | ![Residue Evolution](data/residue_evolution.png) |
| ![Difficulty Heatmap](data/heatmap.png) | ![Reverse Tree Growth](data/tree_growth.png) |

### 3. Certified 128-bit Extreme Records (Finding 9 & Extended Sieves)
- **Peak-to-start ratio $R(n) = \text{peak}(n)/n$ up to $10^{12}$** (`./build/collatz record_sieve 1000000000000 24 2`, verified in `scripts/full_audit.py`): $n = 871{,}673{,}828{,}443$ reaches exact 128-bit peak $400{,}558{,}740{,}821{,}250{,}122{,}033{,}728$ ($R = 459{,}528{,}240{,}668.57\times$).
- **Glide records $\sigma(n)$ up to $10^{12}$** (`glide_sieve` + `glide_sieve_segment`, verified in `scripts/full_audit.py`): $n = 898{,}696{,}369{,}947$ takes 550 compressed / 897 standard steps to drop below $n$.

---

## Benchmarks

### Verified Reproducible Run (2026-12-13)
- **Hardware:** Intel Xeon CPU @ 2.30 GHz, 2 cores / 2 threads, 7.8 GiB RAM
- **OS:** Ubuntu 24.04 (Linux 6.18.65 x86_64)
- **Compiler & Flags:** `g++ 13.3.0`, `-O3 -march=native -std=c++20` (`CMAKE_BUILD_TYPE=Release`)

| Command | Scope | Wall Time | Result |
| --- | --- | ---: | --- |
| `./build/collatz benchmark 50000000` | $n \le 50\text{M}$ (`CollatzMultiThread`, 12 threads on 2 cores) | **6,364 ms** | Longest start `36,791,535` (744 steps) |
| `./build/collatz fast_drift 50000000000 28 2` (50M checkpoint) | $n \le 50\text{M}$ (128-bit cached jump-table, 2 threads) | **100 ms** *(+23.2 s one-time 1 GB cache build)* | Exact $\mu_{\text{traj}}(50\text{M}) = -0.34921927$ |
| `./build/collatz record_sieve 100000000000 22 2` | $n \le 100\text{B}$ (lossless $2^{22}$ sieve, 2 threads) | **45.62 s** | Top $R(n)$: $n = 77{,}566{,}362{,}559$ |

### Legacy Windows Benchmark *(Unverified Metadata)*
> `[UNVERIFIED METADATA]` The original 50M Windows benchmark below was recorded prior to the cross-platform port; exact CPU model, RAM, OS build, compiler version, flags, and date were not logged in the repository.

| Implementation | Type | Recorded Time (ms) |
|---|---|---:|
| `vector` bounded cache | Single Thread | 11,716 |
| `vector` bounded cache | Multi-threaded (12 threads) | 3,573 |

---

## Citation

See [CITATION.cff](CITATION.cff). Status: **research notes, not peer reviewed**.

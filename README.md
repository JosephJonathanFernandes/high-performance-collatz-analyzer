# The Collatz Map: A Computational Study of Drift and Stopping Times

> **Status:** `research notes, not peer reviewed`  
> 📖 **Plain-English walkthrough:** [EXPLAINED.md](EXPLAINED.md) · 📊 **Full findings (1–10):** [docs/FINDINGS.md](docs/FINDINGS.md) · 📝 **Extended notes:** [docs/RESEARCH_PAPER.md](docs/RESEARCH_PAPER.md)

This repository is a cross-platform C++20 toolkit for measuring stopping times, logarithmic drift, 2-adic/3-adic residue statistics, and extreme trajectory records of the [Collatz (3n+1) map](https://en.wikipedia.org/wiki/Collatz_conjecture) on CPU. Across ranges from $10^6$ to $10^{12}$, it measures how trajectory-averaged drift shifts with $N$, how 2-adic and 3-adic residue classes behave, and where extreme peak-ratio and glide records occur. Its main empirical observation is that trajectory-averaged drift $\mu(N)$ is not a fixed constant near $-0.3492$, but instead drifts systematically with $N$ toward the single-step heuristic $\ln(3/4) \approx -0.2877$ along a logarithmic finite-size scaling curve.

---

## Abstract

This project began as a multi-threaded C++ benchmark for computing long Collatz trajectories and grew into a modular computational platform for exploring stopping-time statistics, residue-class structure, finite-size drift scaling, and lossless 2-adic record sieves. Detailed writeups of all 10 empirical findings are maintained in [docs/FINDINGS.md](docs/FINDINGS.md), and extended analytic derivations with independent Python big-integer audits are documented in [docs/RESEARCH_PAPER.md](docs/RESEARCH_PAPER.md).

## Scientific Caveats

> [!IMPORTANT]
> **Nothing in this repository proves the Collatz conjecture.**
> - All empirical checks cover finite ranges (up to $5 \times 10^7$ for legacy modules, $10^{11}$ for exact 128-bit drift decomposition, and $10^{12}$ for lossless 2-adic peak-ratio and glide sieves). Finite-range verification never proves convergence for all positive integers.
> - Empirical regressions (including Finding 1, $R^2 = 0.9762$) are descriptive fits on observed trajectories; Finding 1 uses trajectory drift computed from the *same* trajectory whose stopping time it predicts and is flagged for a formal circularity & out-of-sample audit in Phase 3.
> - Elementary algebraic lemmas (such as Finding 6 for $2^k - 1$ and $(2^k - 1)/3$) establish initial $v_2(3n+1)$ valuations only; they do **not** prove global optimality of total stopping times.
> - Legacy 50M numbers marked `[legacy run]` below were generated before the current cross-platform C++20 port and are scheduled for automated single-command reproduction and CI checksum verification in Phase 2.

---

## Build & Run

Requires a C++20 compiler (`g++`, `clang++`, or MSVC) and CMake $\ge 3.10$.

```bash
# Configure, build, and run unit tests (Linux / macOS)
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/collatz_test

# Independent Python arbitrary-precision & exact-rational audit
python3 scripts/full_audit.py
```

```powershell
# Windows (PowerShell)
.\scripts\build.bat
```

### Example Commands

```bash
./build/collatz benchmark 50000000                    # Multi-threaded longest-chain benchmark
./build/collatz fast_drift 50000000 26 2              # 128-bit exact drift decomposition
./build/collatz sieve_verify 22 100000000000          # 2-adic Terras bijection & density check
./build/collatz record_sieve 100000000000 22 2        # Lossless 2-adic peak-ratio R(n) records
./build/collatz glide_sieve 100000000000 24 2         # Lossless 2-adic glide records
./build/collatz drift_law 50000000                    # Finding 1 regression
./build/collatz drift_spectrum 50000000 1024          # Finding 2 residue-class drift spectrum
./build/collatz drift_convergence 50000000            # Finding 3 modulus-binning check
./build/collatz v2_markov 50000000                    # Finding 4 v2 transition matrix
./build/collatz residue_evolution 64 4096 50000000    # Finding 5 residue extremes
./build/collatz theorem_check 60                      # Finding 6 first-step v2 family check
```

---

## Headline Results

Full writeups, tables, and caveats for all 10 findings are in [docs/FINDINGS.md](docs/FINDINGS.md).

### 1. Finite-Size Scaling of Trajectory-Averaged Drift $\mu(N)$ (Finding 3)
Trajectory-averaged drift $\mu(N)$ shifts systematically with $N$ rather than staying at a fixed constant near $-0.3492$:

| Limit $N$ | Exact 128-bit $\mu(N)$ | Regeneration Command |
| ---: | ---: | --- |
| 1M | −0.37347939 | `./build/collatz fast_drift 50000000000 28 2` |
| 50M | −0.34921927 | `./build/collatz fast_drift 50000000000 28 2` |
| 1B | −0.33813764 | `./build/collatz fast_drift 50000000000 28 2` |
| 20B | −0.33044746 | `./build/collatz fast_drift 50000000000 28 2` |
| 50B | −0.32856307 | `./build/collatz fast_drift 50000000000 28 2` |
| 100B | −0.32723503 | `./build/collatz fast_drift_segment 50000000000 100000000000 28 2` |

**Held-out / frozen-model predictions** (`data/predictions/blind_predictions.md`, model $\mu(N) = a + b/\log N + c/\log^2 N$ frozen 2026-06-27; git-history pre-registration audit scheduled for Phase 3):

| Target $N$ | Predicted $\mu(N)$ | Exact 128-bit $\mu(N)$ | Abs Error | Status |
| ---: | ---: | ---: | ---: | --- |
| 20B | −0.33043826 | −0.33044746 | $9.20 \times 10^{-6}$ | Verified (128-bit) |
| 50B | −0.32859547 | −0.32856307 | $3.24 \times 10^{-5}$ | Verified (128-bit) |
| 100B | −0.32727867 | −0.32723503 | $4.36 \times 10^{-5}$ | Verified (128-bit) |
| 500B | −0.32454050 | — | — | Pending |

*(Note: Module 27 tested whether residuals contain a log-periodic oscillation; a 10,000-trial permutation test yielded empirical $p = 0.173$ — **not significant**.)*

![Drift Convergence](data/drift_convergence.png)

### 2. Stopping-Time vs. Drift & Residue-Class Visualizations (Findings 1, 2, 4, 5, 7, 8)
- **Finding 1 (`drift_law 50000000`, `[legacy run]`):** $R^2 = 0.9762$, MAE $= 6.70$ steps *(flagged for Phase 3 circularity audit — $\mu_n$ comes from the same trajectory)*.
- **Finding 2 (`drift_spectrum 50000000 1024`, `[legacy run]`):** Class-level $r = 0.9730$, $R^2 = 0.9467$.
- **Finding 4 (`v2_markov 50000000`, `[legacy run]`):** $P(v_2=1 \mid v_2=1) = 49.99\%$ vs. $50.00\%$ geometric expectation.
- **Finding 8 (`tree 70` + `growth 30 70`, `[legacy run]`):** Reverse-tree empirical growth constant $k = 1.263729$, 95% CI $[1.263743, 1.263788]$ (cubic Perron–Frobenius root $3\lambda^3 - 4\lambda - 1 = 0$ gives $\lambda^* = 1.2637626\dots$).

| | |
| :---: | :---: |
| ![Drift Law Fit](data/drift_law.png) | ![Stopping Time vs Logarithmic Drift](data/drift_scatter.png) |
| ![Global Markov Matrix](data/markov_matrix.png) | ![Residue Evolution](data/residue_evolution.png) |
| ![Difficulty Heatmap](data/heatmap.png) | ![Reverse Tree Growth](data/tree_growth.png) |

### 3. Certified 128-bit Extreme Records (Findings 9 & Extended Sieves)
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
| `./build/collatz fast_drift 50000000000 28 2` (50M checkpoint) | $n \le 50\text{M}$ (128-bit cached jump-table, 2 threads) | **100 ms** *(+23.2 s one-time 1 GB cache build)* | Exact $\mu(50\text{M}) = -0.34921927$ |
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

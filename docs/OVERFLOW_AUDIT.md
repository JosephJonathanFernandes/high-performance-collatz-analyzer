# Overflow Audit of All `3*n + 1` Sites (`src/`)

Every arithmetic site computing `3*n + 1` (or `q*n + d`) in `src/` was audited in Phase 2.

## Summary of Integer Widths & Safe Ranges

| Category | Files | Integer Type | Overflow Handling | Safe Input Range |
| --- | --- | --- | --- | --- |
| **128-bit Research Engines** | `FastSyracuseEngine.hpp`, `RecordSieveAnalyzer.hpp`, `GlideSieveAnalyzer.hpp`, `TwoAdicSieveVerifier.hpp`, `GeneralizedCollatzAnalyzer.hpp`, `DiophantineCycleProver.hpp` | `u128` / `i128` (`unsigned __int128` / `__int128`) | Automatic promotion from 64-bit fast-path at $2^{54}$ or `(UINT64_MAX-1)/3`; counts `u64` overflows explicitly. | Exact up to intermediate peaks $< 2^{128}$ (verified through $N = 10^{12}$, max peak $4.01 \times 10^{23} \ll 3.40 \times 10^{38}$). |
| **Core Benchmark Solvers** | `CollatzMap.h`, `CollatzVector.h`, `CollatzMultiThread.h` | `long long` (signed 64-bit) | Guarded by `checked_3n_plus_1_i64` in `src/collatz/CheckedMath.hpp` — throws `std::overflow_error` before signed-overflow UB. | Safe for all trajectories with peak $\le 9.22 \times 10^{18}$ (verified safe for $N \le 10^9$; aborts loudly on larger peaks). |
| **Legacy 64-bit Research Modules** | `DriftConvergenceAnalyzer.hpp`, `DriftLawAnalyzer.hpp`, `NearCounterexampleDetector.hpp`, `V2MarkovAnalyzer.hpp`, `OddToOddDriftSpectrum.hpp`, `ResidueAnalyzer.hpp`, `ResidueEvolutionAnalyzer.hpp`, `BinaryPatternAnalyzer.hpp`, `AdvancedBinaryAnalyzer.hpp`, `CollatzFeatureEngine.hpp`, `GraphAnalyzer.hpp`, `HeatmapGenerator.hpp`, `OutlierTrajectoryAnalyzer.hpp`, `TheoremCheckAnalyzer.hpp`, `StatisticalAnalyzer.hpp`, `OddToOddAnalyzer.hpp`, `OddToOdd.h` | `unsigned long long` / `long long` (64-bit) | Safe for $N \le 5 \times 10^7$ (max peak under 50M is $4.75 \times 10^{14} \ll 2^{64}$). **Must NOT be used for $N \ge 2 \times 10^{10}$** where peaks exceed $2^{64}$ (first 64-bit overflows occur in $(20\text{B}, 50\text{B}]$, e.g., $n = 70{,}141{,}259{,}775 \to 4.21 \times 10^{20}$). Use `FastSyracuseEngine` / `RecordSieveAnalyzer` / `GlideSieveAnalyzer` for $N > 10^9$. | Verified overflow-free for $N \le 10^9$. |
| **Bounded-Horizon / Single-Step Modules** | `CRTAdicCouplingAnalyzer.hpp` (1 step), `ThreeAdicTransferAnalyzer.hpp` (6 steps) | `uint64_t` | Single step $3n+1$ safe for $n \le 6.14 \times 10^{18}$; 6 steps safe for $n \le 2^{64} / 3^6 \approx 2.5 \times 10^{16}$. | Safe for $N \le 10^{16}$. |

## Real 64-bit Overflows Observed in This Project
- In `FastSyracuseEngine` ($N \le 10^{11}$): **36** odd starting integers exceeded `UINT64_MAX` ($1.844 \times 10^{19}$): 2 in $(20\text{B}, 50\text{B}]$ and 34 in $(50\text{B}, 100\text{B}]$.
- In `RecordSieveAnalyzer` ($N \le 10^{12}$): **17,121** surviving candidates exceeded `UINT64_MAX`, including the global peak-ratio records $n = 70{,}141{,}259{,}775$ (peak $4.21 \times 10^{20}$) and $n = 871{,}673{,}828{,}443$ (peak $4.01 \times 10^{23}$).
- Both overflow-triggering inputs are explicitly unit-tested in `tests/test_collatz.cpp` (`test_overflow_guards_and_128bit_near_limit`).

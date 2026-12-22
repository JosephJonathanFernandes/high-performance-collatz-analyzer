---
name: add-research-module
description: Add a new C++ research module to src/research/, wire it into src/main.cpp, add deterministic CHECK(...) unit tests, and update golden CSV checksums. Use when implementing a new built-in analyzer subcommand or extending the CMake binary.
---

# Add a Built-In Research Module

Follow this procedure when adding a new C++ research module to `./build/collatz` (aligned with `CONTRIBUTING.md` and `scripts/reproduce_all.sh`).

## Steps

1. **Create a header-only module in `src/research/`**
   - Add a header-only `.hpp` file under `src/research/` (e.g., `src/research/<ModuleName>.hpp`) and `#include` it from `src/main.cpp`. (All 22 existing modules are header-only; only edit `CMakeLists.txt` if a separate `.cpp` translation unit is genuinely required.)
   - Use `src/collatz/CheckedMath.hpp` or `__extension__ using u128 = unsigned __int128;` for every `3*n + 1` or `a*n + b` calculation—never unchecked 64-bit arithmetic.
   - Ensure deterministic output across `1` and `N` threads (fixed reduction order, deterministic row sorting before CSV output) and omit wall-clock timing columns from deterministic CSVs.

2. **Wire the CLI subcommand in `src/main.cpp`**
   - Add a subcommand dispatch branch in `src/main.cpp` and document its usage string in the CLI help output.
   - Write CSV outputs under `data/csv/` (create the directory if needed).

3. **Add unit and determinism tests in `tests/test_collatz.cpp`**
   - Use the `CHECK(...)` macro—never `assert(...)`, which is stripped in Release builds.
   - Cover edge cases (`n = 1`, `2`, powers of two, `2^k - 1`) and verify identical results for `1` thread vs multi-threaded execution.

4. **Build and run tests + sanitizers**
   - Follow the `verify-ci-and-golden` skill to run the Release build, `./build/collatz_test`, `python3 scripts/verify_core_1m.py ./build/collatz_test`, ASan+UBSan, and TSan with zero `-Wall -Wextra -Wpedantic` warnings.

5. **Register a small-N golden checksum**
   - Add a fast small-N invocation to `scripts/reproduce_all.sh` and append its deterministic CSV path to `GOLDEN_CSVS`.
   - Regenerate and immediately verify checksums:
     ```bash
     bash scripts/reproduce_all.sh --generate-golden
     bash scripts/reproduce_all.sh --verify
     ```

6. **Document the module honestly**
   - Update `README.md` / `docs/FINDINGS.md` with exact command-generated numbers and caveats (never label empirical checks as proofs).

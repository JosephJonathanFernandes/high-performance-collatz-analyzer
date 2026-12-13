# Contributing to `high-performance-collatz-analyzer`

Thank you for contributing! This repository prioritizes **reproducibility**, **overflow-safe arithmetic**, and **honest scientific reporting**.

---

## Core Standards

1. **No overclaimed proofs:** Do not label an empirical fit or finite-range check as a "proof" or "theorem." Observations stay observations; algebraic identities must state their exact scope.
2. **Reproducible numbers:** Every number added to `README.md` or `docs/` must come from a script or CLI command that regenerates it.
3. **Sourced literature only:** Cite prior art with primary URLs (see [`docs/prior_art.md`](docs/prior_art.md)); never cite references from memory.
4. **No silent deletions:** Retire outdated exploratory modules by moving them to [`src/research/archive/`](src/research/archive/README.md) with an explanatory note rather than deleting them.
5. **Zero compiler warnings:** All code must compile cleanly with `-Wall -Wextra -Wpedantic` (C++20) and pass Release, ASan+UBSan, and TSan checks.

---

## How to Add a New Research Module (With Tests & Golden Output)

### 1. Implement the Module Safely (`src/research/`)
- Create a header-only module in `src/research/YourModuleAnalyzer.hpp`.
- Use [`src/collatz/CheckedMath.hpp`](src/collatz/CheckedMath.hpp) (`collatz::u128` / `checked_3n_plus_1_u64` / `checked_3n_plus_1_i64`) for any `3*n + 1` computation so intermediate trajectories exceeding $2^{64}$ either promote cleanly to 128-bit or throw `std::overflow_error` loudly.
- Export deterministic CSV output via [`src/research/DataExporter.hpp`](src/research/DataExporter.hpp). Do **not** include wall-clock timing columns in CSVs that are golden-checksummed.
- If using multiple threads, guarantee identical output with `1` thread and `N` threads (e.g., deterministic chunk ordering or fixed-order reduction).

### 2. Wire the CLI Subcommand (`src/main.cpp`)
- Include `"research/YourModuleAnalyzer.hpp"` in [`src/main.cpp`](src/main.cpp).
- Add a CLI dispatch branch and update `print_help()`.

### 3. Add Always-Active Unit Tests (`tests/test_collatz.cpp`)
- Add a test function in [`tests/test_collatz.cpp`](tests/test_collatz.cpp) and invoke it from `main()`.
- Always use the `CHECK(...)` macro — **never** `assert(...)`, which CMake strips in `Release` builds (`-DNDEBUG`).
- Include edge cases (`n = 1, 2`, powers of two, `2^k - 1`) and, if parallel, a `1`-thread vs. `4`-thread determinism check.

### 4. Add a Deterministic Small-$N$ Golden Output (`scripts/reproduce_all.sh`)
1. Add a fast ($< 1$ s) deterministic command to `scripts/reproduce_all.sh` (under `Running Deterministic Golden Suite`).
2. Append its output CSV path to the `GOLDEN_CSVS=(...)` array in [`scripts/reproduce_all.sh`](scripts/reproduce_all.sh).
3. Regenerate [`tests/golden_checksums.sha256`](tests/golden_checksums.sha256):
   ```bash
   bash scripts/reproduce_all.sh --generate-golden
   ```
4. Verify the golden check passes from a clean run:
   ```bash
   bash scripts/reproduce_all.sh --verify
   ```

### 5. Run Full Local Checks Before Opening a PR

```bash
# Release build (-Wall -Wextra -Wpedantic), 13+ C++ tests, 1M Python cross-check, golden CSV checksums
bash scripts/reproduce_all.sh --verify

# Scientific validity & independent big-int audits
python3 scripts/phase3_scientific_audit.py
python3 scripts/full_audit.py

# AddressSanitizer + UndefinedBehaviorSanitizer
g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic \
  -fsanitize=address,undefined -fno-omit-frame-pointer \
  -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_asan && /tmp/collatz_test_asan

# ThreadSanitizer
g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic \
  -fsanitize=thread -fno-omit-frame-pointer \
  -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_tsan && /tmp/collatz_test_tsan

rm -f /tmp/collatz_test_asan /tmp/collatz_test_tsan
```

### 6. Pull Request Checklist
- [ ] Zero compiler warnings under `-Wall -Wextra -Wpedantic`.
- [ ] Unit tests use `CHECK()` and pass under Release, ASan+UBSan, and TSan.
- [ ] Golden CSV checksum added and verified via `scripts/reproduce_all.sh --verify`.
- [ ] Overflow safety documented if adding new `3*n + 1` arithmetic (`docs/OVERFLOW_AUDIT.md`).
- [ ] Any new claims match what is actually established (no unverified literature citations).

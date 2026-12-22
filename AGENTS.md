# AGENTS.md — high-performance-collatz-analyzer

Multithreaded C++20 (`CMake`) and Python 3.12 (stdlib-only) computational study of Collatz trajectories, finite-size drift, and related $ax+b$ dynamics.

## Exact Commands

- **Build (Release, `-O3 -march=native -Wall -Wextra -Wpedantic`):**
  ```bash
  cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
  ```
  Produces `./build/collatz` and `./build/collatz_test`.
- **Unit Tests & 1M Naive Python Reference Cross-Check:**
  ```bash
  ./build/collatz_test
  python3 scripts/verify_core_1m.py ./build/collatz_test
  ```
- **Deterministic Golden CSV Suite (15 checksums in `tests/golden_checksums.sha256`):**
  ```bash
  bash scripts/reproduce_all.sh --verify
  bash scripts/reproduce_all.sh --generate-golden   # only after intentional CSV changes
  ```
- **Sanitizers (GCC 13, C++20, matching `.github/workflows/ci.yml`):**
  ```bash
  g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic -fsanitize=address,undefined -fno-omit-frame-pointer -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_asan && /tmp/collatz_test_asan
  g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic -fsanitize=thread -fno-omit-frame-pointer -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_tsan && /tmp/collatz_test_tsan
  ```
- **Scientific Audits:**
  ```bash
  python3 scripts/phase3_scientific_audit.py
  python3 scripts/full_audit.py
  ```
- **Standalone Topic Runners (`scripts/topic*_runner.cpp`):**
  ```bash
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/<runner>.cpp -o /tmp/<runner>
  ```
- **SVG XML Validation:**
  ```bash
  python3 -c 'import xml.etree.ElementTree as ET; ET.parse("data/<plot>.svg")'
  ```

*(No standalone linter or Python typechecker is configured; `-Wall -Wextra -Wpedantic` is the C++ check and `ElementTree.parse` validates SVGs.)*

## Architecture Map

- `src/main.cpp` — CLI dispatcher for all built-in research subcommands.
- `src/collatz/` — Core engine (`CheckedMath.hpp`, `CollatzMap.h`, `CollatzMultiThread.h`, `FastSyracuseEngine.hpp`, `OddToOdd.h`, `ReverseTree.h`).
- `src/research/` — 21+ modular analysis components (retired modules go in `src/research/archive/`, never deleted).
- `tests/test_collatz.cpp` & `tests/golden_checksums.sha256` — C++ unit/determinism tests and golden SHA-256 checksums.
- `scripts/` — Reproducibility runner (`reproduce_all.sh`), 1M reference verifier (`verify_core_1m.py`), audit scripts, and standalone topic runners/plotters.
- `docs/` — Research notes (`FINDINGS.md`, `SCIENTIFIC_AUDIT.md`, `prior_art.md`, `TOPIC*.md`) and GitHub Pages site (`docs/index.html`).
- `data/` — Tracked SVG/PNG plots and tracked topic CSVs.

## Repo-Wide Invariants & Gotchas

- **Gitignored CSVs:** `.gitignore` ignores `*.csv` and `data/csv/`. Tracking verified raw CSVs for standalone topic studies requires `git add -f <path>`.
- **No third-party Python deps:** Scripts in `scripts/` must use Python 3.12 stdlib only (no `numpy`, `scipy`, or `matplotlib`); Docker and CI install only `python3`.
- **Archive, never delete:** Move retired research modules to `src/research/archive/` with a short note instead of deleting them or removing existing tests.
- **Branch & PR discipline:** Work on one branch per phase/topic, keep CI (`build_test_and_golden`, `sanitizers`) green, and wait for user approval before merging.
- **Domain rules & workflows:** See `.agents/rules/` for file-scoped C++, scientific-honesty, and SVG/Pages rules, and `.agents/skills/` for step-by-step workflows (`add-research-module`, `run-topic-study`, `verify-ci-and-golden`).

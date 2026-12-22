---
name: run-topic-study
description: Run a standalone computational research topic study (C++20 runner, Python stdlib analysis and SVG plots, verified CSVs, TOPIC markdown writeup, and GitHub Pages sync). Use when executing a new numbered research topic (Topic N) outside the core CMake binary.
---

# Run a Standalone Research Topic Study

Follow this workflow when adding a new standalone study (`scripts/topic<N>_*`, `docs/TOPIC<N>_*.md`, and SVG figures).

## Steps

1. **Create a dedicated branch**
   - Branch from `main`, e.g., `git checkout -b topic-<N>-<short-slug>`.

2. **Implement the C++20 runner in `scripts/topic<N>_<slug>_runner.cpp`**
   - Declare `__extension__ using u128 = unsigned __int128;` for 128-bit trajectory arithmetic so `-Wpedantic` emits zero warnings.
   - Compile and run with warnings enabled:
     ```bash
     g++ -std=c++20 -O3 -march=native -Wall -Wextra -Wpedantic -pthread scripts/topic<N>_<slug>_runner.cpp -o /tmp/topic<N>_runner
     /tmp/topic<N>_runner
     ```
   - Write raw deterministic results to CSVs under `data/` (no wall-clock timestamps inside data rows).

3. **Write Python stdlib analysis & SVG plotting in `scripts/topic<N>_analysis_and_plots.py`**
   - Use Python 3.12 stdlib only (`csv`, `math`, `statistics`, `xml.etree.ElementTree`, etc.—no third-party packages).
   - Print every headline statistic, confidence interval, and test result (including null/marginal outcomes) verbatim to stdout so numbers can be copied without rounding drift.
   - Escape `<` (`&lt;`) and `&` (`&amp;`) in SVG text nodes, check label placement for collisions, and validate every generated SVG:
     ```bash
     python3 scripts/topic<N>_analysis_and_plots.py
     python3 -c 'import xml.etree.ElementTree as ET; ET.parse("data/<plot>.svg")'
     ```

4. **Write the research note and sync documentation**
   - Create `docs/TOPIC<N>_<SHORT_TITLE>.md` with exact reproduction commands, machine/compiler details, verbatim tables, and honest limitations (never call empirical fits "proofs" or "theorems").
   - Add any new literature references with verified primary URLs to `docs/prior_art.md`.
   - Update `README.md` with a concise entry and exact numbers from Step 3.
   - Sync GitHub Pages: add every new `data/<plot>.svg` to `.github/workflows/pages.yml` (`_site/plots/`) and add the matching figure/summary card to `docs/index.html`.

5. **Stage gitignored CSVs explicitly and verify**
   - Because `.gitignore` ignores `*.csv`, force-add tracked topic CSVs:
     ```bash
     git add -f data/<topic_output>.csv
     ```
   - Run `bash scripts/reproduce_all.sh --verify` to confirm no regressions in the core suite before opening a PR.

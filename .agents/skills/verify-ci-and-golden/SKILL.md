---
name: verify-ci-and-golden
description: Run the full local CI verification suite (Release build, C++ unit tests, 1M Python cross-check, golden CSV checksums, ASan+UBSan, TSan, and scientific audits). Use before opening a PR, after modifying C++ or script code, or when diagnosing CI failures.
---

# Verify CI, Sanitizers, and Golden Outputs

Run these exact checks (matching `.github/workflows/ci.yml` and `Dockerfile`) and report any failure honestly without hiding or mutating expected values.

## Steps

1. **Release build, unit tests, 1M reference check, and golden CSV verification**
   ```bash
   bash scripts/reproduce_all.sh --verify
   ```
   This single script rebuilds `./build/collatz` and `./build/collatz_test` with `-Wall -Wextra -Wpedantic`, runs `./build/collatz_test`, runs `python3 scripts/verify_core_1m.py ./build/collatz_test`, executes all 15 deterministic small-N golden modules, and checks `sha256sum -c tests/golden_checksums.sha256`.

2. **AddressSanitizer + UndefinedBehaviorSanitizer**
   ```bash
   g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic -fsanitize=address,undefined -fno-omit-frame-pointer -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_asan && /tmp/collatz_test_asan
   ```

3. **ThreadSanitizer**
   ```bash
   g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic -fsanitize=thread -fno-omit-frame-pointer -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_tsan && /tmp/collatz_test_tsan
   ```

4. **Scientific audits (when modifying core stats, scripts, or docs)**
   ```bash
   python3 scripts/phase3_scientific_audit.py
   python3 scripts/full_audit.py
   ```

5. **SVG XML check (when adding or editing `data/*.svg`)**
   ```bash
   python3 -c 'import glob, xml.etree.ElementTree as ET
   for p in sorted(glob.glob("data/*.svg")):
       ET.parse(p)
   print("All SVGs valid XML")'
   ```

6. **Report results**
   - Summarize pass/fail for each command and explicitly list any check that was skipped or could not be verified.

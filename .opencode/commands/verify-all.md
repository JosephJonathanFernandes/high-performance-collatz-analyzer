---
description: Run the full local CI verification suite (Release build, unit tests, 1M Python cross-check, golden CSV checksums, ASan+UBSan, and TSan).
---

Run the full local CI parity verification for `high-performance-collatz-analyzer` (extra scope or flags if provided: `$ARGUMENTS`):

1. Run `bash scripts/reproduce_all.sh --verify` (Release build with `-Wall -Wextra -Wpedantic`, `./build/collatz_test`, `python3 scripts/verify_core_1m.py ./build/collatz_test`, and `sha256sum -c tests/golden_checksums.sha256`).
2. Run ASan + UBSan:
   ```bash
   g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic -fsanitize=address,undefined -fno-omit-frame-pointer -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_asan && /tmp/collatz_test_asan
   ```
3. Run TSan:
   ```bash
   g++ -std=c++20 -O1 -g -Wall -Wextra -Wpedantic -fsanitize=thread -fno-omit-frame-pointer -Isrc tests/test_collatz.cpp -lpthread -o /tmp/collatz_test_tsan && /tmp/collatz_test_tsan
   ```
4. If `$ARGUMENTS` mentions `audit` or docs/stats changed, also run:
   ```bash
   python3 scripts/phase3_scientific_audit.py
   python3 scripts/full_audit.py
   ```

Report a concise pass/fail summary for each step. If any check fails, report the exact failure output without altering expected values or golden checksums.

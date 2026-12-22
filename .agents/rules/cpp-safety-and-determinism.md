---
trigger: glob
globs:
  - "src/**/*.h"
  - "src/**/*.hpp"
  - "src/**/*.cpp"
  - "tests/**/*.cpp"
  - "scripts/*.cpp"
---

# C++ Overflow Safety, Warnings, and Determinism

- **No unchecked 64-bit `3n+1` arithmetic:** Trajectories can exceed `uint64_t`. Use `src/collatz/CheckedMath.hpp` or 128-bit integers (`__extension__ using u128 = unsigned __int128;`) and explicitly detect/abort on overflow near limits.
- **Zero compiler warnings under `-Wall -Wextra -Wpedantic`:** Fix warnings at the source rather than suppressing them. Always prefix `unsigned __int128` typedefs with `__extension__` for `-Wpedantic` compliance.
- **Always-active test assertions:** In `tests/test_collatz.cpp`, use `CHECK(...)`—never `assert(...)`, which is stripped by `-DNDEBUG` in Release builds.
- **Thread-count determinism:** `1`-thread and `N`-thread executions must produce byte-identical outputs. Avoid nondeterministic floating-point reduction orders across worker threads and sort rows deterministically before writing CSVs.
- **Golden CSV hygiene:** Never write wall-clock timings, hostnames, or timestamps into deterministic CSVs tracked by `tests/golden_checksums.sha256`.

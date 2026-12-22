---
description: Review staged git changes (or optional path/ref arguments) using the read-only reviewer subagent.
agent: reviewer
subagent: true
---

Review the staged changes below (additional focus or target if specified: `$ARGUMENTS`).

## Staged Files
!`git diff --cached --stat`

## Staged Diff
!`git diff --cached`

Check the diff against overflow safety (`src/collatz/CheckedMath.hpp` / `__extension__ using u128`), `-Wall -Wextra -Wpedantic` compliance, `CHECK(...)` usage in `tests/test_collatz.cpp`, thread-count determinism, golden CSV / GitHub Pages parity, and scientific honesty. Group findings by **Blocker**, **Warning**, and **Nit**.

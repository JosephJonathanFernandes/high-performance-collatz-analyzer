---
description: Draft a concise, honest pull request summary from commits and diff stats against main.
---

Draft a pull request title and description for the current branch (extra notes or context: `$ARGUMENTS`).

## Branch & Commits vs `main`
!`git branch --show-current`
!`git log main..HEAD --oneline`

## Diff Summary vs `main`
!`git diff --stat main..HEAD`

Structure the PR description with:
1. **What changed** (bullet list referencing concrete files).
2. **Verification run** (exact commands executed and their pass/fail status).
3. **Not verified / caveats** (explicitly list anything skipped or not run).

Follow scientific honesty rules: do not overstate empirical results as proofs, and do not invent numbers or test runs that did not happen.

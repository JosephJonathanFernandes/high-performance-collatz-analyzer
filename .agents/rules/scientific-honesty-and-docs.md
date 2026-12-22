---
trigger: glob
globs:
  - "README.md"
  - "docs/**/*.md"
---

# Scientific Honesty and Documentation Standards

- **Never overclaim:** Do not call empirical fits, heuristics, or finite-range verifications "proofs" or "theorems". Observations stay observations; state exact tested ranges and caveats up front.
- **No cherry-picking:** Report null, marginal, or failing checks alongside positive results. Never adjust thresholds, numbers, or claims to make a finding look stronger.
- **Reproducible numbers only:** Every reported figure, table entry, p-value, or benchmark must come verbatim from a runnable command in this repository. Flag any figure that cannot be regenerated.
- **No citations from memory:** Every literature reference must include a verified primary URL and be recorded in `docs/prior_art.md`, marking whether each repo finding is known, partly known, or has no source found.
- **Prediction discipline:** Only label predictions "blind" or "pre-registered" if the prediction values were committed before the verification run; otherwise label them "held-out".

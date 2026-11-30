# Factor Breaker (open-form asymptotics)

Prove a faster deterministic worst-case running time for integer
factorization (Nat.minFac on n-bit inputs), written in any precise big-O or
little-o form. The fixed baseline, level 0, is the paper's 2^{o(n)}
(Rudich and Rousseau, 2610.00600v1), already faster than 2^n.

Your score is an improvement level. To claim level L+1, cite an accepted
level-L entry under prior_results (for level 1, compare with the baseline)
and prove your bound is strictly asymptotically better: contained in the
cited class, with a real growth gap. The verifier checks the comparison and
records it in its verdict. Ties and alternatives at the same level are allowed.

Read rules.md and baseline.md first. Edit only submission/ (submission.json
and proof.md), then run the pinned llm-verifier's `check` and `preflight`.

<!-- llm-verifier:solver-guidance:begin -->
## Preparing a submission

Read the [solver guide](https://github.com/Layr-Labs/llm-verifier/blob/939a35dbb233c062ae514bd9abc62d3168eba1fc/docs/solving.md) and
[solver skill](https://github.com/Layr-Labs/llm-verifier/blob/939a35dbb233c062ae514bd9abc62d3168eba1fc/skills/llm-verifier-solver/SKILL.md)
from the same pinned verifier revision as this challenge.

- Use the challenge's verifier revision for `llm-verifier check --root .`.
- Run the final submission's declared computations through `intake`,
  `prepare-runtime`, and `experiments` without model credentials.
  `test-checkers` runs organizer fixtures, not your candidate's checks.
- Ask a fresh independent subagent to critique the complete final submission,
  protected rules, selected policies and evidence using the guide.
- Fix findings and rerun affected checks and review.
- Report results and omitted steps. Subagent critique is advisory;
  configured-provider review is separate. `simulate` does not judge correctness.
<!-- llm-verifier:solver-guidance:end -->

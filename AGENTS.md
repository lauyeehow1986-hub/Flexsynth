# AGENTS.md — flexsynth (R package, v0.3.0 Star/Fan/Snowflake & Native Temporal)

## Project Identity

`flexsynth` is a zero-non-base-`Imports` CRAN-grade **R package for
generating utility-oriented (Track A) and person-level differentially
private (Track B) synthetic data** across flat, nested longitudinal, and
multi-table relational databases (prefix trees, 3NF surrogate PKs, Star
`N:1` fact-dimension schemas, Fan `1:N`+`1:M` hub-and-spoke &
sum-conserving schemas, Snowflake chains, Associative `M:N` bridges, and
Coherent Diamond DAGs), with **native zero-conversion support for
`Date`, `POSIXct`, `POSIXlt`, `difftime`, and `hms`**.

## Non-Negotiables

1.  **Zero Real Patient Data:** Never commit, stage, or embed
    identifiable or real clinical data. Only simulated/synthetic toy
    datasets are permitted.
2.  **Base-R `Imports` Purity:** `Imports` in `DESCRIPTION` is strictly
    limited to base R (`graphics`, `grDevices`, `parallel`, `stats`,
    `utils`). Optional backends (`rpart`, `ranger`, `partykit`,
    `data.table`, `dm`) live in `Suggests` and must degrade gracefully
    under `_R_CHECK_DEPENDS_ONLY_=true`.
3.  **Strict Track A vs Track B Boundary:**
    - Track A (`privacy = NULL`) carries **no** formal privacy guarantee
      and must never be described as anonymised or differentially
      private.
    - Track B (`privacy = dp_control(...)`) enforces person-level
      $`(\epsilon, \delta)`$-DP with exact Laplace L1 or Gaussian zCDP
      accounting and **fails closed** on unrecognised or unbounded
      non-public domains.
4.  **Strict TDD & CRAN Six-Sigma Discipline:**
    - Every feature or bugfix starts with a failing `testthat` (3e) test
      (`RED` → `GREEN` → `REFACTOR`).
    - Restore any graphical/option state via `on.exit(..., add = TRUE)`
      in the same function scope; cap multi-threading to $`\le 2`$ cores
      under `_R_CHECK_LIMIT_CORES_`.
    - Regenerate `man/*.Rd` and `NAMESPACE` via `roxygen2::roxygenise()`
      rather than editing by hand.

## Workspace Skills

- `.agents/skills/flexsynth-relational-dag-architect/SKILL.md`
- `.agents/skills/flexsynth-temporal-dp-guardian/SKILL.md`
- Global: `cran-six-sigma-guardian`, `test-driven-development`,
  `verification-before-completion`

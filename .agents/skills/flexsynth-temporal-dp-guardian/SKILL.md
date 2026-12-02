---
name: flexsynth-temporal-dp-guardian
description: Enforce lossless native Date, POSIXct, POSIXlt, difftime, and hms/ITime synthesis, chronological offset/interval reparameterization, cyclical calendar conditioning, and fail-closed Track B differential privacy domain handling in flexsynth without requiring manual numeric conversion.
---

# `flexsynth` Temporal & DP Domain Guardian

## Core Invariants

1. **Zero Manual Numeric Conversion:** Users pass `Date`, `POSIXct`, `POSIXlt`, `difftime`, and `hms`/`ITime` columns directly to `synth()`, `synth_linked()`, `diagnose()`, and `disclosure_risk()`. Output frames must restore the **exact S3 `class` vector**, `tzone` attribute (`POSIXct`/`POSIXlt`), and `units` attribute (`difftime`).
2. **Never Branch on Bare `is.numeric()` Alone for Ordered Continuous Types:**
   - In R, `is.numeric(Sys.Date())` and `is.numeric(Sys.time())` are `FALSE`.
   - Always encode temporal columns via `temporal-codec.R` (`encode_temporal_frame()` / `decode_temporal_frame()`) at engine boundaries, or check `is_continuous_or_temporal(x)` in `diagnose()` and `distance_scales()`.
3. **Empirical Resolution Quantum Snapping:**
   - Detect the natural granularity of observed non-missing timestamps (e.g., integer days for `Date`; `86400`, `3600`, `60`, `1`, or sub-second for `POSIXct`) and snap smoothed / parametric / DP-decoded values back to that quantum so synthetic clinical timestamps do not sprout artificial fractional seconds.
4. **By-Construction Chronological Integrity (Zero Rejection Waste):**
   - **Intra-Row Ordered Chains (`t_1 <= t_2 <= ... <= t_k`):** Reparameterize downstream timestamps as non-negative elapsed offsets $\Delta_{ab} = t_b - t_a \ge 0$, synthesise $t_a$ before $\Delta_{ab}$, clamp/draw $\hat{\Delta}_{ab} \ge 0$, and reconstruct $\hat{t}_b = \hat{t}_a + \hat{\Delta}_{ab}$.
   - **Parent-Interval Bounded Timestamps (`parent$t_start <= child$t <= parent$t_end`):** Reparameterize child timestamp $t$ as relative position $u \in [0, 1]$ inside the parent interval ($u = 0$ when $t_{\text{end}} == t_{\text{start}}$), synthesise $u \in [0, 1]$, and reconstruct $\hat{t} = \hat{t}_{\text{start}} + \hat{u}(\hat{t}_{\text{end}} - \hat{t}_{\text{start}})$.
   - **Within-Unit Longitudinal Monotonicity (`~ id / visit`):** When a timestamp is non-decreasing across visits within units, model $t_1$ in the initial-state model and non-negative inter-visit waiting times $\Delta_k = t_k - t_{k-1} \ge 0$ in the transition model, accumulating $t_k = t_1 + \sum_{j=2}^k \Delta_j$.
5. **Cyclical Calendar Context:**
   - Optionally attach transient calendar predictors (day-of-week, month, $\sin/\cos$ diurnal hour) derived from anchor timestamps during Track A fitting, stripping all transient `.cal_*` / `.dt_*` columns prior to output.
6. **Fail-Closed Track B (DP) Temporal & S3 Domain Rule:**
   - Under `dp_control(domain = "public")`, temporal columns **must** have public bounds supplied in `bounds` (accepting either `Date`/`POSIXct`/`difftime` or numeric epoch bounds) — otherwise stop with an actionable error.
   - Under `dp_control(domain = "dp")`, temporal columns without explicit `bounds` **must** spend the accounted `domain_frac` slice via `dp_estimate_bounds()` on their numeric epoch representation, then decode bin draws back to the original temporal S3 class and `tzone`.
   - Any unrecognized S3 class in Track B (`domain %in% c("public", "dp")`) must **error immediately** — never fall through to `derived = TRUE` `as.character()` unique extraction.

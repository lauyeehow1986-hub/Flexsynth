# Package index

## Synthesis

The two entry points.
[`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
handles flat, nested and longitudinal single tables;
[`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
synthesises several linked tables jointly.

- [`synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth.md)
  : Synthesise a single (optionally nested / longitudinal) table
- [`synth_linked()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked.md)
  : Jointly synthesise multiple linked nested / longitudinal tables
- [`as.data.frame(`*`<synth_result>`*`)`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/as.data.frame.synth_result.md)
  : Extract the synthetic data frame from a synth_result
- [`as.list(`*`<synth_linked_result>`*`)`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/as.list.synth_linked_result.md)
  : Extract the synthetic tables from a synth_linked_result

## Configuration

Tuning knobs, native temporal controls, relational schema builders, and
differential privacy.

- [`synth_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_control.md)
  : Tuning controls for synthesis

- [`temporal_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/temporal_control.md)
  : Temporal synthesis controls

- [`dp_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/dp_control.md)
  : Differential-privacy controls (Track B)

- [`sibling_control()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/sibling_control.md)
  : Control Parameters for Sequential Sibling-Summary Conditioning & CMI
  Scoring

- [`rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_schema.md)
  : Build a multi-table relational schema for Star, Fan, Snowflake, and
  DAG synthesis

- [`rel_fk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_fk.md)
  : Declare a foreign-key relationship between two tables

- [`rule_sum()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule_sum.md)
  : Declare a compositional sum-conservation rule across parent and
  child tables

- [`as_rel_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/as_rel_schema.md)
  :

  Coerce an external schema object to a `rel_schema`

- [`score_driver_fks()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/score_driver_fks.md)
  :

  Score Candidate Foreign Keys to Select the Cardinality Driver
  (`driver = TRUE`)

- [`order_fks_cmi()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/order_fks_cmi.md)
  : Order Non-Driver Foreign Keys via Greedy Conditional Mutual
  Information (CMI)

- [`order_siblings_cmi()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/order_siblings_cmi.md)
  : Order Sibling Spokes Under Shared Fan Hubs via Greedy CMI

- [`rel_optimize_schema()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rel_optimize_schema.md)
  :

  Optimize an Existing `rel_schema` Object in One Pass

- [`synth_linked_auto()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_linked_auto.md)
  : One-Call Optimized Multi-Table Relational Synthesis

## Methods

The synthesis-method registry and how to extend it.

- [`register_method()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/register_method.md)
  : Register a synthesis method
- [`list_methods()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/list_methods.md)
  : List the available synthesis methods

## Constraints

Row-wise and per-unit (temporal) logical constraints.

- [`rule()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rule.md)
  : Declare a synthesis constraint

## Inference

Pooled inference from synthetic data using published fully-synthetic
combining rules; calibration depends on the synthesis and analysis
models.

- [`pool_synth()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/pool_synth.md)
  : Pooled inference from synthetic data
- [`synth_glm()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/synth_glm.md)
  : Pooled generalised-linear analysis of synthetic data
- [`compare_estimates()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_estimates.md)
  : Specific-utility comparison of an analysis on real vs synthetic data
- [`rake_weights()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/rake_weights.md)
  : Calibrate synthetic data weights via iterative proportional fitting
  (raking)

## Evaluation

Utility diagnostics, empirical disclosure-risk measures, and referential
integrity checks for linked output.

- [`check_feasibility()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_feasibility.md)
  : Pre-synthesis feasibility and sample-size advisor

- [`plot(`*`<flexsynth_feasibility>`*`)`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_feasibility.md)
  : Plot a pre-synthesis feasibility assessment

- [`diagnose()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose.md)
  : Utility diagnostics comparing synthetic data to the real data

- [`diagnose_relational()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_relational.md)
  : Comprehensive Relational Diagnostics for Multi-Table Synthetic Data

- [`plot(`*`<flexsynth_relational_diagnosis>`*`)`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_relational_diagnosis.md)
  : Base-R Diagnostic Visuals for Relational Synthetic Data

- [`diagnose_stepwise()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/diagnose_stepwise.md)
  : Measure Stepwise Multi-Table Addition Degradation and PASV Table
  Drag

- [`compare_orders()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/compare_orders.md)
  :

  Audit Topological Synthesis-Order Sensitivity (`compare_orders`)

- [`plot(`*`<flexsynth_diagnostics>`*`)`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/plot.flexsynth_diagnostics.md)
  : Plot utility diagnostics

- [`disclosure_risk()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/disclosure_risk.md)
  : Empirical disclosure-risk diagnostics for synthetic data

- [`check_linkage()`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/check_linkage.md)
  : Check referential integrity of linked tables

## Package

- [`flexsynth`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/flexsynth-package.md)
  [`flexsynth-package`](https://lauyeehow1986-hub.github.io/Flexsynth/reference/flexsynth-package.md)
  : flexsynth: flexible synthetic data for nested, longitudinal and
  linked data

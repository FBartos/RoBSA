<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Choice of computation for a survival component

Uses the current settings when fitting, activating or retrying one model.

| | |
| --- | --- |
| Function | `.fit_component()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.assess_sample()`](dot-assess_sample.md), [`.bind_ensemble()`](dot-bind_ensemble.md), [`.exact_component()`](dot-exact_component.md), [`.gamma_block()`](dot-gamma_block.md), [`.sample_component()`](dot-sample_component.md) |
| Referred to by | [`.fit_components()`](dot-fit_components.md), [`.gamma_block()`](dot-gamma_block.md) |
| Name also occurs in | `.fit_components()`, `.run_component_worker()` |

## Model and estimand of the component calculation

Conditional on grid row `i` with positive prior mass, compute its log
evidence and posterior population as required by [`.bind_ensemble()`](dot-bind_ensemble.md).
Every sampling route targets the same declared component posterior.

## Derivation

1. Return an excluded record at zero weight. For all point laws use
   [`.exact_component()`](dot-exact_component.md).
2. For Gamma only, try [`.gamma_block()`](dot-gamma_block.md) when the effective adaptation
   count `adapt * thin` is at least 500. The default count is a policy
   for learning directions. Even a long adaptation from near shape one
   can give poor directions at a large, tightly concentrated shape.
3. For an eligible block use its local model and starts. Otherwise pass
   the original model and default starts to [`.sample_component()`](dot-sample_component.md).
   Record the failure stage or proceed to [`.assess_sample()`](dot-assess_sample.md).

## What must not change

The choice depends on the declaration, observations and settings before
sampling. Preserve the plan, requested counts and support on both routes.

## Decisions

None recorded

## Checks

`tests/testthat/test-gamma-block.R` and `tests/testthat/test-ensemble.R`.

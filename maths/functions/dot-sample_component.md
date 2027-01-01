<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Retained posterior chains for a component

Runs the selected sampler with the declared adaptation and extension policy.

| | |
| --- | --- |
| Function | `.sample_component()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.chain_diagnostics()`](dot-chain_diagnostics.md), [`.check_diagnostics()`](dot-check_diagnostics.md), [`.model()`](dot-model.md) |
| Referred to by | [`.fit_component()`](dot-fit_component.md) |
| Name also occurs in | `.fit_component()` |

## Model and estimand of the sampled component

Given the model, data and settings, target the joint posterior of [`.model()`](dot-model.md)
and retain the draw order and chain membership for evidence and prediction.

## Derivation

1. Pass `inits`, the component seed and sampling counts to
   `BayesTools::bt_autofit()`. With automatic fitting disabled set
   `restarts` and `max_extend` to zero.
2. The assessment uses [`.chain_diagnostics()`](dot-chain_diagnostics.md) and [`.check_diagnostics()`](dot-check_diagnostics.md).
   Extensions append draws after a new adaptation with the supplied budget.
3. Recompute diagnostics on the retained sample and record any unmet
   adaptive limits before the separate final assessment.

## What must not change

Keep warm-up out of the posterior sample. Do not silently drop warnings
or replace the requested sample size.

## Decisions

None recorded

## Checks

`tests/testthat/test-policy.R` and `tests/testthat/test-gamma-block.R`.

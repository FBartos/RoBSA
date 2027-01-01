<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Convergence criteria for a component

Applies the adaptive or final limits to [`.chain_diagnostics()`](dot-chain_diagnostics.md).

| | |
| --- | --- |
| Function | `.check_diagnostics()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.chain_diagnostics()`](dot-chain_diagnostics.md) |
| Referred to by | [`.chain_diagnostics()`](dot-chain_diagnostics.md), [`.sample_component()`](dot-sample_component.md) |
| Name also occurs in | `.sample_component()`, `.violations()` |

## Model and estimand of the diagnostic decision

For each free parameter compare the estimated mean error and its ratio
to posterior SD with their maxima, ESS with its minimum and the scale
ratio with its maximum. Only enabled limits count.

## Derivation

1. Mark parameters with missing ESS as `required`. A missing enabled
   statistic then fails. A missing scale ratio alone with available ESS
   is allowed, as for a single chain.
2. `BayesTools::bt_check_convergence()` returns all violations and the
   requested growth factor for automatic extension.

## What must not change

Check unrounded values. Keep final failure removal separate from the
decision to extend sampling.

## Decisions

None recorded

## Checks

`tests/testthat/test-policy.R` and `tests/testthat/test-compatibility.R`.

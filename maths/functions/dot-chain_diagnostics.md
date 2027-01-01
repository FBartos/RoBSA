<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Monte Carlo diagnostics within a survival component

Selects the sampled coordinates for [`.check_diagnostics()`](dot-check_diagnostics.md).

| | |
| --- | --- |
| Function | `.chain_diagnostics()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.check_diagnostics()`](dot-check_diagnostics.md) |
| Referred to by | [`.check_diagnostics()`](dot-check_diagnostics.md), [`.sample_component()`](dot-sample_component.md) |
| Name also occurs in | `.sample_component()` |

## Model and estimand of the monitored parameters

Given the retained chains of one model, assess the posterior mean error,
relative error, effective sample size and scale ratio of every free
coefficient and auxiliary parameter.

## Derivation

1. Take `free` from the declared laws, excluding point masses. Select the
   corresponding columns of `fit$population` in prior order.
2. Pass the draws and their chain labels to `BayesTools::bt_chain_stats()`.
   For equal chain lengths and estimated spectral densities at zero
   $`S_j(0)`$, the squared error of the pooled mean is estimated by
   $`\mathrm{mean}_j S_j(0)/N`$ for $`N`$ draws in total.

## What must not change

Do not classify a constant sampled column as a fixed parameter.

## Decisions

None recorded

## Checks

`tests/testthat/test-policy.R` and `tests/testthat/test-gamma-block.R`.

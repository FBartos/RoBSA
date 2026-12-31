<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Pointwise survival, density and hazard bands

Supplies fitted curves for `prepare_survival_plot()`.

| | |
| --- | --- |
| Function | `.prediction_panel()` in [R/prepare-plot.R](../../R/prepare-plot.R) |
| Refers to | [`.predict_population()`](dot-predict_population.md), [`predict.RoBSA()`](predict.RoBSA.md) |
| Referred to by | none |
| Name also occurs in | `prepare_survival_plot()` |

## Model and estimand of the prediction ribbon

At fixed covariates and each time $`t`$, take the posterior mean
and marginal quantiles $`Q_{.025}(t),Q_{.975}(t)`$ of the conditional
AFT function defined in [`.predict_population()`](dot-predict_population.md).

## Derivation

1. Space 101 times evenly over `time_range`, by default from zero to
   the largest observed endpoint. Omit zero for hazard and density.
2. Call [`predict.RoBSA()`](predict.RoBSA.md) once for all times and grid rows. Split `z`
   by row and use `Mean` for the line and the two CI columns for the band.

## What must not change

The interval is pointwise. Keep the same joint sample across times.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-event-targets.R`.

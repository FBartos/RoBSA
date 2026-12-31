<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prediction grid and conditioning population

Selects rows and models for [`.predict_population()`](dot-predict_population.md) and prediction plots.

| | |
| --- | --- |
| Function | `predict.RoBSA()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.predict_population()`](dot-predict_population.md) |
| Referred to by | [`.predict_population()`](dot-predict_population.md), [`.prediction_panel()`](dot-prediction_panel.md) |
| Name also occurs in | none |

## Model and estimand of prediction at specified covariates

For an AFT regression with fitted predictor map $`x(c)`$, evaluate
the posterior law of a conditional lifetime function at fixed covariates
$`c`$. Condition on the requested term alternative $`A`$ or use
all models. Separate predictions further condition on each model in
$`A`$. Missing grid settings use observed numeric means and first
factor levels.

## Derivation

1. `.prediction_event()` takes `predictor` when `conditional` is true
   or uses the explicit term label. `.prediction_grid()` takes complete
   `new_data` or crosses supplied covariate rows with every unspecified
   factor of the requested predictor, then fills remaining defaults.
2. Pass the fitted design and grid to `BayesTools::bt_design_at()`
   for `X`. This reuses the fitted levels, contrasts and scaling.
   The grid uses `design$variables`, so a term such as `log(x)` can
   cause rejection of raw `x` or leave the design without that input.
3. Call [`.predict_population()`](dot-predict_population.md) for the event, or restrict `models` by
   inclusion and use one mask $`1[M=i]`$ per eligible model. With
   resampling, pass the saved fit seed.

## What must not change

A grid specifies where to predict. It does not reweight models or
average over the empirical distribution of covariates.

## Decisions

None recorded

## Checks

`tests/testthat/test-event-targets.R` and `tests/testthat/test-maths-s1.R`.

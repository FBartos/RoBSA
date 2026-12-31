<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Moments and quantiles of a weighted posterior column

Summarizes finite draws for survival parameters, predictions and model plots.

| | |
| --- | --- |
| Function | `.estimate_table()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.predict_population()`](dot-predict_population.md) |
| Referred to by | [`.model_panels()`](dot-model_panels.md), [`.predict_population()`](dot-predict_population.md), [`.term_estimates()`](dot-term_estimates.md), [`summary.RoBSA()`](summary.RoBSA.md) |
| Name also occurs in | `.family_estimates()`, `.model_estimates()`, `.model_panels()`, `.predict_one()`, `.term_estimates()` |

## Model and estimand of the empirical posterior summary

For values $`v_j`$ of a quantity in one selected AFT population, let
$`q_j`$ denote normalized occurrence weights. Its empirical CDF,
mean and population SD are

```math
F(v)=\sum_j q_j 1[v_j\le v],\qquad m=\sum_j q_j v_j,\qquad d=\sqrt{\sum_j q_j(v_j-m)^2}.
```

The quantile is the smallest observed value at which $`F`$ reaches
the requested probability, with the minimum at zero.

## Derivation

1. Give the `values` matrix and `log_weight` to `BayesTools::bt_draws()`
   for masses proportional to $`\exp(\mathrm{log\_weight}_j)`$.
2. Request the median and `probs` from `BayesTools::bt_summary()` on
   this population. Each column has its own marginal summary.

## What must not change

Keep discrete jumps in the CDF and use population SD even when rows
have equal weights. Undefined predictions go through [`.predict_population()`](dot-predict_population.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-s1.R` and `tests/testthat/test-ensemble.R`.

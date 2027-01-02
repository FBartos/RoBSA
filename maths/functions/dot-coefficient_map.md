<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reported coefficients as sums of fitted ones

Gives the rows of [`summary.RoBSA()`](summary.RoBSA.md), `coef.RoBSA()` and the posterior plots.

| | |
| --- | --- |
| Function | `.coefficient_map()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`summary.RoBSA()`](summary.RoBSA.md) |
| Referred to by | [`.quantity_draws()`](dot-quantity_draws.md), [`.term_estimates()`](dot-term_estimates.md), [`summary.RoBSA()`](summary.RoBSA.md) |
| Name also occurs in | `.estimate_tables()`, `.resolve_plot()` |

## Model and estimand of the reported coefficients

The fitted predictor is $`\eta=X b`$, where numeric predictors have been centered and scaled
with `rescale_data = TRUE`. In original units $`\eta=X_0 b_0`$ for the design $`X_0`$ of the
supplied data, with $`b_0=Tb`$. The reported values are $`v=CTb`$, where $`C`$ gives the
effect of each factor level for `"effects"` and is the identity for `"raw"`. In fitted
units $`T`$ is the identity.

## Derivation

1. `BayesTools::bt_original_design()` supplies $`X_0`$ and `basis` $`T`$ with $`X=X_0T`$.
   A formula without a lower-order term, such as `~ x:z`, gets this term in $`X_0`$, because
   centering moves a part of the interaction into it.
2. `BayesTools::bt_coefficients()` multiplies the level effects of each term with $`T`$.
   Rows of reference levels, which are zero in every model, are left out.
3. `sources` are the fitted terms with a nonzero weight in the rows of a term. The `event` of a conditional
   result is the alternative of the term itself or, for a term that the formula leaves out, of one of its sources.

## What must not change

The map applies to joint draws, before any summary. The fitted parameters and
their priors do not depend on it.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`,
`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-coefficient-coding.R`.

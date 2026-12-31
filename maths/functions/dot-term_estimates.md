<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior contributions of predictor terms

Supplies term summaries and the means returned by `coef.RoBSA()`.

| | |
| --- | --- |
| Function | `.term_estimates()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.estimate_table()`](dot-estimate_table.md) |
| Referred to by | [`.quantity_draws()`](dot-quantity_draws.md), [`summary.RoBSA()`](summary.RoBSA.md), [`survival_samples()`](survival_samples.md) |
| Name also occurs in | `.bind_ensemble()`, `coef.RoBSA()`, `summary.RoBSA()` |

## Model and estimand of the contribution of a term

In $`\eta=\alpha+\sum_k X_k b_k`$, report the marginal posterior
of $`v_k=C_k b_k`$ for each term. For factors, $`C_k`$ evaluates
the fitted contrast products at each level combination, with numeric
multipliers set to one fitted unit. For a scalar numeric term it is one.
Use the full ensemble or condition separately on $`H_k=1`$ for
each term. Raw coordinates use the identity in place of $`C_k`$.

## Derivation

1. Select the coefficient `ids` and optional event `term` with
   `BayesTools::bt_samples()`. Conditional output skips terms with no
   active alternative. Absent terms contribute zero to the full average.
2. `.term_basis()` takes the block from `BayesTools::bt_term_cells()`
   with reference rows retained for factors. Each row of `values`
   is a draw, so the transformed matrix is $`B_k C_k^\top`$.
   For numeric terms the code assumes one coefficient, so default
   summaries fail for a multi-column basis such as `poly(x, 2)`.
3. Give this matrix and the log weights from `BayesTools::bt_sample_info()`
   to [`.estimate_table()`](dot-estimate_table.md). `coef.RoBSA()` takes the unconditional mean
   column, including fixed reference rows and excluding the intercept.
   Not stated in the help which posterior statistic `coef.RoBSA()` selects.

## What must not change

Transform joint draws before computing quantiles. Conditional rows
for different terms need not describe the same population.

## Decisions

None recorded

## Checks

`tests/testthat/test-event-targets.R`, `tests/testthat/test-ensemble.R`
and `tests/testthat/test-compatibility.R`.

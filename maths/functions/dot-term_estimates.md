<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior contributions of predictor terms

Supplies term summaries and the means returned by `coef.RoBSA()`.

| | |
| --- | --- |
| Function | `.term_estimates()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.coefficient_map()`](dot-coefficient_map.md), [`.estimate_table()`](dot-estimate_table.md), [`.quantity_draws()`](dot-quantity_draws.md) |
| Referred to by | [`.quantity_draws()`](dot-quantity_draws.md), [`survival_samples()`](survival_samples.md) |
| Name also occurs in | `.estimate_tables()` |

## Model and estimand of the contribution of a term

For the rows $`v=Mb`$ of a term in [`.coefficient_map()`](dot-coefficient_map.md), report the marginal posterior of
each $`v_j`$, in the full ensemble or given
$`\bigcup_{k\in S}\{H_k=1\}`$. For a term of the formula $`S`$ is the term itself, in both units.
For one that only original units have, $`S`$ are the fitted terms with a weight in its rows.

## Derivation

1. [`.quantity_draws()`](dot-quantity_draws.md) multiplies the joint draws by $`M^\top`$. Absent terms
   contribute zero to the full average.
2. For conditional rows it keeps the models with a term of $`S`$ under its alternative.
   Terms without such a model are left out.
3. [`.estimate_table()`](dot-estimate_table.md) summarizes each column with the log weights of the draws.
   `coef.RoBSA()` takes the unconditional means without the intercept.

## What must not change

Transform joint draws before computing quantiles. Conditional rows
for different terms need not describe the same population.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`,
`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-event-targets.R`, `tests/testthat/test-ensemble.R`
and `tests/testthat/test-coefficient-coding.R`.

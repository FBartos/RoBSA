<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Form of the default prior of a factor term

Gives the standard normal default of `RoBSA()` the family that the contrasts of a term need.

| | |
| --- | --- |
| Function | `.default_factor_prior()` in [R/core.R](../../R/core.R) |
| Refers to | none |
| Referred to by | [`.term_plan()`](dot-term_plan.md) |
| Name also occurs in | `.term_plan()` |

## Model and estimand of the default prior of a factor term

The coefficients of a term with level matrix $`C`$ are $`b\sim N(0,\sigma^2I)`$, so that

```math
E[Cb]=0,\qquad \mathrm{Cov}(Cb)=\sigma^2CC^\top.
```

## Derivation

1. With a mean-difference or orthonormal factor in the term use the multivariate normal prior
   $`N(0,\sigma^2I)`$, which does not depend on the order of the levels.
2. Otherwise use independent normal priors, which have the same density.

## What must not change

Only the default takes this form. `BayesTools::bt_regression()` refuses a stated
prior that does not fit the contrasts.

## Decisions

`2027-01-01-contrasts-decide-the-prior-family`

## Checks

`tests/testthat/test-axis-ownership.R`.

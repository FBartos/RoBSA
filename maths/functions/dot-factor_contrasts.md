<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Contrasts of the factors in a survival model

Resolves the coefficient coordinates used by [`.term_plan()`](dot-term_plan.md).

| | |
| --- | --- |
| Function | `.factor_contrasts()` in [R/core.R](../../R/core.R) |
| Refers to | [`.term_plan()`](dot-term_plan.md) |
| Referred to by | [`.term_plan()`](dot-term_plan.md) |
| Name also occurs in | `.term_plan()` |

## Model and estimand of a factor contribution

For an AFT term with level matrix $`C`$ and coefficient vector
$`b`$, level contributions to log time are $`Cb`$. A product term
uses products of contrast entries in fitted axis order. Each factor has one
matrix $`C`$ in all terms.

## Derivation

1. `BayesTools::bt_factor_contrasts()` takes the contrast of a factor from the priors of its main
   effect under both hypotheses.
2. A factor without such a prior has the contrast of the default prior of the alternative.
3. In an update, the contrast of the earlier fit replaces the one of the default prior, and
   a main effect with another one is refused.

## What must not change

Keep one basis per factor. The same coefficient SD can imply different
level variances after a change of basis. The prior of an interaction sets no contrast.

## Decisions

`2027-01-01-contrasts-decide-the-prior-family`,
`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-axis-ownership.R` and `tests/testthat/test-compatibility.R`.

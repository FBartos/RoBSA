<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Factor bases and priors for interaction terms

Resolves the coefficient coordinates used by [`.term_plan()`](dot-term_plan.md).

| | |
| --- | --- |
| Function | `.factor_choices()` in [R/core.R](../../R/core.R) |
| Refers to | [`.term_plan()`](dot-term_plan.md) |
| Referred to by | [`.term_plan()`](dot-term_plan.md) |
| Name also occurs in | `.term_plan()` |

## Model and estimand of a factor contribution

For an AFT term with level matrix $`C`$ and coefficient vector
$`b`$, level contributions to log time are $`Cb`$. A product term
uses products of contrast entries in fitted axis order. Under an
isotropic normal template $`b\sim N(0,\sigma^2 I)`$, its level law has

```math
E[Cb]=0,\qquad \mathrm{Cov}(Cb)=C(\sigma^2 I)C^\top.
```

## Derivation

1. For each axis, combine inherited coding or its main effect declaration
   with explicit declarations from terms sharing that axis. `.contrast_law()`
   ignores a zero spike because $`C0=0`$ for every basis.
2. Require agreement. For an unconstrained axis use a unique explicit
   alternative preference when available, then the alternative template.
3. For each `basis` compare both hypotheses with the resolved `coding`.
   An implicit untruncated centered normal can use the fitted product
   basis. Pass its parameters and weight to `BayesTools::prior()`.
   The covariance above follows by pulling the fixed matrix outside
   the expectation of the outer product.

## What must not change

Keep one basis per axis. The same coefficient SD can imply different
level variances after a change of basis.

## Decisions

None recorded

## Checks

`tests/testthat/test-axis-ownership.R` and `tests/testthat/test-compatibility.R`.

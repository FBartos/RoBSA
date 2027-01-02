<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# AFT predictor and hypothesis priors

Defines the design and candidate term laws for the model grid.

| | |
| --- | --- |
| Function | `.term_plan()` in [R/core.R](../../R/core.R) |
| Refers to | [`.bind_ensemble()`](dot-bind_ensemble.md), [`.check_improper()`](dot-check_improper.md), [`.default_factor_prior()`](dot-default_factor_prior.md), [`.factor_contrasts()`](dot-factor_contrasts.md), [`.score()`](dot-score.md) |
| Referred to by | [`.factor_contrasts()`](dot-factor_contrasts.md) |
| Name also occurs in | `.plan()` |

## Model and estimand of the log time predictor

In family $`d`$, write the lifetime as $`T_i=e^{\eta_i}U_{id}`$,
where $`U_{id}`$ has the unit-scale distribution in [`.score()`](dot-score.md).
For term blocks $`X_j`$,

```math
\eta_i=\alpha_d+\sum_j X_{ij}b_j,\qquad b_j\mid H_j=h\sim\Pi_{jh}.
```

Tested terms have two declared laws. Compulsory terms take the alternative.
Defaults are $`\alpha_d\sim N(0,5^2)`$, a point at zero versus
standard normal slope coordinates, and a standard half-normal auxiliary
with density $`2\phi(a)`$ for $`a>0`$, where $`\phi`$ is the
standard normal density. Exponential has no auxiliary.

## Derivation

1. Order `tests` by formula terms. Send the right-hand side, data,
   scaling flag and initial treatment contrasts to `BayesTools::bt_design()`.
   When scaled, numeric inputs enter as $`(x-\bar x)/s_x`$ using
   the training sample SD, before forming products.
2. Select factor templates for terms involving factors and scalar
   templates otherwise. An explicit pair supplies both laws. A single
   law replaces the alternative. `prior_none()` uses a weighted zero
   point via `BayesTools::prior()`. `.prior_for()` selects each family
   intercept and auxiliary from explicit laws before defaults.
3. `RoBSA::prior_factor()` defaults to orthonormal coding and passes
   the contrast explicitly to `BayesTools::prior_factor()`, whose default
   is `meandif`. The fitting templates in `RoBSA()` use treatment coding.
   Rebuild `design` if [`.factor_contrasts()`](dot-factor_contrasts.md) changes the contrasts.
4. [`.default_factor_prior()`](dot-default_factor_prior.md) adapts the default of the alternative to the contrasts of each term.

## What must not change

A term is one hypothesis even with multiple coefficients. Preserve
its fitted scale, template weights and any nonzero null.
`.check_law()` accepts flat priors. [`.check_improper()`](dot-check_improper.md) refuses them in
only some models, because the odds in [`.bind_ensemble()`](dot-bind_ensemble.md) need the same
improper priors in all models.

## Decisions

None recorded

## Checks

`tests/testthat/test-axis-ownership.R`, `tests/testthat/test-compatibility.R`
and `tests/testthat/test-ensemble.R`.

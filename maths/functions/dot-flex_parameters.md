<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Location and log auxiliary on the fitting or AFT scale

Provides aligned estimates and standard errors for [`extract_flexsurv()`](extract_flexsurv.md)
and [`calibrate_meta_analytic()`](calibrate_meta_analytic.md).

| | |
| --- | --- |
| Function | `.flex_parameters()` in [R/calibration.R](../../R/calibration.R) |
| Refers to | [`.score()`](dot-score.md), [`calibrate_meta_analytic()`](calibrate_meta_analytic.md), [`extract_flexsurv()`](extract_flexsurv.md) |
| Referred to by | [`calibrate_meta_analytic()`](calibrate_meta_analytic.md), [`extract_flexsurv()`](extract_flexsurv.md) |
| Name also occurs in | `calibrate_meta_analytic()`, `extract_flexsurv()` |

## Model and estimand of the unconstrained coefficients

For a location-only regression in `flexsurvreg`, let $`b`$ be the
fitted coefficient vector with estimated covariance $`V`$. The target
is each coefficient and its Wald standard error on the fitting scale or
with location expressed as the log time multiplier in [`.score()`](dot-score.md).

## Derivation

1. For exponential and gamma, $`T=U/\lambda`$, hence
   $`\eta=-\log\lambda`$. If `aft_sign` is true, negate the intercept
   and every slope of log rate. Log scale and normal meanlog already
   equal $`\eta`$. Retain log shape or log sdlog for `aux`.
2. With this diagonal sign matrix $`D`$, the covariance becomes
   $`DVD^\top`$. Since $`D_{jj}^2=1`$, `s` remains $`\sqrt{V_{jj}}`$.

## What must not change

Keep estimates and covariance in the same order. Only location
coordinates change sign.

## Decisions

None recorded

## Checks

`tests/testthat/test-survival.R` and `tests/testthat/test-compatibility.R`.

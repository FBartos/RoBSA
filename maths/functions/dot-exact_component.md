<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence of a fully fixed survival model

Evaluates the original outcomes directly.

| | |
| --- | --- |
| Function | `.exact_component()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.score()`](dot-score.md) |
| Referred to by | [`.fit_component()`](dot-fit_component.md), [`aft_log()`](aft_log.md) |
| Name also occurs in | `.fit_component()` |

## Model and estimand of the point-prior integral

Given a point prior at $`\theta_0`$, marginal likelihood is
$`\int L(y\mid\theta)\,d\delta_{\theta_0}(\theta)=L(y\mid\theta_0)`$.

## Derivation

1. Read the locations into `values` and form `eta` by multiplying the
   original design by those values in design ID order. Exponential uses
   shape one. Other families take their fixed `aux`.
2. Independence makes `logml` the sum of the observed log contributions
   from [`.score()`](dot-score.md) in the original row order.

## What must not change

Preserve normalizing constants and event time Jacobians. A nonfinite
result is a scoring failure.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths.R` and `tests/testthat/test-ensemble.R`.

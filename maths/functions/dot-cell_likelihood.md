<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# An AFT likelihood on repeated design rows

Builds the JAGS observation and data for [`Cells::logDensity()`](Cells__logDensity.md).

| | |
| --- | --- |
| Function | `.cell_likelihood()` in [R/models.R](../../R/models.R) |
| Refers to | [`.row_ids()`](dot-row_ids.md), [`.score()`](dot-score.md), [`Cells::logDensity()`](Cells__logDensity.md), [`PowerSum::evaluate()`](PowerSum__evaluate.md) |
| Referred to by | [`.model()`](dot-model.md), [`.row_ids()`](dot-row_ids.md), [`.score()`](dot-score.md), [`Cells::logDensity()`](Cells__logDensity.md), [`PowerSum::evaluate()`](PowerSum__evaluate.md) |
| Name also occurs in | `.model()` |

## Model and estimand of the partition of survival observations

Given the final design `design$matrix` $`X`$, term priors and family,
the observed likelihood is the product of [`.score()`](dot-score.md) contributions on
the probability scale with $`\eta_i=X_i\beta`$. The response `y`
has exact events and right, left or interval censoring. The partition
must preserve this product at every allowed parameter vector.

## Derivation

1. Delete only columns whose term is fixed at zero when forming `active`.
   Identical remaining rows give the same predictor for all coefficients.
   [`.row_ids()`](dot-row_ids.md) assigns `cell` in first occurrence order. `first` selects
   the representative predictors in the original design. With no active
   columns all predictors equal zero.
2. Positive events and right censors share a cumulative hazard sum for
   exponential and Weibull. For log-normal and Gamma only events enter
   `group`. Log-logistic rows stay in `raw`. Collapse repeated raw rows
   only if cell, time, status and upper endpoint all match. Their `count`
   is the power of that likelihood contribution.
3. Put one grouped row per occupied group before the raw rows. Its
   `count` is the number of events $`n`$. With `top` $`h`$ the maximum
   log time in the group, let `shift` $`u_i=\log t_i-h`$. For Weibull
   and log-normal, store `logTime` $`=h`$ and, in the unused `end` field,
   `distance` $`=-\sum_{\rm events}u_i/n`$. Their difference is the mean
   event log time. With no events set the unused distance to zero.
4. For log-normal, `moment` is the sum of $`(u_i+\mathrm{distance})^2`$.
   For Weibull, store $`h`$ and let [`PowerSum::evaluate()`](PowerSum__evaluate.md) sum powers
   for the current shape. Its `group` indices refer to the packed rows.
5. For exponential and Gamma, `moment` stores
   $`\log\sum_i t_i=h+\log\sum_i e^{u_i}`$. Gamma also needs the
   mean log event time. Pass `M` packed rows and `K` predictors to
   the same observation node for sampling and replay.

## What must not change

Keep fixed nonzero effects, transformed columns and fitted contrasts.
A censored maximum can exceed every event. Never use an interval endpoint
as a distance or interchange predictor and packed row indices.

## Decisions

None recorded

## Checks

`tests/testthat/test-cells.R` and `maths/checks/cells.py`.

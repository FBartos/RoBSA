<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# AFT estimates and Wald limits

Converts a fitted location regression to the coordinates of `RoBSA()`.

| | |
| --- | --- |
| Function | `extract_flexsurv()` in [R/calibration.R](../../R/calibration.R) |
| Refers to | [`.flex_parameters()`](dot-flex_parameters.md) |
| Referred to by | [`.flex_parameters()`](dot-flex_parameters.md) |
| Name also occurs in | none |

## Model and estimand of reported AFT coefficients

For a coefficient with approximately normal estimate $`\hat b`$
and standard error $`s`$, report the fitted value and two-sided
Wald interval, with the auxiliary expressed in its original units.

## Derivation

1. [`.flex_parameters()`](dot-flex_parameters.md) returns `p` on the AFT location and log
   auxiliary scales. The standard normal pivot gives the three values
   `b` equal to $`(\hat b,\hat b-1.96s,\hat b+1.96s)`$.
2. For `aux` exponentiate all three. Monotonicity preserves the
   endpoint order and the coverage event.

## What must not change

The field `mean` holds the transformed point estimate. No log-normal
mean correction applies to a fitted coefficient.

## Decisions

None recorded

## Checks

`tests/testthat/test-survival.R` and `tests/testthat/test-event-targets.R`.

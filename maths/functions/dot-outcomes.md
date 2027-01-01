<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Censoring events for the AFT likelihood

Encodes the response for model construction and [`.score()`](dot-score.md).

| | |
| --- | --- |
| Function | `.outcomes()` in [R/core.R](../../R/core.R) |
| Refers to | [`.score()`](dot-score.md) |
| Referred to by | [`.plan()`](dot-plan.md), [`.score()`](dot-score.md) |
| Name also occurs in | `.plan()` |

## Model and estimand of the observed time and event

For a continuous lifetime $`T>0`$, observe a right censor $`T>t`$,
an event at $`t`$, a left censor $`T\le t`$ or an interval
$`t<T\le b`$. These observations determine which likelihood to use
for the corresponding predictor row.

## Derivation

1. Read `time` and `status` from the first and last columns of the
   `Surv` response. A zero flag in a left-censored response means
   $`T\le t`$, so map it to code 2.
2. Keep the remaining codes and copy the second column to `end` only
   for code 3. Other rows have a zero placeholder.

## What must not change

Preserve row order and endpoint pairing. Only right censoring and
interval starts admit zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-survival.R`.

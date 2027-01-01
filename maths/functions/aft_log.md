<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Row scores in the original response order

Exposes [`aft_score()`](aft_score.md) to [`.score()`](dot-score.md).

| | |
| --- | --- |
| Function | `aft_log()` in [src/RoBSA.cc](../../src/RoBSA.cc) |
| Refers to | [`.exact_component()`](dot-exact_component.md), [`.score()`](dot-score.md), [`aft_score()`](aft_score.md) |
| Referred to by | [`aft_score()`](aft_score.md) |
| Name also occurs in | `.score()`, `src/RoBSA.cc` |

## Model and estimand of the vector of observed scores

Given a common family and row-specific predictors, auxiliaries and
observations, return the log likelihood contribution of each row as
defined by [`.score()`](dot-score.md). These are densities in time units or probabilities.

## Derivation

1. After R expands scalar inputs, align `t`, `eta`, `aux`, `status` and
   `end` by index. The integer `family` selects the common unit-scale law.
2. Apply [`aft_score()`](aft_score.md) to each tuple. The caller sums the result for
   independent observations in [`.exact_component()`](dot-exact_component.md).

## What must not change

Keep the row order and paired endpoints, including interval starts at zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-event-targets.R` and `tests/testthat/test-maths.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Membership of model-level inclusion events

Defines the events used in [`.bind_ensemble()`](dot-bind_ensemble.md).

| | |
| --- | --- |
| Function | `.events()` in [R/models.R](../../R/models.R) |
| Refers to | [`.bind_ensemble()`](dot-bind_ensemble.md) |
| Referred to by | [`.inference()`](dot-inference.md) |
| Name also occurs in | `.bind_ensemble()`, `.inference()`, `survival_samples()` |

## Model and estimand of the component indicators

For each model, a term indicator equals one for the declared alternative.
A family indicator equals one for membership in that family. The posterior
probability of an event is the sum of the probabilities of its member models.

## Derivation

1. Compare `grid$family` with each distinct family to form `by_family`.
2. Append these columns to `grid$included` in unchanged component order.

## What must not change

Preserve the distinction between an alternative and a realized nonzero
coefficient. A point null need not equal zero.

## Decisions

None recorded

## Checks

`tests/testthat/test-event-targets.R` and `tests/testthat/test-maths.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior laws of one component

Selects the specification for [`.model()`](dot-model.md).

| | |
| --- | --- |
| Function | `.priors_for()` in [R/models.R](../../R/models.R) |
| Refers to | [`.model()`](dot-model.md), [`.model_grid()`](dot-model_grid.md) |
| Referred to by | [`.model()`](dot-model.md), [`.plan()`](dot-plan.md) |
| Name also occurs in | `.model()`, `.plan()` |

## Model and estimand of the conditional prior

Given the family and hypothesis row `i` of [`.model_grid()`](dot-model_grid.md), the prior
uses that family's intercept and auxiliary and each term's selected law
on its fitted basis. A term may have several dependent coefficients.

## Derivation

1. Select the intercept by `family`. Use `included` to choose `alt` or
   `null` for each term in `choices`.
2. Add `aux` for each family except exponential, whose shape equals one.

## What must not change

Keep the declared joint law and its contrast. A null can have a continuous
prior. Intercept and auxiliary prior weights do not enter the model odds.

## Decisions

None recorded

## Checks

`tests/testthat/test-axis-ownership.R` and `tests/testthat/test-policy.R`.

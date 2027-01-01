<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Common coefficient basis for nested formulas

Finds a design for pooling the rows of [`.append_plan()`](dot-append_plan.md).

| | |
| --- | --- |
| Function | `.union_design()` in [R/models.R](../../R/models.R) |
| Refers to | [`.append_plan()`](dot-append_plan.md) |
| Referred to by | [`.append_plan()`](dot-append_plan.md) |
| Name also occurs in | `.append_plan()` |

## Model and estimand of the common predictor

A component on its original coordinates $`J`$ must retain
$`X_J\beta_J`$ in a common design. Added coordinates have coefficient
zero in that component.

## Derivation

1. Check common factor contrasts and reuse either design if it contains
   all `keys`.
2. Otherwise, each ordered interaction requires its first remaining
   variable to precede the others. Repeatedly emit unblocked variables
   into `order`. A cycle prevents a common ordering.
3. Construct the formula with that order, remove absent main effects
   and rebuild on the original data and scaling with the combined contrasts.

## What must not change

Reordering an interaction can change the coordinate labels of fitted
coefficients. The caller checks the resulting columns against both designs.

## Decisions

None recorded

## Checks

`tests/testthat/test-axis-ownership.R` and `tests/testthat/test-compatibility.R`.

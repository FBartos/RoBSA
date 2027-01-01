<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normalized discrete weights

Converts log masses to probabilities.

| | |
| --- | --- |
| Function | `.weights()` in [R/models.R](../../R/models.R) |
| Refers to | none |
| Referred to by | [`.model_grid()`](dot-model_grid.md) |
| Name also occurs in | `.grid_table()`, `.setup_tables()` |

## Model and estimand of the normalized model masses

Given log weights $`l_i`$ with a finite maximum, return
$`p_i=e^{l_i}/\sum_j e^{l_j}`$.

## Derivation

1. Divide numerator and denominator by $`\exp(\max_j l_j)`$.
2. Normalize the resulting `x` by its sum. A log weight of negative
   infinity gives zero mass.

## What must not change

A finite log mass that underflows is an error. Only declared zero masses
may disappear.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-maths.R`.

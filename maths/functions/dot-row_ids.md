<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exact classes of equal rows

Indexes shared predictors and repeated observations for [`.cell_likelihood()`](dot-cell_likelihood.md).

| | |
| --- | --- |
| Function | `.row_ids()` in [R/models.R](../../R/models.R) |
| Refers to | [`.cell_likelihood()`](dot-cell_likelihood.md) |
| Referred to by | [`.cell_likelihood()`](dot-cell_likelihood.md) |
| Name also occurs in | `.cell_likelihood()` |

## Model and estimand of the row partition

Given the supplied `columns`, rows belong to one class exactly when
their entries agree in every column.

## Derivation

1. Match each value to its first distinct value within a column. This
   replaces each finite numeric value by an integer with the same equality
   relation.
2. Join the integers with separators and match the resulting `key` in
   order of first appearance. Equal keys have identical integer tuples.

## What must not change

Formatting doubles directly can merge distinct predictor values or times.

## Decisions

None recorded

## Checks

`tests/testthat/test-cells.R`.

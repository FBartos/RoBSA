<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Combining previously fitted and additional models

Extends the component grid without refitting earlier successful models.

| | |
| --- | --- |
| Function | `.append_plan()` in [R/models.R](../../R/models.R) |
| Refers to | [`.union_design()`](dot-union_design.md) |
| Referred to by | [`.union_design()`](dot-union_design.md) |
| Name also occurs in | `update.RoBSA()` |

## Model and estimand of the expanded model space

For identical observed outcomes, the new space is the concatenation of
the original and added components. Their unnormalized weights and conditional
parameters retain their original meanings on the shared predictor basis.

## Derivation

1. Form `keys` and obtain [`.union_design()`](dot-union_design.md). Check each original set of
   columns by ID and value before extending its inclusion matrix.
2. Assign absent terms zero effect and false inclusion. Stack the two
   matrices, families and log weights. Preserve both sets of models and
   component priors.
3. A term is tested when any model omits its alternative. Keep the latest
   declarations for future additions, inheriting a previous null when the
   added model specifies only the alternative.

## What must not change

Keep each component's own observation graph and cell partition. Normalize
the combined weights together and check improper priors across the union.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R` and `tests/testthat/test-improper-priors.R`.

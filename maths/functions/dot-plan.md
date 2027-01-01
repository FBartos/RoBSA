<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Common observations and declarations for an ensemble

Constructs the component space before estimation.

| | |
| --- | --- |
| Function | `.plan()` in [R/models.R](../../R/models.R) |
| Refers to | [`.check_improper()`](dot-check_improper.md), [`.model()`](dot-model.md), [`.model_grid()`](dot-model_grid.md), [`.outcomes()`](dot-outcomes.md), [`.priors_for()`](dot-priors_for.md), [`.term_plan()`](dot-term_plan.md) |
| Referred to by | [`.model_grid()`](dot-model_grid.md) |
| Name also occurs in | `RoBSA()`, `update.RoBSA()` |

## Model and estimand of the ensemble specification

All components condition on the same observations and design. Given a
formula, priors and possible families, each component consists of its
hypotheses, conditional prior, likelihood and unnormalized model weight.

## Derivation

1. [`.outcomes()`](dot-outcomes.md) fixes the response and [`.term_plan()`](dot-term_plan.md) resolves transformations,
   contrasts and term hypotheses. [`.model_grid()`](dot-model_grid.md) enumerates their weights.
2. Resolve family laws with explicit priors taking precedence over defaults.
   Retain laws declared for later additions.
3. Store [`.model()`](dot-model.md) and [`.priors_for()`](dot-priors_for.md) for every row, including zero-weight
   rows that a later update can activate.

## What must not change

Resolve the final design before grouping. Preserve prior provenance for
[`.check_improper()`](dot-check_improper.md) and additions to an existing fit.

## Decisions

None recorded

## Checks

`tests/testthat/test-axis-ownership.R` and `tests/testthat/test-improper-priors.R`.

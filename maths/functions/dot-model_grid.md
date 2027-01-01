<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior mass of each survival model

Enumerates the family and predictor hypotheses used by [`.plan()`](dot-plan.md).

| | |
| --- | --- |
| Function | `.model_grid()` in [R/models.R](../../R/models.R) |
| Refers to | [`.plan()`](dot-plan.md), [`.weights()`](dot-weights.md) |
| Referred to by | [`.plan()`](dot-plan.md), [`.priors_for()`](dot-priors_for.md) |
| Name also occurs in | `.plan()` |

## Model and estimand of the model grid

Given family weights $`w_f`$ and one prior weight $`w_{jh}`$ per
term and hypothesis, a component $`(f,h)`$ has prior probability
proportional to $`w_f\prod_j w_{j h_j}`$. A compulsory term always
takes its alternative. A zero weight excludes the component.

## Derivation

1. With `k` tests there are $`2^k`$ assignments per family. Cycle
   `family` fastest. The bits of `index` select the alternatives in
   `plan$tests` order and fill `included`.
2. Start `log_weight` at the log family weight. Add the log alternative
   weight for each compulsory term, then the log weight of each selected
   hypothesis. [`.weights()`](dot-weights.md) normalizes the full grid.

## What must not change

Keep compulsory terms in the product when comparing nested formulas.
A model label records the declared hypothesis, even at a nonzero null.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R` and `tests/testthat/test-maths.R`.

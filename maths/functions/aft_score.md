<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log likelihood of one observed lifetime

Handles the two endpoints of an interval for [`aft_log()`](aft_log.md) and [`Cells::logDensity()`](Cells__logDensity.md).

| | |
| --- | --- |
| Function | `aft_score()` in [src/RoBSA.cc](../../src/RoBSA.cc) |
| Refers to | [`Cells::logDensity()`](Cells__logDensity.md), [`aft_log()`](aft_log.md), [`contribution()`](contribution.md) |
| Referred to by | [`.score()`](dot-score.md), [`Cells::logDensity()`](Cells__logDensity.md), [`aft_log()`](aft_log.md), [`contribution()`](contribution.md) |
| Name also occurs in | `src/RoBSA.cc` |

## Model and estimand of the interval probability

Conditional on the AFT predictor and auxiliary, a recorded interval
$`(t,b]`$ contributes $`\log P(t<T\le b)`$ under independent censoring.
Here `end` is $`b`$ and `status` selects the observation type.

## Derivation

1. For a single endpoint return [`contribution()`](contribution.md) directly. For an interval
   subtract CDFs $`F(b)-F(t)`$ if `cdf` $`=\log F(b)\le-\log 2`$.
   Otherwise use survivals $`S(t)-S(b)`$ to avoid subtracting two
   probabilities near one in the upper tail.
2. With `a` and `b` the log probabilities in subtraction order, factor
   out $`e^a`$. The log difference is $`a+\log[-\mathrm{expm1}(b-a)]`$.
   Zero leading mass gives log zero. Finite indistinguishable bounds
   cannot give a resolved probability.

## What must not change

Pair the original endpoints and reverse the subtraction for survival.

## Decisions

None recorded

## Checks

`tests/testthat/test-cells.R` and `tests/testthat/test-maths.R`.

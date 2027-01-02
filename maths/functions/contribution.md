<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# An event or a one-sided censoring limit

Evaluates the individual terms of [`aft_score()`](aft_score.md).

| | |
| --- | --- |
| Function | `contribution()` in [src/RoBSA.cc](../../src/RoBSA.cc) |
| Refers to | [`.score()`](dot-score.md), [`aft_score()`](aft_score.md) |
| Referred to by | [`.score()`](dot-score.md), [`Cells::logDensity()`](Cells__logDensity.md), [`aft_score()`](aft_score.md) |
| Name also occurs in | `src/RoBSA.cc` |

## Model and estimand of the contribution at one time

Given log scale `eta` $`\eta`$ and auxiliary `aux` $`a`$, write
$`T=e^\eta U`$. Under independent censoring, return log density
at an event, log CDF at a left censor and log survival at a right
censor. The five unit-scale laws of $`U`$ are those of [`.score()`](dot-score.md).

## Derivation

1. For positive `time` $`t`$, put `lt` $`=\log t`$ and
   `z` $`=\log t-\eta`$. Changing from log time to time subtracts
   `lt` from the log density because $`dz/dt=1/t`$.
2. For Weibull, $`U^a`$ is unit exponential. Thus `v` $`=az`$,
   `h` $`=e^v`$, log survival is $`-h`$ and log density is
   $`\log a+v-\log t-h`$. Exponential fixes shape to one. The
   left probability is $`1-e^{-h}`$, asymptotic to $`h`$ at zero.
3. For log-normal and log-logistic lifetimes, use the normal law
   with SD $`a`$ and logistic law with scale $`1/a`$, respectively,
   at `z`. Both are centered at zero. `lower` selects the lower tail.
4. For Gamma, $`U`$ has shape $`a`$ and rate one. Substituting
   $`u=e^z`$ gives log density $`az-u-\log\Gamma(a)-\log t`$.
   When `u` underflows the lower tail uses $`u^a/\Gamma(a+1)`$
   and log survival returns zero, a limitation for very small shapes.
5. At zero, survival is one and the CDF is zero. The log-normal density
   vanishes. The other densities vary as $`t^{a-1}`$, with limit
   $`e^{-\eta}`$ at shape one.

## What must not change

Keep the observed time units, family order and tail direction. Censoring
probabilities have no time Jacobian.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths.R` and `tests/testthat/test-cells.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint observed log likelihood by design cell

Scores the data compiled by [`.cell_likelihood()`](dot-cell_likelihood.md) in sampling and bridge replay.

| | |
| --- | --- |
| Function | `Cells::logDensity()` in [src/RoBSA.cc](../../src/RoBSA.cc) |
| Refers to | [`.cell_likelihood()`](dot-cell_likelihood.md), [`PowerSum::evaluate()`](PowerSum__evaluate.md), [`aft_score()`](aft_score.md), [`contribution()`](contribution.md) |
| Referred to by | [`.cell_likelihood()`](dot-cell_likelihood.md), [`.gamma_block()`](dot-gamma_block.md), [`PowerSum::evaluate()`](PowerSum__evaluate.md), [`aft_score()`](aft_score.md) |
| Name also occurs in | `src/RoBSA.cc` |

## Model and estimand of the cell likelihood

Conditionally independent lifetimes have $`T_i=e^{\eta_c}U_i`$
in cell $`c`$, with family and auxiliary `a` as in [`contribution()`](contribution.md).
Given noninformative censoring, sum log densities for events, log
survivals for right censors, log CDFs for left censors and log interval
probabilities for bounded observations. The sum includes all constants.

## Derivation

**Step 1.** `p[0]` holds the predictors indexed by `p[5]`. For ordinary rows
`obs` is 0 through 3. Multiply [`aft_score()`](aft_score.md) at `x[i]` and `p[4][i]`
by the multiplicity `n`. Positive log-logistic events and right
censors use stored `lt` directly. With `u` $`=a(\log t-\eta)`$
and `q` $`=\log(1+e^{-|u|})`$, factor the larger term from
$`1+e^u`$ to get $`\log S=-\max(0,u)-q`$ and
$`\log f=\log a-\log t-|u|-2q`$.

**Step 2.** On grouped rows `n` counts events. Let $`E`$ contain their times
and $`D`$ also include positive right censors for exponential and
Weibull. For exponential, sum $`-t e^{-\eta}`$ over $`D`$ and
add $`-\eta`$ per event. With `moment` $`=\log\sum_D t`$,
this is $`-n\eta-\exp(\mathrm{moment}-\eta)`$.

**Step 3.** For Weibull, `lt` and `moment` hold $`h=\max_D\log t`$.
With `distance` in `p[4]` the event mean log time is
$`m=h-\mathrm{distance}`$ when $`n>0`$. Each event adds
$`\log a+a(\log t-\eta)-\log t`$ to the log survival.
[`PowerSum::evaluate()`](PowerSum__evaluate.md) supplies `p[9][i]` $`=P`$. The sum is

```math
n[\log a+a(m-\eta)-m]-\exp[a(h-\eta)+P].
```

With no events only the second term remains.

**Step 4.** For log-normal events use the same anchored mean over $`E`$.
Since $`\sum_E(\log t-m)=0`$, the residual sum of squares is
`moment` $`+n(m-\eta)^2`$, where `moment` is the sum about $`m`$.
With `dev` $`=(m-\eta)/a`$ the cell contributes

```math
n[-\log(a\sqrt{2\pi})-m-\mathrm{dev}^2/2]-\mathrm{moment}/(2a^2).
```

**Step 5.** For Gamma events `lt` stores $`m`$ directly, `z` is $`m-\eta`$
and `moment` is $`\log\sum_E t`$. Summing the log densities gives

```math
n[az-m-\log\Gamma(a)]-\exp(\mathrm{moment}-\eta).
```

All remaining censors use step 1.

## What must not change

Retain the event Jacobian and the shape constants. Subtract the predictor
from the anchor before subtracting the event distance. The cell index
and the index of the cached sum have different meanings.

## Decisions

None recorded

## Checks

`maths/checks/cells.py`, `tests/testthat/test-cells.R` and `tests/testthat/test-gamma-block.R`.

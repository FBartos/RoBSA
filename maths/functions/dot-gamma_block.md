<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint slice update of Gamma shape and regression coefficients

Supplies the sampler declaration and initial values for [`.fit_component()`](dot-fit_component.md).

| | |
| --- | --- |
| Function | `.gamma_block()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.fit_component()`](dot-fit_component.md), [`Cells::logDensity()`](Cells__logDensity.md) |
| Referred to by | [`.fit_component()`](dot-fit_component.md) |
| Name also occurs in | `.fit_component()` |

## Model and estimand of the Gamma block

For $`T_i\mid\beta,a\sim\mathrm{Gamma}(a,\mathrm{scale}=e^{X_i\beta})`$,
condition on the observed events and censoring ranges. Write `x` for
the free regression coefficients and positive shape `aux` on their
original scales. With fixed coordinates held at their point values,
the log target is the observed log likelihood of [`Cells::logDensity()`](Cells__logDensity.md)
plus the sum of the declared normal log priors on their supports.

## Derivation

1. Require both the intercept and shape among the free `sites`. Allow
   normal laws, including truncations, and point laws only. The block
   contains every free site. The limit of 32 matches the dimension
   supported for learned directions by BayesTools.
2. Given `positive`, the $`n>0`$ positive recorded times, put
   $`m=\sum_i\log t_i/n`$. For each chain take `spread` $`r`$ equally
   spaced from $`-1/\sqrt n`$ to $`1/\sqrt n`$, or zero for one
   chain. Set `location` to $`m-r`$ and `aux` to $`e^r`$. At zero
   predictor values the starting mean lifetime is $`e^{m-r}e^r=e^m`$.
   These times can be censoring limits. They only set starts.
3. Require both starts strictly inside their prior bounds for every
   chain. `BayesTools::bt_initial()` sets those two coordinates.
   `BayesTools::bt_sampler_scale()` supplies a width for each free site.
   If a width or a valid start is unavailable, keep the ordinary samplers.
4. `BayesTools::bt_sampler_program()` assigns `FactorSlice` to the block.
   After adaptation the widths and learned basis are fixed. The kernel
   uses learned axes and coordinate sweeps, or random directions if the
   basis is unavailable. Their selection is independent of `x` here.
   For a fixed direction $`d`$, the line is $`x+td`$ inside all
   bounds. Its length Jacobian $`\lVert d\rVert`$ is constant.
5. For log target $`D`$, draw a slice height with log
   $`D(x)-E`$, where $`E`$ is unit exponential. Place zero uniformly
   in a unit interval, divide 31 further steps uniformly between its
   ends, expand while on the slice and intersect with the support.
   A trial in $`(l,r)`$ has density $`1/(r-l)`$. Accept if
   $`D(x+td)-D(x)\ge -E`$, otherwise shrink the rejected side.
6. From the accepted point the same grid and limits have equal
   probability. All crossed internal grid points are on the slice.
   Each rejected point lies outside the segment joining the two states,
   so the reverse move has the same successive brackets. Uniform mass under
   the target curve gives a reversible line step. No separate
   Metropolis correction or change to log shape is involved.

## What must not change

Keep shape on its physical scale. The mean constraint applies only to
the initial intercept and shape. Fixed nonzero slopes remain in the
likelihood. Sampler eligibility must never alter a prior or its support.

## Decisions

None recorded

## Checks

`tests/testthat/test-gamma-block.R`, `tests/testthat/test-cells.R` and `maths/checks/cells.py`.

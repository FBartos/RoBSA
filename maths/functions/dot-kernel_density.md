<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Continuous posterior density within a panel

Smooths the continuous part of [`.quantity_draws()`](dot-quantity_draws.md) or one chain in
[`.diagnostic_panels()`](dot-diagnostic_panels.md).

| | |
| --- | --- |
| Function | `.kernel_density()` in [R/prepare-plot.R](../../R/prepare-plot.R) |
| Refers to | [`.diagnostic_panels()`](dot-diagnostic_panels.md), [`.quantity_draws()`](dot-quantity_draws.md) |
| Referred to by | [`.diagnostic_panels()`](dot-diagnostic_panels.md), [`.quantity_draws()`](dot-quantity_draws.md) |
| Name also occurs in | `.diagnostic_panels()`, `.posterior_panels()` |

## Model and estimand of the continuous density

For a survival parameter with posterior law $`P`$, the continuous
density on its support integrates to the continuous mass $`m`$,
with atoms displayed separately. For chain diagnostics $`m=1`$.
Pooling continuous draws and reflecting only at the two outer bounds
from `.quantity_support()` can put density in gaps between model supports.

## Derivation

**Step 1.** For continuous `values` $`v_i`$, save `mass` as the sum of incoming
weights and divide by it for $`q_i`$. Define

```math
\bar v=\sum q_i v_i,\qquad d^2=\sum q_i(v_i-\bar v)^2,\qquad n_{\rm eff}=1/\sum q_i^2.
```

Substitution in the normal reference rule gives `bw`
$`h=1.06d(\sum q_i^2)^{1/5}`$.

**Step 2.** Start `images` with the original centers. For each outer bound
$`b`$ less than eight bandwidths from the nearest value, add centers
$`2b-v_i`$. With $`I_i`$ the resulting centers for observation
$`i`$, approximate the density between the bounds by

```math
\hat f(x)=\frac{m}{h\sqrt{2\pi}}\sum_i q_i\sum_{u\in I_i}\exp[-(x-u)^2/(2h^2)].
```

**Step 3.** `stats::density()` receives weights divided by `copies`. Multiplying
its output by `copies` and `mass` restores the scale above. Evaluate
on 1024 points over the expanded window from `BayesTools::bt_distribution_range()`
for these values, normalized weights and support, clipped to support.

## What must not change

Keep the mass outside the bandwidth calculation. Reflection and a
finite plotting window approximate the target integral.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R`, `tests/testthat/test-maths-s1.R`
and `tests/testthat/test-maths-s1-grid.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior law of a displayed linear combination

Supplies optional prior overlays for `.posterior_panels()`.

| | |
| --- | --- |
| Function | `.prior_layers()` in [R/prepare-plot.R](../../R/prepare-plot.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.posterior_panels()` |

## Model and estimand of the panel prior

For a panel displaying $`V=c^\top b`$ in AFT models $`A`$, let
$`\Pi_i`$ be the coefficient prior and $`p_i`$ the effective model
prior. The displayed probability of a set $`B`$ is

```math
\sum_{i\in A} r_i\Pi_i(c^\top b\in B),\qquad r_i=p_i/\sum_{j\in A}p_j.
```

## Derivation

**Step 1.** `mass` holds $`r_i`$ for displayed `models`. The nonzero entries
of $`c`$ are `weights`. For fixed coordinates compute `location`
by the dot product, taking absent coefficients as zero. Combine
coincident atoms with `.point_masses()`.

**Step 2.** For continuous components, `.sum_range()` bounds the linear form
on coordinate intervals $`[l_j,u_j]`$ by

```math
[\sum_j\min(c_j l_j,c_j u_j),\ \sum_j\max(c_j l_j,c_j u_j)].
```

`.quantity_support()` takes outer limits across models. Build `grid`
from the posterior window and projected `BayesTools::bt_law_range()`
limits, clipped to those bounds.

**Step 3.** Group identical `laws`. Give `BayesTools::bt_linear_density()` the
corresponding model, named weights and grid for the density of
$`c^\top b`$. Sum densities multiplied by group mass into `y`.
For a single unit coefficient retain poles from `BayesTools::bt_law_info()`.

## What must not change

Use prior probabilities within the displayed set. The continuous curve
and the spikes share one total mass.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R`.

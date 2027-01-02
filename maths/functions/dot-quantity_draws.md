<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior coordinates and atoms for a survival plot

Selects joint rows for `.posterior_panels()` and [`.model_panels()`](dot-model_panels.md).

| | |
| --- | --- |
| Function | `.quantity_draws()` in [R/prepare-plot.R](../../R/prepare-plot.R) |
| Refers to | [`.coefficient_map()`](dot-coefficient_map.md), [`.kernel_density()`](dot-kernel_density.md), [`.model_panels()`](dot-model_panels.md), [`.term_estimates()`](dot-term_estimates.md) |
| Referred to by | [`.kernel_density()`](dot-kernel_density.md), [`.model_panels()`](dot-model_panels.md), [`.term_estimates()`](dot-term_estimates.md), [`summary.RoBSA()`](summary.RoBSA.md) |
| Name also occurs in | `.family_estimates()`, `.model_panels()`, `.posterior_panels()`, `.term_estimates()` |

## Model and estimand of the plotted contribution

For coefficients $`b`$ of a fitted AFT term, a displayed value is
$`v=c^\top b`$ under the ensemble or its term alternative. The vector
$`c`$ picks a coordinate or a level contribution from [`.term_estimates()`](dot-term_estimates.md).
An intercept or auxiliary uses its own family population. A displayed
point mass occurs when every contributing coordinate is fixed in that row.

## Derivation

**Step 1.** [`.coefficient_map()`](dot-coefficient_map.md) supplies `basis` with rows $`c^\top`$. Omit exponential rows for `aux`.
With `sources` keep the models in which one of these terms has its alternative.

**Step 2.** Multiply joint draws by the transpose of `basis`. From
`BayesTools::bt_sample_masks()`, `free` marks non-atomic coordinates.
An `atom` is present exactly when

```math
\sum_j 1[c_j\ne0]\,1[b_j\ \mathrm{free}]=0.
```

**Step 3.** `.panel_rows()` groups rows by family when required. For each panel,
`.normalize()` converts log weights $`\ell_i`$ to
$`q_i=e^{\ell_i-m}/\sum_j e^{\ell_j-m}`$ with $`m=\max_j\ell_j`$.
`.posterior_panels()` sends continuous values to [`.kernel_density()`](dot-kernel_density.md)
and `.point_masses()` sums $`q_i`$ at each distinct fixed value.

## What must not change

Use the atom mask even if sampled values repeat. A zero coefficient
in the basis makes its coordinate irrelevant to atom membership.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-event-targets.R`.

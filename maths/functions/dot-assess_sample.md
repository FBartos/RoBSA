<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Final diagnostics and evidence from retained draws

Assesses a sampled component on first fit or after a change of limits.

| | |
| --- | --- |
| Function | `.assess_sample()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.check_improper()`](dot-check_improper.md) |
| Referred to by | [`.fit_component()`](dot-fit_component.md) |
| Name also occurs in | `.fit_component()`, `update.RoBSA()` |

## Model and estimand of the evidence estimate

For a fitted component with prior measure $`P`$ and observed likelihood
$`L`$, estimate $`\log Z=\log\int L(y\mid\theta)\,dP(\theta)`$.
Improper prior constants must be common across compared models as in
[`.check_improper()`](dot-check_improper.md).

## Derivation

**Step 1.** Apply final `convergence_checks`. A violation warns. With
`remove_failed` it returns a failed record retaining the sample.

**Step 2.** Reuse an existing `evidence` estimate for these draws. Otherwise
`BayesTools::bt_bridge()` combines the observed likelihood and prior.
For joint kernel $`q`$, normalized reference $`g`$ and bridge
function $`h`$ on common coordinates, both expectations integrate
the same product up to normalization, so

```math
Z=\frac{E_g[h q]}{E_{q/Z}[h g]}.
```

**Step 3.** Return a failure on a bridge error or lack of convergence. Preserve
exploration warnings with the estimate when the bridge converged.

## What must not change

Changing a diagnostic limit cannot change the prior or the retained draws.
Distinguish a missing estimate from an estimated small marginal likelihood.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R` and `tests/testthat/test-ensemble.R`.

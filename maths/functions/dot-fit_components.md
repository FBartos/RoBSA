<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Placement of fitted components in an ensemble

Coordinates evaluation of [`.fit_component()`](dot-fit_component.md) for the requested indices.

| | |
| --- | --- |
| Function | `.fit_components()` in [R/fit.R](../../R/fit.R) |
| Refers to | [`.fit_component()`](dot-fit_component.md) |
| Referred to by | none |
| Name also occurs in | `RoBSA()`, `update.RoBSA()` |

## Model and estimand of the ordering of component results

Each requested grid index identifies one fixed statistical target,
component seed when specified, and retry count. Its result belongs at
the same position in the returned list regardless of execution order.

## Derivation

1. Separate positive-weight sampled models from fixed and excluded ones.
   With several workers, order sampled jobs by decreasing free dimension.
2. Attach the original index and retry count to each job. Undo `priority`
   with `inv_order` before assembling records and reporting warnings.
   A single sampled model can instead use the worker budget for its chains.

## What must not change

Keep seeds, diagnostics and evidence attached to their own grid rows.
The scheduling order must never determine model probabilities.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R`.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Weibull power sums at a common shape

Provides a deterministic parent of [`Cells::logDensity()`](Cells__logDensity.md) for [`.cell_likelihood()`](dot-cell_likelihood.md).

| | |
| --- | --- |
| Function | `PowerSum::evaluate()` in [src/RoBSA.cc](../../src/RoBSA.cc) |
| Refers to | [`.cell_likelihood()`](dot-cell_likelihood.md), [`Cells::logDensity()`](Cells__logDensity.md) |
| Referred to by | [`.cell_likelihood()`](dot-cell_likelihood.md), [`Cells::logDensity()`](Cells__logDensity.md) |
| Name also occurs in | `predict.RoBSA()`, `src/RoBSA.cc` |

## Model and estimand of the cached cumulative hazard

Conditional on shape `p[0]` $`a>0`$, a cell with common log scale
$`\eta`$ contributes a cumulative hazard
$`H=\sum_i(t_i e^{-\eta})^a`$ from positive events and right censors.
Cache its part independent of the predictor.

## Derivation

**Step 1.** Let $`h=\max_i\log t_i`$ in the cell. The shifts `p[1]` are
$`u_i=\log t_i-h`$. Factor the common term to obtain

```math
H=e^{a(h-\eta)}\sum_i e^{a u_i}.
```

**Step 2.** For the one-based group `id` in `p[2]` add each exponential to
`out[id-1]` and take its logarithm. Each group has a term equal to one.
`p[3]` sets the output length. Slots for ungrouped rows are unused.

**Step 3.** A change of shape recomputes the sum. A change of predictor only
requires adding $`a(h-\eta)`$ before exponentiating.

## What must not change

Count ties with their multiplicity. A right censor contributes hazard
even when the cell has no events. Use group indices in the packed order.

## Decisions

None recorded

## Checks

`maths/checks/cells.py` and `tests/testthat/test-cells.R`.

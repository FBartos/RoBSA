<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Improper priors in a comparison of survival models

Refuses ensembles whose model odds depend on an arbitrary constant.

| | |
| --- | --- |
| Function | `.check_improper()` in [R/models.R](../../R/models.R) |
| Refers to | [`.bind_ensemble()`](dot-bind_ensemble.md) |
| Referred to by | [`.assess_sample()`](dot-assess_sample.md), [`.bind_ensemble()`](dot-bind_ensemble.md), [`.plan()`](dot-plan.md), [`.term_plan()`](dot-term_plan.md) |
| Name also occurs in | `RoBSA()`, `update.RoBSA()` |

## Model and estimand of comparable models

An improper prior of a parameter is $`c_j k_j(\theta)`$ with a
known kernel $`k_j`$, such as 1 for `prior("flat", list())`, and an arbitrary
constant $`c_j>0`$. The index $`j`$ stands for the parameter together
with its kernel. For model $`i`$ with the improper priors $`J_i`$, the
marginal likelihood is

```math
Z_i=Z_i^k\prod_{j\in J_i}c_j,
```

where $`Z_i^k`$ uses the kernels and is finite when the posterior is
proper. The model odds in [`.bind_ensemble()`](dot-bind_ensemble.md)
exist only if the constants cancel for all models with prior mass.

## Derivation

1. $`Z_i/Z_k`$ is free of the constants for all their values exactly
   when $`J_i=J_k`$. With $`ax`$ instead of $`x`$ and the kernel 1
   for the new coefficient, $`Z_i^k`$ is divided by $`|a|`$, so
   unmatched flat priors also make the odds depend on the units.
2. Models share the design columns of a term and its coding, and an
   intercept that shifts log time in every family. These parameters are
   the same in all models. The auxiliary is a different parameter in each
   family, so its label includes the family.
3. Compare the labels and kernel names in `component_priors` among the
   models with positive prior weight. One such model needs no comparison.

## What must not change

Check the declared priors before fitting. The bridge estimates use
$`c_j=1`$ and carry no sign of the arbitrary constant.

## Decisions

None recorded

## Checks

`tests/testthat/test-improper-priors.R`.

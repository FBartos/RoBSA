<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint draws under one conditioning event

Supplies posterior rows for summaries and plots.

| | |
| --- | --- |
| Function | `survival_samples()` in [R/ensemble.R](../../R/ensemble.R) |
| Refers to | [`.bind_ensemble()`](dot-bind_ensemble.md), [`.term_estimates()`](dot-term_estimates.md) |
| Referred to by | [`.predict_population()`](dot-predict_population.md), [`.quantity_draws()`](dot-quantity_draws.md) |
| Name also occurs in | `.quantity_draws()` |

## Model and estimand of the selected population

For AFT models with posterior mass $`w_i`$ and $`n_i`$ retained rows,
let $`A`$ select the whole ensemble, a family or a term inclusion event.
A compulsory term present in every active model leaves all masses unchanged.
The conditional mass of occurrence $`j`$ from model $`i`$ is

```math
q_{ij}=\frac{1[i\in A]w_i}{n_i\sum_{k\in A}w_k}.
```

## Derivation

1. [`.bind_ensemble()`](dot-bind_ensemble.md) provides the joint population. Pass it and `event`
   to `BayesTools::bt_samples()` to restrict and renormalize the rows.
   A zero-mass event precludes sampling and pooled prediction.
   [`.term_estimates()`](dot-term_estimates.md) skips such terms in conditional summaries.
2. With `n` and optional `seed`, sample whole occurrences with replacement
   according to $`q_{ij}`$. Each selected occurrence then has mass $`1/n`$.

## What must not change

Keep each draw's parameters together and preserve the event identity.
Index the fitted table through `x$rows` using the returned model index.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R`.

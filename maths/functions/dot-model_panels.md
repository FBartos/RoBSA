<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Model and average intervals for a displayed contribution

Constructs interval data for `prepare_survival_plot()`.

| | |
| --- | --- |
| Function | `.model_panels()` in [R/prepare-plot.R](../../R/prepare-plot.R) |
| Refers to | [`.estimate_table()`](dot-estimate_table.md), [`.quantity_draws()`](dot-quantity_draws.md) |
| Referred to by | [`.quantity_draws()`](dot-quantity_draws.md) |
| Name also occurs in | `prepare_survival_plot()` |

## Model and estimand of the model comparison plot

For each linear AFT quantity in [`.quantity_draws()`](dot-quantity_draws.md), show its posterior
mean and central interval within each displayed model and in their mixture.
Conditional on the panel set $`A`$, model probability is

```math
P(i\mid y,A)=\frac{p_i Z_i}{\sum_{k\in A}p_k Z_k},\quad i\in A,
```

with effective prior $`p_i`$ and evidence $`Z_i`$.

## Derivation

1. Pass each model's rows, then all panel rows, to [`.estimate_table()`](dot-estimate_table.md)
   with log weights and quantile probabilities 0.025 and 0.975.
2. Normalize log prior plus `logml` over `models` for `probability`.
   Sorting by Bayes factor against a fixed reference uses `logml`
   since $`\log B_{ir}=\log Z_i-\log Z_r`$.

## What must not change

Compute mixture quantiles from all selected occurrences. Keep the
mixture row last, with total probability one.

## Decisions

None recorded

## Checks

`tests/testthat/test-event-targets.R` and `tests/testthat/test-ensemble.R`.

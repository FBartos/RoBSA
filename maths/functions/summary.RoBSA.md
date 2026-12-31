<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Family, model and ensemble summaries

Combines the parameter estimates and model comparisons of a survival fit.

| | |
| --- | --- |
| Function | `summary.RoBSA()` in [R/summary.R](../../R/summary.R) |
| Refers to | [`.estimate_table()`](dot-estimate_table.md), [`.inference()`](dot-inference.md), [`.term_estimates()`](dot-term_estimates.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the reported posterior populations

In the AFT mixture, terms share the fitted scale in [`.term_estimates()`](dot-term_estimates.md).
For each family $`d`$, summarize its log scale and, where defined,
auxiliary under $`P(\theta\mid y,D=d)`$. Individual estimates use
$`P(\theta\mid y,M=i)`$ for one model at a time. Report comparisons
of families and tested alternatives using [`.inference()`](dot-inference.md).

## Derivation

1. `.family_estimates()` requests `mu_intercept` and any `aux` from
   `BayesTools::bt_samples()` under the family event. Thus each model
   receives $`w_i/\sum_{k:D_k=d}w_k`$ within its family.
2. `.model_estimates()` takes the model's fitted coordinates, with
   one exact row or equal log weights for its chain rows. Both paths
   use [`.estimate_table()`](dot-estimate_table.md). Compact records supply stored default tables.
   `transform_factors` affects ensemble term summaries only. Not stated
   whether it should also apply to individual models.
3. For `BF01`, negate the log Bayes factor. Unless `logBF` is set,
   exponentiate the result. The event probabilities keep their orientation.
4. For `exp`, `.add_exp_columns()` maps each reported mean, median
   and interval endpoint $`v`$ to $`e^v`$. Auxiliary rows receive
   missing values in these columns.

Separately, `check_RoBSA()` counts every `failed` status as a convergence
failure, even when the recorded stage is likelihood, sampling or evidence.

## What must not change

The exponential family contributes no auxiliary estimate.
Exponentiating a posterior mean gives $`\exp(E[b\mid y])`$,
which generally differs from $`E[\exp b\mid y]`$.

## Decisions

None recorded

## Checks

`tests/testthat/test-event-targets.R`, `tests/testthat/test-compatibility.R`
and `tests/testthat/test-maths-s1.R`.

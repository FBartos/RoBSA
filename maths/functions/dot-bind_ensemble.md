<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior model mass and the joint survival population

Combines component records for `RoBSA()` and updates.

| | |
| --- | --- |
| Function | `.bind_ensemble()` in [R/ensemble.R](../../R/ensemble.R) |
| Refers to | [`.check_improper()`](dot-check_improper.md), [`.inference()`](dot-inference.md), [`.score()`](dot-score.md) |
| Referred to by | [`.check_improper()`](dot-check_improper.md), [`.events()`](dot-events.md), [`.fit_component()`](dot-fit_component.md), [`.inference()`](dot-inference.md), [`.term_plan()`](dot-term_plan.md), [`survival_samples()`](survival_samples.md) |
| Name also occurs in | `RoBSA()`, `update.RoBSA()` |

## Model and estimand of the model average

For model $`i`$, let $`\Pi_i`$ be the joint prior on
coefficients and auxiliary and $`L_i`$ the likelihood from [`.score()`](dot-score.md).
Given effective model probabilities $`p_i`$, the posterior law is

```math
Z_i=\int L_i(\theta)\,d\Pi_i(\theta),\qquad w_i=\frac{p_i Z_i}{\sum_k p_k Z_k},\qquad P(i,d\theta\mid y)=w_i\,\frac{L_i(\theta)}{Z_i}d\Pi_i(\theta).
```

The integral collapses to a likelihood for fixed parameters. Otherwise
the component supplies an estimate of log evidence and its Monte Carlo error.
Improper priors in $`\Pi_i`$ are defined up to constants shared by all models.
[`.check_improper()`](dot-check_improper.md) refuses models with unmatched improper priors, whose
arbitrary constants would leave model odds and Bayes factors unidentified.

## Derivation

1. The initial weights multiply the family weight by each selected term
   weight, including compulsory terms. Reweighting supplies whole-model
   weights. Keep the normalized `prior_prob`. If removal is requested,
   zero failed weights and renormalize the remainder for `effective_prior`.
   Zero-prior models are excluded. A remaining failure or no active model
   prevents formation of the population.
2. Send `logml`, `prior` and statuses to `BayesTools::bt_model_weights()`
   for `post_prob` and use [`.inference()`](dot-inference.md) for event comparisons.
3. `.source()` gives `BayesTools::bt_draws()` one exact row or the
   sampled chains with their iteration metadata. Align columns on the
   union design. Absent predictors are fixed at zero. Exponential `aux`
   is undefined. Retain the atom and defined masks and repeat each
   model's events for every row.
4. Send these `blocks` and $`\log p_i+\log Z_i`$ for active `rows`
   to `BayesTools::bt_ensemble()`. Each of $`n_i`$ rows in model
   $`i`$ carries mass $`w_i/n_i`$. Compact storage computes the
   same default summaries before releasing the population.

## What must not change

A longer chain cannot raise a model's mass. Preserve failure states,
original priors, aligned rows and the distinction between absent
coefficients and an undefined auxiliary.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-maths.R`.

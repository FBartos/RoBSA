# RoBSA

RoBSA estimates accelerated failure time models and compares predictors and
survival families using posterior probabilities and inclusion Bayes factors.
This development version requires JAGS 5, rjags 5-5 and the matching
[BayesTools rewrite](https://github.com/FBartos/BayesTools/pull/193).
Install BayesTools first. Refit analyses from earlier versions.

## Example

```r
library(RoBSA)
d <- data.frame(
  time = c(.5, 1, .2, .8, .1, .1, .8, .4, .2, .8),
  event = c(0, 1, 1, 0, 0, 1, 0, 0, 1, 1),
  group = rep(c("control", "treated"), 5)
)
check_setup(Surv(time, event) ~ group, d)
fit <- RoBSA(Surv(time, event) ~ group, d,
             distributions = c("exp-aft", "weibull-aft"), seed = 42)
summary(fit, conditional = TRUE)
summary(fit, type = "diagnostics")
predict(fit, time = c(.5, 1), predictor = "group")

panel <- plot_survival(fit, predictor = "group", plot_type = "data")
draw_survival_plot(panel)
# Other panels combine with it through BayesTools::combine_plots().
```

The exponential, Weibull, log-normal, log-logistic and gamma families
support exact, right-censored, left-censored and interval-censored times.
A positive slope increases the log time scale. Set `rescale_data = TRUE`
for priors of continuous predictors per sample SD. `summary()` reports
coefficients in the units of the data unless `standardized_coefficients = TRUE`.
Factors use treatment coding by default. Choose a contrast explicitly for custom factor laws.

Each predictor's alternative and null are separate hypotheses. With
`test_predictors = FALSE` the analysis estimates all supplied slopes.
Use `priors = list(group = list(null = ..., alt = ...))` to replace
the default zero spike and standard normal. A nonzero point null remains a
null in the inclusion calculation. Intercepts and auxiliary parameters
are reported within family.

## Sampling and diagnostics

`summary(fit, type = "models")` reports model status, log evidence, Monte
Carlo uncertainty, prior mass and posterior probability. All-fixed models
use exact likelihood evaluation. A zero-weight component is excluded.
A fit or evidence error for an active component makes averaging unavailable.
Inspect `check_RoBSA(fit)` and retry using `update(fit)`. Explicitly removing
a component changes the comparison. Convergence warnings require review.

`survival_samples(fit, event = "group")` conditions on the alternative for
that term. The returned BayesTools projection retains the source identity,
model and chain for every occurrence. Keep all columns for joint predictions.
The exponential distribution has no shape parameter. Its auxiliary
coordinate is marked undefined. Undefined survival moments are reported
with their affected mass.

`save = "min"` retains default summary and model tables. Keep the default
`save = "all"` for new predictions, extensions of the ensemble, diagnostic
plots and posterior draws. All plot functions accept `plot_type = "data"`.
Save the result for replay with base graphics or ggplot2 in a fresh session.

## Verification

Run the installed testthat suite for density, interval, evidence,
conditioning, storage and plotting checks. The seven historical survival
analyses are ported to `tests/scenarios/rewrite/families.R` and use the
original data and sampling budgets. The historical cached fits, plots
and tests remain reference records and are excluded from package builds.

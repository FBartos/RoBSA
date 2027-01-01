<!-- Generated from the code by maths-pages.R. -->
# Models, estimands and derivations of RoBSA

Edit the documentation above each definition in the source files.

**Refers to** and **Referred to by** link functions and descriptors named in documentation.
**Name also occurs in** searches by name. It does not identify calls.
It lists R functions whose bodies or defaults contain the symbol or exact string
(also with a `C_` prefix) and native files containing the unqualified word.

## R/calibration.R

| Name | Computes |
| --- | --- |
| [`calibrate_quartiles()`](functions/calibrate_quartiles.md) | Prior centers from a median and an interquartile range |
| [`.flex_parameters()`](functions/dot-flex_parameters.md) | Location and log auxiliary on the fitting or AFT scale |
| [`extract_flexsurv()`](functions/extract_flexsurv.md) | AFT estimates and Wald limits |
| [`calibrate_meta_analytic()`](functions/calibrate_meta_analytic.md) | Historical priors from separate random effects analyses |

## R/core.R

| Name | Computes |
| --- | --- |
| [`.outcomes()`](functions/dot-outcomes.md) | Censoring events for the AFT likelihood |
| [`.factor_choices()`](functions/dot-factor_choices.md) | Factor bases and priors for interaction terms |
| [`.term_plan()`](functions/dot-term_plan.md) | AFT predictor and hypothesis priors |

## R/distribution.R

| Name | Computes |
| --- | --- |
| [`.score()`](functions/dot-score.md) | Observed time likelihood for five accelerated failure time families |
| [`.aft()`](functions/dot-aft.md) | Survival functions, quantiles and moments on the time scale |

## R/ensemble.R

| Name | Computes |
| --- | --- |
| [`.inference()`](functions/dot-inference.md) | Evidence for a predictor alternative or a survival family |
| [`.bind_ensemble()`](functions/dot-bind_ensemble.md) | Posterior model mass and the joint survival population |
| [`survival_samples()`](functions/survival_samples.md) | Joint draws under one conditioning event |

## R/fit.R

| Name | Computes |
| --- | --- |
| [`.chain_diagnostics()`](functions/dot-chain_diagnostics.md) | Monte Carlo diagnostics within a survival component |
| [`.check_diagnostics()`](functions/dot-check_diagnostics.md) | Convergence criteria for a component |
| [`.gamma_block()`](functions/dot-gamma_block.md) | Joint slice update of Gamma shape and regression coefficients |
| [`.sample_component()`](functions/dot-sample_component.md) | Retained posterior chains for a component |
| [`.exact_component()`](functions/dot-exact_component.md) | Evidence of a fully fixed survival model |
| [`.fit_component()`](functions/dot-fit_component.md) | Choice of computation for a survival component |
| [`.assess_sample()`](functions/dot-assess_sample.md) | Final diagnostics and evidence from retained draws |
| [`.fit_components()`](functions/dot-fit_components.md) | Placement of fitted components in an ensemble |

## R/models.R

| Name | Computes |
| --- | --- |
| [`.model_grid()`](functions/dot-model_grid.md) | Prior mass of each survival model |
| [`.priors_for()`](functions/dot-priors_for.md) | Prior laws of one component |
| [`.row_ids()`](functions/dot-row_ids.md) | Exact classes of equal rows |
| [`.cell_likelihood()`](functions/dot-cell_likelihood.md) | An AFT likelihood on repeated design rows |
| [`.model()`](functions/dot-model.md) | Regression declaration for one survival model |
| [`.weights()`](functions/dot-weights.md) | Normalized discrete weights |
| [`.plan()`](functions/dot-plan.md) | Common observations and declarations for an ensemble |
| [`.check_improper()`](functions/dot-check_improper.md) | Improper priors in a comparison of survival models |
| [`.events()`](functions/dot-events.md) | Membership of model-level inclusion events |
| [`.union_design()`](functions/dot-union_design.md) | Common coefficient basis for nested formulas |
| [`.append_plan()`](functions/dot-append_plan.md) | Combining previously fitted and additional models |

## R/predict.R

| Name | Computes |
| --- | --- |
| [`.predict_population()`](functions/dot-predict_population.md) | Posterior predictions for one selected population |
| [`predict.RoBSA()`](functions/predict.RoBSA.md) | Prediction grid and conditioning population |

## R/prepare-plot.R

| Name | Computes |
| --- | --- |
| [`.quantity_draws()`](functions/dot-quantity_draws.md) | Posterior coordinates and atoms for a survival plot |
| [`.kernel_density()`](functions/dot-kernel_density.md) | Continuous posterior density within a panel |
| [`.prior_layers()`](functions/dot-prior_layers.md) | Prior law of a displayed linear combination |
| [`.model_panels()`](functions/dot-model_panels.md) | Model and average intervals for a displayed contribution |
| [`.diagnostic_panels()`](functions/dot-diagnostic_panels.md) | Trace, density and autocorrelation of a retained chain |
| [`.prediction_panel()`](functions/dot-prediction_panel.md) | Pointwise survival, density and hazard bands |

## R/summary.R

| Name | Computes |
| --- | --- |
| [`.estimate_table()`](functions/dot-estimate_table.md) | Moments and quantiles of a weighted posterior column |
| [`.term_estimates()`](functions/dot-term_estimates.md) | Posterior contributions of predictor terms |
| [`summary.RoBSA()`](functions/summary.RoBSA.md) | Family, model and ensemble summaries |

## src/RoBSA.cc

| Name | Computes |
| --- | --- |
| [`contribution()`](functions/contribution.md) | An event or a one-sided censoring limit |
| [`aft_score()`](functions/aft_score.md) | Log likelihood of one observed lifetime |
| [`PowerSum::evaluate()`](functions/PowerSum__evaluate.md) | Weibull power sums at a common shape |
| [`Cells::logDensity()`](functions/Cells__logDensity.md) | Joint observed log likelihood by design cell |
| [`aft_log()`](functions/aft_log.md) | Row scores in the original response order |

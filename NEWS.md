## development version
### changes
- fit accelerated failure time models with the new BayesTools runtime and refit earlier analyses
- handle left and interval censoring as well as right censoring
- share calculations for repeated predictors and jointly sample eligible Gamma models, which can change seeded draws
- use joint weighted posterior draws for estimates and predictions
- prepare survival, model and diagnostic plots for rendering in another session
- draw plots in the shared BayesTools style, with factor terms shown by level
- `summary()` and `predict()` tables use `Mean`, `SD`, `Median` and `CI_` columns, and `as.data.frame()` stacks the summary tables
- tables print Bayes factors with digits that suit their size, and those below one as `1/x`
- report fit and evidence failures separately from excluded and constant models
- priors of factors with orthonormal or meandif contrasts need an `mnormal`, `mt` or `mcauchy` distribution, and others a univariate one
- the prior of a factor's main effect sets the contrast of the factor in all terms, priors of interactions no longer do
- `summary()`, `coef()` and plots show coefficients in the units of the data, `standardized_coefficients = TRUE` gives those of the fit with `rescale_data = TRUE`
- `summary()`, `coef()` and conditional tables show the effect of each factor level, as `g[dif: a]` or `g[b]`, without the reference level, and `coefficient_coding = "raw"` the coefficients of the contrasts
- `coefficient_coding` replaces `transform_factors` in `summary()`

### fixes
- `summary()`, `coef()` and `predict()` work with transformed predictors such as `log(x)`, `poly(x, 2)` and `factor(k)`
- `exp_aft_r()` and the other random survival times drew dependent values if there were more parameters than draws
- `predict()` for a single time or a single row used the wrong draws
- interval-censored observations were matched to the wrong rows of the predictors, results of such analyses change
- `update()` could use the wrong priors and miss the alternative models
- sign and log scale of the gamma intercept in `extract_flexsurv()`, which changes priors calibrated with it

## version 1.2.0
### changes
- fit models directly with rjags and require JAGS 5 or later (seeded draws differ from earlier versions)
- `adapt` and `burnin` are counted at the fit's thinning like `sample`, so fits with `thin` above 1 run `thin` times as many warm-up iterations and their draws can differ from earlier versions

### fixes
- `parallel = TRUE` on machines with fewer cores than chains
- spurious BayesTools version warning with development versions of BayesTools

## version 1.1.0
### changes
- update to BayesTools 0.4.0 (seeded results differ from earlier versions and models fitted with earlier versions need to be refitted)

### fixes
- installation on macOS when the pkg-config of the R toolchain does not search `/usr/local/lib/pkgconfig`

## version 1.0.4
### changes
- update to BayesTools 0.3.0
- add `restarts`, `max_extend`, and `check_indicators` to `set_autofit_control()`
- add `check_indicators` to `set_convergence_checks()`

### fixes
- fix `plot_models()` compatibility with RoBSA fits saved under older BayesTools versions

## version 1.0.3
### fixes
- fixing CRAN compilation issues

## version 1.0.2
### features
- adding meandif contrasts to the `prior_factor()` function 

### changes
- update to BayesTools 0.2.14

## version 1.0.1
### changes
- update to R 4.2 and JAGS 4.3.1
- suppressing start-up message 
- cleaning up imports

## version 1.0.0
This is a release version of the package. Please note that it is incompatible to the previous osf version and it is not possible to exactly reproduce previous output.

<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Historical priors from separate random effects analyses

Pools baseline estimates from historical datasets for `RoBSA()`.

| | |
| --- | --- |
| Function | `calibrate_meta_analytic()` in [R/calibration.R](../../R/calibration.R) |
| Refers to | [`.flex_parameters()`](dot-flex_parameters.md) |
| Referred to by | [`.flex_parameters()`](dot-flex_parameters.md) |
| Name also occurs in | none |

## Model and estimand of the historical predictive prior

Within a family, fit a baseline AFT law to each independent dataset.
For each unconstrained coordinate separately, let $`y_i`$ estimate
a study value $`\theta_i`$ with known working standard error $`s_i`$.

```math
y_i\mid\theta_i\sim N(\theta_i,s_i^2),\qquad \theta_i\mid\mu,\tau\sim N(\mu,\tau^2).
```

The priors on $`\mu,\tau`$ default to Cauchy with scale 100 and
positive half-Cauchy with scale 10, both centered at zero before truncation.
Use the plug-in predictive law with center $`E[\mu\mid y]`$ and variance
$`\mathrm{Var}(\mu\mid y)+E[\tau\mid y]^2`$ on the fitting scale.

## Derivation

**Step 1.** Fit intercept-only models with `flexsurvreg`. [`.flex_parameters()`](dot-flex_parameters.md)
with `aft_sign` false gives log rate for exponential and gamma,
log scale for Weibull and log-logistic, meanlog for log-normal,
and log auxiliary where present.

**Step 2.** Integrating out the study effect adds independent normal variances.
For $`v_i=s_i^2+\tau^2`$ the likelihood is

```math
\prod_i (2\pi v_i)^{-1/2}\exp[-(y_i-\mu)^2/(2v_i)].
```

Pass `y`, `se`, study count `K`, both priors and normal precision
$`1/v_i`$ to `BayesTools::bt_model()` and sample with `BayesTools::bt_fit()`.

**Step 3.** For a new study, hold heterogeneity at its posterior mean. Adding
this residual variance to uncertainty in the pooled mean gives

```math
\mathrm{spread}=\sqrt{\frac{1}{N-1}\sum_{j=1}^N(\mu_j-\bar\mu)^2+\bar\tau^2}.
```

Here `draws` contains $`N`$ draws. Set `location` to $`\bar\mu`$,
negating it only for log rates. Pass these parameters to
`BayesTools::prior()` for a normal intercept or log-normal auxiliary.

## What must not change

Apply `prior_mu` before changing sign. Squaring the mean heterogeneity
omits its posterior variance. This convention differs from integrating
the full predictive mixture.

## Decisions

None recorded

## Checks

`tests/testthat/test-compatibility.R` and `tests/testthat/test-event-targets.R`.

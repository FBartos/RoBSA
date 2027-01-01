<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Regression declaration for one survival model

Combines the chosen priors and observed likelihood.

| | |
| --- | --- |
| Function | `.model()` in [R/models.R](../../R/models.R) |
| Refers to | [`.cell_likelihood()`](dot-cell_likelihood.md), [`.priors_for()`](dot-priors_for.md) |
| Referred to by | [`.plan()`](dot-plan.md), [`.priors_for()`](dot-priors_for.md), [`.sample_component()`](dot-sample_component.md) |
| Name also occurs in | `.plan()` |

## Model and estimand of the component posterior

For grid row `i` with parameters $`\theta=(\beta,a)`$ (omitting
$`a`$ for exponential), the posterior measure is proportional to
$`L(y\mid X,\theta)\,dP_i(\theta)`$.

## Derivation

1. [`.priors_for()`](dot-priors_for.md) selects $`P_i`$ and [`.cell_likelihood()`](dot-cell_likelihood.md) compiles
   the observed data factor $`L`$.
2. `BayesTools::bt_regression()` expands the term laws on the full design.
   Register the RoBSA module for the observation node and its deterministic
   parents.

## What must not change

Reducing the likelihood rows must preserve the design used for prior
expansion, exact scores, evidence and prediction.

## Decisions

None recorded

## Checks

`tests/testthat/test-cells.R` and `tests/testthat/test-ensemble.R`.

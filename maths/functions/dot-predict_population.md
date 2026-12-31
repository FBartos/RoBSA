<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior predictions for one selected population

Evaluates the time or moment columns of [`predict.RoBSA()`](predict.RoBSA.md).

| | |
| --- | --- |
| Function | `.predict_population()` in [R/predict.R](../../R/predict.R) |
| Refers to | [`.aft()`](dot-aft.md), [`.estimate_table()`](dot-estimate_table.md), [`.score()`](dot-score.md), [`predict.RoBSA()`](predict.RoBSA.md), [`survival_samples()`](survival_samples.md) |
| Referred to by | [`.aft()`](dot-aft.md), [`.estimate_table()`](dot-estimate_table.md), [`.prediction_panel()`](dot-prediction_panel.md), [`predict.RoBSA()`](predict.RoBSA.md) |
| Name also occurs in | `predict.RoBSA()` |

## Model and estimand of the predicted survival quantity

Given a design row $`x_r`$ and one model and parameter draw $`j`$,
let $`T_{jr}=\exp(x_r^\top\beta_j)U_j`$, with the unit lifetime law
of [`.score()`](dot-score.md) for that draw's family and auxiliary. Let $`g_{jr}(t)`$
be its survival, density, hazard, mean or SD. The last two omit time.
The target at each row and time is the posterior distribution of this
conditional function under the selected event $`A`$.

```math
P(g_r(t)\le z\mid y,A)\ \simeq\ \sum_j q_j\,1[g_{jr}(t)\le z].
```

With `samples = NULL`, $`q_j`$ are the full conditional weights
of [`survival_samples()`](survival_samples.md). With `samples = n`, resample whole rows with
replacement and give each occurrence weight $`1/n`$.

## Derivation

**Step 1.** Pass the population, `event`, `samples` and `seed` to
`BayesTools::bt_samples()` once. `BayesTools::bt_sample_info()`
supplies log weights and model indices. Map indices through `x$rows`.

**Step 2.** With selected coefficients in `draws` and grid matrix `design`,
`eta` is $`B X^\top`$. Split row indices by family. Evaluate
[`.aft()`](dot-aft.md) at each `eta` with `aux` from the same row, using one
as a placeholder for exponential. Restore occurrence order in `value`.

**Step 3.** For each column, `.predict_one()` computes the unavailable mass

```math
u=\sum_{j:\,g_{jr}(t)\ \mathrm{nonfinite}} \exp(\mathrm{weights}_j).
```

After resampling, `undefined_mass` is the nonfinite fraction in that
sample and can be zero despite positive mass in the full population.
Any nonfinite occurrence leaves all summary statistics unavailable.
Otherwise [`.estimate_table()`](dot-estimate_table.md) gives the weighted mean, SD and quantiles.
Raw `values` keep every occurrence with time varying fastest.

## What must not change

Average the conditional hazards and SDs themselves. The hazard of the
predictive mixture would be $`\sum q_j f_j/\sum q_j S_j`$.
Its variance would include dispersion of conditional means. Neither
operation gives the requested posterior mean of the corresponding function.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-s1.R` and `tests/testthat/test-ensemble.R`.

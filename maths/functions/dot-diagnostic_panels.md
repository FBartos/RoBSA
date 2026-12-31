<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Trace, density and autocorrelation of a retained chain

Prepares diagnostics for `prepare_survival_plot()`.

| | |
| --- | --- |
| Function | `.diagnostic_panels()` in [R/prepare-plot.R](../../R/prepare-plot.R) |
| Refers to | [`.kernel_density()`](dot-kernel_density.md) |
| Referred to by | [`.kernel_density()`](dot-kernel_density.md) |
| Name also occurs in | `prepare_survival_plot()` |

## Model and estimand of the chain diagnostic

For a free fitted AFT coordinate in one chain, display the sequence
$`y_1,\ldots,y_n`$, its density or its serial correlation at lag $`k`$.
Diagnostics ignore `conditional` and use all retained fits selected by
`show_models` (by default all), even for failed or excluded models.
Not stated whether selecting a factor level should diagnose its
linear combination or the underlying coordinates.

## Derivation

**Step 1.** Select the nonzero basis columns, omit point priors and use
`BayesTools::bt_sample_info()` to split the fitted population into
`chains`. Each coordinate is evaluated separately.

**Step 2.** Pair `y` with original iterations for a trace. Use [`.kernel_density()`](dot-kernel_density.md)
with equal weights $`1/n`$ and the coordinate support for a density.

**Step 3.** For autocorrelation, `stats::acf()` divides the centered lag product
by the lag-zero sum, cancelling the common divisor $`n`$.

```math
\hat\rho_k=\frac{\sum_{i=1}^{n-k}(y_i-\bar y)(y_{i+k}-\bar y)}{\sum_{i=1}^n(y_i-\bar y)^2}.
```

## What must not change

Count lags in retained draws. Keep model and chain boundaries and
reject autocorrelation for a constant sequence.

## Decisions

None recorded

## Checks

`tests/testthat/test-ensemble.R` and `tests/testthat/test-compatibility.R`.

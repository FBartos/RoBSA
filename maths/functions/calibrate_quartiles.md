<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior centers from a median and an interquartile range

Constructs family priors for `RoBSA()` using [`.aft()`](dot-aft.md).

| | |
| --- | --- |
| Function | `calibrate_quartiles()` in [R/calibration.R](../../R/calibration.R) |
| Refers to | [`.aft()`](dot-aft.md) |
| Referred to by | [`.aft()`](dot-aft.md) |
| Name also occurs in | none |

## Model and estimand of quartile calibration

For a baseline lifetime $`T=e^\alpha U_a`$, write $`q_p(a)`$ for
the unit-scale quantile. Choose centers $`(\alpha_*,a_*)`$ at which
the conditional distribution has median $`M`$ and IQR $`D`$.
Exponential uses only $`M`$. The intercept prior is
$`N(\alpha_*,s_1^2)`$. The auxiliary prior is log-normal with
arithmetic mean $`a_*`$ and original-scale SD $`s_2`$.

## Derivation

**Step 1.** All quantiles share the multiplier $`e^\alpha`$. Cancel it in
the ratio of IQR to median. With `z` equal to log auxiliary and
`q` the three unit quartiles, `target` is zero at

```math
\log(q_{.75}-q_{.25})-\log q_{.5}-\log D+\log M=0.
```

**Step 2.** Exponentiate the root within log `search_bounds2` to obtain `shape`.
Set `location` to $`\log M-\log q_{.5}`$ and check `search_bounds1`.
For exponential the unit median is $`\log 2`$.

**Step 3.** If $`\log A\sim N(m,v)`$, then $`E[A]=e^{m+v/2}`$ and
$`\mathrm{Var}(A)=E[A]^2(e^v-1)`$. Solving both equations gives

```math
v=\log[1+(s_2/a_*)^2],\qquad m=\log a_*-v/2.
```

Pass `location` and $`s_1`$ or $`m`$ and $`\sqrt v`$ to `BayesTools::prior()`.

## What must not change

Match the median and IQR at the prior centers, or only the median for
exponential. The outer quartiles are not separate targets. Integrating
over the priors would give a different lifetime distribution.

## Decisions

None recorded

## Checks

`maths/checks/aft.wl`, `tests/testthat/test-maths-s1.R` and `tests/testthat/test-survival.R`.

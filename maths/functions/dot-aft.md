<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Survival functions, quantiles and moments on the time scale

Evaluates the family functions used by the public AFT wrappers,
[`calibrate_quartiles()`](calibrate_quartiles.md) and [`.predict_population()`](dot-predict_population.md).

| | |
| --- | --- |
| Function | `.aft()` in [R/distribution.R](../../R/distribution.R) |
| Refers to | [`.predict_population()`](dot-predict_population.md), [`.score()`](dot-score.md), [`calibrate_quartiles()`](calibrate_quartiles.md) |
| Referred to by | [`.predict_population()`](dot-predict_population.md), [`.score()`](dot-score.md), [`calibrate_quartiles()`](calibrate_quartiles.md) |
| Name also occurs in | `.predict_population()`, `calibrate_quartiles()`, `exp_aft_density()`, `exp_aft_hazard()`, `exp_aft_log_density()`, `exp_aft_log_hazard()`, `exp_aft_log_survival()`, `exp_aft_mean()`, `exp_aft_p()`, `exp_aft_q()`, `exp_aft_r()`, `exp_aft_sd()`, `exp_aft_survival()`, `gamma_aft_density()`, `gamma_aft_hazard()`, `gamma_aft_log_density()`, `gamma_aft_log_hazard()`, `gamma_aft_log_survival()`, `gamma_aft_mean()`, `gamma_aft_p()`, `gamma_aft_q()`, `gamma_aft_r()`, `gamma_aft_sd()`, `gamma_aft_survival()`, `llogis_aft_density()`, `llogis_aft_hazard()`, `llogis_aft_log_density()`, `llogis_aft_log_hazard()`, `llogis_aft_log_survival()`, `llogis_aft_mean()`, `llogis_aft_p()`, `llogis_aft_q()`, `llogis_aft_r()`, `llogis_aft_sd()`, `llogis_aft_survival()`, `lnorm_aft_density()`, `lnorm_aft_hazard()`, `lnorm_aft_log_density()`, `lnorm_aft_log_hazard()`, `lnorm_aft_log_survival()`, `lnorm_aft_mean()`, `lnorm_aft_p()`, `lnorm_aft_q()`, `lnorm_aft_r()`, `lnorm_aft_sd()`, `lnorm_aft_survival()`, `weibull_aft_density()`, `weibull_aft_hazard()`, `weibull_aft_log_density()`, `weibull_aft_log_hazard()`, `weibull_aft_log_survival()`, `weibull_aft_mean()`, `weibull_aft_p()`, `weibull_aft_q()`, `weibull_aft_r()`, `weibull_aft_sd()`, `weibull_aft_survival()` |

## Model and estimand of conditional lifetime summaries

For $`T=sU`$ at fixed predictor $`\eta=\log s`$ and auxiliary $`a`$,
use the family laws in [`.score()`](dot-score.md). The targets are the density, survival,
hazard, their natural logs, the CDF, its inverse $`Q(p)`$, a draw from
that CDF, and the mean and SD of $`T`$. Write $`M_k=E[U^k]`$.

```math
Q(p)=s F_U^{-1}(p),\qquad E[T]=sM_1,\qquad \mathrm{SD}(T)=s\sqrt{M_2-M_1^2}.
```

## Derivation

**Step 1.** [`.score()`](dot-score.md) gives log density, log survival or log CDF by status.
`value` for log hazard is their log density minus log survival,
or $`\log a-\eta+(a-1)\log(t/s)`$ for Weibull, with $`-\eta`$
for unit shape and exponential. At infinity the gamma hazard tends
to $`1/s`$ by differentiating numerator and denominator of $`f/S`$.
Log-logistic tends to zero as $`a/t`$, and the normal tail ratio
gives log-normal hazard asymptotic to $`\log(t/s)/(a^2t)`$.

**Step 2.** `type` equal to `q` inverts the CDF at `t`. Unit quantiles are
$`[-\log(1-p)]^{1/a}`$ for Weibull (including unit shape),
$`\exp[a\Phi^{-1}(p)]`$ for log-normal, $`\exp[\mathrm{logit}(p)/a]`$
for log-logistic and the unit-scale gamma quantile for gamma.
For `r`, generate $`n`$ independent uniforms since for uniform
$`V`$, $`P(Q(V)\le t)=P(V\le F(t))=F(t)`$.
Longer parameter vectors can recycle these uniforms in the quantile
calculation and return more than $`n`$ draws with shared randomness.

**Step 3.** Integrating against the unit exponential density of $`U^a`$ gives
$`M_k=\Gamma(1+k/a)`$ for Weibull. For exponential both mean
and SD are $`s`$. For gamma, multiplying the unit density by
$`u^k`$ gives $`M_k=\Gamma(a+k)/\Gamma(a)`$, hence mean
$`sa`$ and SD $`s\sqrt a`$.

**Step 4.** Completing the square for normal log time gives $`M_k=e^{k^2a^2/2}`$.
For this family and Weibull, with `m` equal to the mean, the SD is

```math
m\sqrt{\mathrm{expm1}(\log M_2-2\log M_1)}.
```

**Step 5.** For log-logistic substitute $`v=u^a`$. The beta integral and
gamma reflection formula give, for $`0<k<a`$,

```math
M_k=\int_0^\infty \frac{v^{k/a}}{(1+v)^2}\,dv=\Gamma(1+k/a)\Gamma(1-k/a)=\frac{k\pi/a}{\sin(k\pi/a)}.
```

Here `m` is $`\pi/a`$, `z` is $`M_1`$ and `v` holds the unit SD.
The integral diverges for $`k\ge a`$.

## What must not change

Return `NA` for log-logistic mean at $`a\le1`$ and SD at $`a\le2`$.
Retain the limiting hazards where both density and survival vanish.

## Decisions

None recorded

## Checks

`maths/checks/aft.wl`, `tests/testthat/test-maths-s1.R` and `tests/testthat/test-survival.R`.

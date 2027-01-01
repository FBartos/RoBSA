<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed time likelihood for five accelerated failure time families

Scores one row for [`.aft()`](dot-aft.md) and exact components. The same likelihood
enters the sampling and evidence calculations through [`.cell_likelihood()`](dot-cell_likelihood.md).

| | |
| --- | --- |
| Function | `.score()` in [R/distribution.R](../../R/distribution.R) |
| Refers to | [`.aft()`](dot-aft.md), [`.cell_likelihood()`](dot-cell_likelihood.md), [`.outcomes()`](dot-outcomes.md), [`aft_score()`](aft_score.md), [`contribution()`](contribution.md) |
| Referred to by | [`.aft()`](dot-aft.md), [`.bind_ensemble()`](dot-bind_ensemble.md), [`.cell_likelihood()`](dot-cell_likelihood.md), [`.exact_component()`](dot-exact_component.md), [`.flex_parameters()`](dot-flex_parameters.md), [`.outcomes()`](dot-outcomes.md), [`.predict_population()`](dot-predict_population.md), [`.term_plan()`](dot-term_plan.md), [`aft_log()`](aft_log.md), [`contribution()`](contribution.md) |
| Name also occurs in | `.aft()`, `.exact_component()` |

## Model and estimand of the censored time score

Given a family and coefficients, independent lifetimes have
$`T=sU`$, with $`s=\exp(\eta)`$, $`\eta=x^\top\beta`$ and positive
unit-scale lifetime $`U`$. Write $`S(t)=P(T>t)`$, $`F=1-S`$,
$`f=-S'`$ and $`h=f/S`$. With noninformative censoring, the log
likelihood contribution is the log of the following observed quantity,
in the order of the `status` codes from [`.outcomes()`](dot-outcomes.md).

```math
L_0=S(t),\quad L_1=f(t),\quad L_2=F(t),\quad L_3=P(t<T\le b)=F(b)-F(t).
```

Here $`b`$ is `end`. Only an exact event contributes a density.

## Derivation

**Step 1.** For positive `t`, set $`u=t/s`$, $`z=\log u`$ and write $`a`$ for `aux`.
If $`g`$ is the density of $`\log U`$, change variables using

```math
f(t)=g(z)\left|\frac{dz}{dt}\right|=g(z)/t=f_U(u)/s.
```

Thus [`contribution()`](contribution.md) subtracts `lt` (log time) from the log density of
log time. Its arguments come through `C_aft_log` in family order.

**Step 2.** Weibull has $`U^a`$ unit exponential. Exponential fixes $`a=1`$.
With $`v=az`$ the cumulative hazard is $`\exp(v)`$. Differentiating gives

```math
S=e^{-u^a},\qquad f=\frac{a u^a}{t}e^{-u^a},\qquad h=\frac{a}{s}u^{a-1}.
```

**Step 3.** Log-normal has $`\log U\sim N(0,a^2)`$. With standard normal CDF $`\Phi`$,

```math
S=\Phi(-z/a),\qquad f=\frac{e^{-z^2/(2a^2)}}{ta\sqrt{2\pi}},\qquad h=\frac{f}{\Phi(-z/a)}.
```

**Step 4.** Log-logistic has logistic log time with location zero at unit scale
and scale $`1/a`$. Differentiating the logistic CDF at $`az`$ gives

```math
S=\frac{1}{1+u^a},\qquad f=\frac{a u^a}{t(1+u^a)^2},\qquad h=\frac{a u^a}{t(1+u^a)}.
```

**Step 5.** Gamma has $`U`$ of shape $`a`$ and rate one. Integrating its
density from $`u`$ upward gives the upper incomplete gamma ratio.

```math
S=\frac{\Gamma(a,u)}{\Gamma(a)},\qquad f=\frac{u^a e^{-u}}{t\Gamma(a)},\qquad h=\frac{u^a e^{-u}}{t\Gamma(a,u)}.
```

When $`e^z`$ underflows, the code uses $`az-\log\Gamma(a+1)`$
for $`\log F`$ but returns zero for $`\log S`$, which can be
inaccurate for small shapes.

**Step 6.** For intervals [`aft_score()`](aft_score.md) takes $`(A,B)=(F(b),F(t))`$ when
$`F(b)\le 1/2`$, else $`(S(t),S(b))`$. For $`A>B`$,

```math
\log L_3=\log A+\log[-\mathrm{expm1}(\log B-\log A)].
```

**Step 7.** At zero, survival is one. The log-normal density tends to zero.
For the other families the density tends to infinity, $`1/s`$
or zero as shape is below, equal to or above one. At infinity
`value` is zero for log CDF and negative infinity for log survival
and log density.

## What must not change

Keep the time Jacobian, normalization constants, family codes, row order
and paired endpoints. The gamma scale is $`s`$, so the rate is $`1/s`$.

## Decisions

None recorded

## Checks

`maths/checks/aft.wl`, `tests/testthat/test-maths.R` and `tests/testthat/test-survival.R`.

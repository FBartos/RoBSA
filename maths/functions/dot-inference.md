<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence for a predictor alternative or a survival family

Supplies event probabilities and log Bayes factors to [`.bind_ensemble()`](dot-bind_ensemble.md).

| | |
| --- | --- |
| Function | `.inference()` in [R/ensemble.R](../../R/ensemble.R) |
| Refers to | [`.bind_ensemble()`](dot-bind_ensemble.md), [`.events()`](dot-events.md) |
| Referred to by | [`.bind_ensemble()`](dot-bind_ensemble.md), [`summary.RoBSA()`](summary.RoBSA.md) |
| Name also occurs in | `.bind_ensemble()` |

## Model and estimand of the inclusion Bayes factor

Let $`p_i`$ be effective prior mass on AFT model $`i`$ and
$`Z_i`$ its marginal likelihood for the same censored observations.
An event $`A`$ selects one family or the models flagged in
`grid$included` for a term, including compulsory appearances.
The term complement combines explicit nulls and models omitting the term.

```math
B_{10}=\frac{P(A\mid y)}{P(A^c\mid y)}\frac{P(A^c)}{P(A)}.
```

## Derivation

**Step 1.** [`.events()`](dot-events.md) supplies membership. Split positive-prior models into
`on` and `off`. Sum `prior` on each side for its prior probability.

**Step 2.** Bayes' rule cancels the normalizer of the posterior model masses.
With `weighted` equal to $`b_i=\log p_i+\log Z_i`$,

```math
\mathrm{log\_odds}=\log\sum_{i\in A} e^{b_i}-\log\sum_{i\in A^c}e^{b_i}.
```

`logsum` subtracts the maximum before exponentiation and adds it back
after taking logs. `post` is the inverse logit of these log odds.

**Step 3.** Subtract the log prior odds to obtain `bf`. If either side is empty,
the event probability stays at its prior value and the ratio is undefined.

**Step 4.** The report treats any label starting with `family:` as a distribution,
so it mislabels an interaction such as `family:x` as distribution `x`.

## What must not change

Use declared hypotheses even for nonzero nulls. Sum both sides directly
so rounding a displayed probability to one does not erase the other side.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths.R` and `tests/testthat/test-event-targets.R`.

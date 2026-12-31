# Names on the R side and integer codes at the module boundary share this
# single ordering. The exponential has no auxiliary coordinate.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Observed time likelihood for five accelerated failure time families
#'
#' Scores one row for `.aft()` and exact components. The same likelihood
#' enters the sampling and evidence calculations through `drobsa_aft`.
#'
#' @section Model and estimand of the censored time score:
#' Given a family and coefficients, independent lifetimes have
#' \eqn{T=sU}, with \eqn{s=\exp(\eta)}, \eqn{\eta=x^\top\beta} and positive
#' unit-scale lifetime \eqn{U}. Write \eqn{S(t)=P(T>t)}, \eqn{F=1-S},
#' \eqn{f=-S'} and \eqn{h=f/S}. With noninformative censoring, the log
#' likelihood contribution is the log of the following observed quantity,
#' in the order of the `status` codes from `.outcomes()`.
#' \deqn{L_0=S(t),\quad L_1=f(t),\quad L_2=F(t),\quad L_3=P(t<T\le b)=F(b)-F(t).}
#' Here \eqn{b} is `end`. Only an exact event contributes a density.
#'
#' @section Derivation:
#' 1. For positive `t`, set \eqn{u=t/s}, \eqn{z=\log u} and write \eqn{a} for `aux`.
#'    If \eqn{g} is the density of \eqn{\log U}, change variables using
#'    \deqn{f(t)=g(z)\left|\frac{dz}{dt}\right|=g(z)/t=f_U(u)/s.}
#'    Thus `contribution` subtracts `lt` (log time) from the log density of
#'    log time. Its arguments come through `C_aft_log` in family order.
#' 2. Weibull has \eqn{U^a} unit exponential. Exponential fixes \eqn{a=1}.
#'    With \eqn{v=az} the cumulative hazard is \eqn{\exp(v)}. Differentiating gives
#'    \deqn{S=e^{-u^a},\qquad f=\frac{a u^a}{t}e^{-u^a},\qquad h=\frac{a}{s}u^{a-1}.}
#' 3. Log-normal has \eqn{\log U\sim N(0,a^2)}. With standard normal CDF \eqn{\Phi},
#'    \deqn{S=\Phi(-z/a),\qquad f=\frac{e^{-z^2/(2a^2)}}{ta\sqrt{2\pi}},\qquad h=\frac{f}{\Phi(-z/a)}.}
#' 4. Log-logistic has logistic log time with location zero at unit scale
#'    and scale \eqn{1/a}. Differentiating the logistic CDF at \eqn{az} gives
#'    \deqn{S=\frac{1}{1+u^a},\qquad f=\frac{a u^a}{t(1+u^a)^2},\qquad h=\frac{a u^a}{t(1+u^a)}.}
#' 5. Gamma has \eqn{U} of shape \eqn{a} and rate one. Integrating its
#'    density from \eqn{u} upward gives the upper incomplete gamma ratio.
#'    \deqn{S=\frac{\Gamma(a,u)}{\Gamma(a)},\qquad f=\frac{u^a e^{-u}}{t\Gamma(a)},\qquad h=\frac{u^a e^{-u}}{t\Gamma(a,u)}.}
#' 6. For intervals `aft_score` takes \eqn{(A,B)=(F(b),F(t))} when
#'    \eqn{F(b)\le 1/2}, else \eqn{(S(t),S(b))}. For \eqn{A>B},
#'    \deqn{\log L_3=\log A+\log[-\mathrm{expm1}(\log B-\log A)].}
#' 7. At zero, survival is one. The log-normal density tends to zero.
#'    For the other families the density tends to infinity, \eqn{1/s}
#'    or zero as shape is below, equal to or above one. At infinity
#'    `value` is zero for log CDF and negative infinity for log survival
#'    and log density.
#'
#' @section What must not change:
#' Keep the time Jacobian, normalization constants, family codes, row order
#' and paired endpoints. The gamma scale is \eqn{s}, so the rate is \eqn{1/s}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/aft.wl`, `tests/testthat/test-maths-s1.R` and `tests/testthat/test-survival.R`.
#'
#' @param t Observed time or lower endpoint.
#' @param eta Log time scale.
#' @param aux Shape, log-time SD for log-normal, or one for exponential.
#' @param family AFT family name.
#' @param status Right censor, event, left censor or interval coded zero to three.
#' @param end Upper endpoint for intervals.
#' @return One log likelihood per row.
#' @noRd
.score <- function(t, eta, aux, family, status, end = 0) {
  n <- max(length(t), length(eta), length(aux), length(status), length(end))
  args <- list(t, eta, aux, status, end)
  if (any(!lengths(args) %in% c(1L,n))) .fail("AFT inputs must be scalar or have a common length.")
  if (anyNA(t) || any(t<0) || any(!is.finite(eta)) || any(!is.finite(aux) | aux<=0)) {
    .fail("Supply nonnegative times, finite predictors and positive finite auxiliary parameters.")
  }
  args <- lapply(args, function(x) rep_len(as.numeric(x), n))
  infinite <- is.infinite(args[[1L]])
  args[[1L]][infinite] <- 1
  value <- tryCatch(.Call(C_aft_log,args[[1L]],args[[2L]],args[[3L]],match(family,.families),
                          as.integer(args[[4L]]),args[[5L]]),
                    error=function(e) .fail(conditionMessage(e),"RoBSA_score_error"))
  value[infinite] <- ifelse(args[[4L]][infinite]==2L, 0, -Inf)
  if (anyNA(value)) .fail("The AFT score exceeds numerical range.", "RoBSA_score_error")
  value
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Survival functions, quantiles and moments on the time scale
#'
#' Evaluates the family functions used by the public AFT wrappers,
#' `calibrate_quartiles()` and `.predict_population()`.
#'
#' @section Model and estimand of conditional lifetime summaries:
#' For \eqn{T=sU} at fixed predictor \eqn{\eta=\log s} and auxiliary \eqn{a},
#' use the family laws in `.score()`. The targets are the density, survival,
#' hazard, their natural logs, the CDF, its inverse \eqn{Q(p)}, a draw from
#' that CDF, and the mean and SD of \eqn{T}. Write \eqn{M_k=E[U^k]}.
#' \deqn{Q(p)=s F_U^{-1}(p),\qquad E[T]=sM_1,\qquad \mathrm{SD}(T)=s\sqrt{M_2-M_1^2}.}
#'
#' @section Derivation:
#' 1. `.score()` gives log density, log survival or log CDF by status.
#'    `value` for log hazard is their log density minus log survival,
#'    or \eqn{\log a-\eta+(a-1)\log(t/s)} for Weibull, with \eqn{-\eta}
#'    for unit shape and exponential. At infinity the gamma hazard tends
#'    to \eqn{1/s} by differentiating numerator and denominator of \eqn{f/S}.
#'    Log-logistic tends to zero as \eqn{a/t}, and the normal tail ratio
#'    gives log-normal hazard asymptotic to \eqn{\log(t/s)/(a^2t)}.
#' 2. `type` equal to `q` inverts the CDF at `t`. Unit quantiles are
#'    \eqn{[-\log(1-p)]^{1/a}} for Weibull (including unit shape),
#'    \eqn{\exp[a\Phi^{-1}(p)]} for log-normal, \eqn{\exp[\mathrm{logit}(p)/a]}
#'    for log-logistic and the unit-scale gamma quantile for gamma.
#'    For `r`, replacing `t` by independent uniforms works since
#'    \eqn{P(Q(V)\le t)=P(V\le F(t))=F(t)} for uniform \eqn{V}.
#' 3. Integrating against the unit exponential density of \eqn{U^a} gives
#'    \eqn{M_k=\Gamma(1+k/a)} for Weibull. For exponential both mean
#'    and SD are \eqn{s}. For gamma, multiplying the unit density by
#'    \eqn{u^k} gives \eqn{M_k=\Gamma(a+k)/\Gamma(a)}, hence mean
#'    \eqn{sa} and SD \eqn{s\sqrt a}.
#' 4. Completing the square for normal log time gives \eqn{M_k=e^{k^2a^2/2}}.
#'    For this family and Weibull, with `m` equal to the mean, the SD is
#'    \deqn{m\sqrt{\mathrm{expm1}(\log M_2-2\log M_1)}.}
#' 5. For log-logistic substitute \eqn{v=u^a}. The beta integral and
#'    gamma reflection formula give, for \eqn{0<k<a},
#'    \deqn{M_k=\int_0^\infty \frac{v^{k/a}}{(1+v)^2}\,dv=\Gamma(1+k/a)\Gamma(1-k/a)=\frac{k\pi/a}{\sin(k\pi/a)}.}
#'    Here `m` is \eqn{\pi/a}, `z` is \eqn{M_1} and `v` holds the unit SD.
#'    The integral diverges for \eqn{k\ge a}.
#'
#' @section What must not change:
#' Return `NA` for log-logistic mean at \eqn{a\le1} and SD at \eqn{a\le2}.
#' Retain the limiting hazards where both density and survival vanish.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/aft.wl`, `tests/testthat/test-maths-s1.R` and `tests/testthat/test-survival.R`.
#'
#' @param family AFT family name.
#' @param type Requested function.
#' @param eta Log time scale.
#' @param a Positive shape or log-time SD. Exponential ignores this argument.
#' @param t Time, probability or draw count according to type.
#' @return Numeric values on the requested scale.
#' @noRd
.aft <- function(family, type, eta, a = 1, t = NULL) {
  if (!is.numeric(eta) || !is.numeric(a) || !length(eta) || !length(a) ||
      any(!is.finite(eta)) || any(!is.finite(a) | a<=0)) {
    .fail("Use finite predictors and strictly positive auxiliary parameters.")
  }
  if (type %in% c("mean","sd")) {
    if (family=="exp-aft") return(exp(eta))
    if (family=="gamma-aft") return(exp(eta) * if (type=="mean") a else sqrt(a))
    if (family=="lnorm-aft") {
      m <- exp(eta + a^2/2)
      return(if (type=="mean") m else m * sqrt(expm1(a^2)))
    }
    if (family=="weibull-aft") {
      m <- exp(eta + lgamma(1+1/a))
      return(if (type=="mean") m else m * sqrt(expm1(lgamma(1+2/a)-2*lgamma(1+1/a))))
    }
    # The kth log-logistic moment is finite only when a > k.
    m <- pi / a
    z <- m/sin(m)
    if (type=="mean") return(exp(eta) * ifelse(a>1,z,NA_real_))
    v <- rep(NA_real_,length(a))
    ok <- a>2
    v[ok] <- sqrt(2*m[ok]/sin(2*m[ok]) - z[ok]^2)
    return(exp(eta)*v)
  }
  if (!is.numeric(t) || anyNA(t)) .fail("Use numeric probabilities, counts or times.")
  if (type=="r") {
    t <- stats::runif(.count(t,"n",0L))
    type <- "q"
  }
  if (type=="q") {
    if (any(t<0 | t>1)) .fail("Quantiles require probabilities in [0,1].")
    return(switch(family,
      "exp-aft"=stats::qexp(t, rate=exp(-eta)),
      "weibull-aft"=stats::qweibull(t, shape=a, scale=exp(eta)),
      "lnorm-aft"=stats::qlnorm(t, meanlog=eta, sdlog=a),
      "llogis-aft"=exp(eta + stats::qlogis(t)/a),
      "gamma-aft"=stats::qgamma(t, shape=a, scale=exp(eta))))
  }
  if (!length(t)) return(numeric())
  size <- max(length(t),length(eta),length(a))
  if (any(t<0) || !all(c(length(t),length(eta),length(a)) %in% c(1L,size))) {
    .fail("Use nonnegative times and scalar or equally long AFT inputs.")
  }
  if (type=="p") return(exp(.score(t,eta,a,family,2L)))
  if (type %in% c("hazard","log_hazard")) {
    eta <- rep_len(eta,size)
    a <- rep_len(a,size)
    t <- rep_len(t,size)
    if (family=="exp-aft") {
      value <- -eta
    } else if (family=="weibull-aft") {
      value <- log(a)-eta
      variable <- a!=1
      value[variable] <- value[variable]+(a[variable]-1)*(log(t[variable])-eta[variable])
    } else {
      # The gamma hazard approaches its rate. Both heavier-tailed
      # distributions have zero limiting hazard. Avoid -Inf - (-Inf).
      value <- if (family=="gamma-aft") -eta else rep(-Inf,size)
      finite <- is.finite(t)
      if (any(finite)) {
        log_score <- function(status) .score(t[finite],eta[finite],a[finite],family,status)
        value[finite] <- log_score(1L)-log_score(0L)
      }
    }
    if (anyNA(value)) .fail("The AFT hazard exceeds numerical range.", "RoBSA_score_error")
  } else {
    status <- if (type %in% c("survival","log_survival")) 0L else 1L
    value <- .score(t,eta,a,family,status)
  }
  if (startsWith(type,"log_")) value else exp(value)
}

# See `.aft()` for the model and estimand.
exp_aft_density <- function(t, eta) {
  .aft("exp-aft", "density", eta, t=t)
}
# See `.aft()` for the model and estimand.
exp_aft_hazard <- function(t, eta) {
  .aft("exp-aft", "hazard", eta, t=t)
}
# See `.aft()` for the model and estimand.
exp_aft_survival <- function(t, eta) {
  .aft("exp-aft", "survival", eta, t=t)
}
# See `.aft()` for the model and estimand.
exp_aft_log_density <- function(t, eta) {
  .aft("exp-aft", "log_density", eta, t=t)
}
# See `.aft()` for the model and estimand.
exp_aft_log_hazard <- function(t, eta) {
  .aft("exp-aft", "log_hazard", eta, t=t)
}
# See `.aft()` for the model and estimand.
exp_aft_log_survival <- function(t, eta) {
  .aft("exp-aft", "log_survival", eta, t=t)
}
# See `.aft()` for the model and estimand.
exp_aft_mean <- function(eta) {
  .aft("exp-aft", "mean", eta)
}
# See `.aft()` for the model and estimand.
exp_aft_sd <- function(eta) {
  .aft("exp-aft", "sd", eta)
}
# See `.aft()` for the model and estimand.
exp_aft_r <- function(n, eta) {
  .aft("exp-aft", "r", eta, t=n)
}
# See `.aft()` for the model and estimand.
exp_aft_q <- function(p, eta) {
  .aft("exp-aft", "q", eta, t=p)
}
# See `.aft()` for the model and estimand.
#' Exponential accelerated failure time distribution
#'
#' Evaluate the density, hazard and survival functions on the original
#' or natural log scale. The exponential rate is `exp(-eta)`. The hazard
#' is constant at this rate. Both the mean and SD are `exp(eta)`.
#'
#' @name exp-aft
#' @aliases exp_aft_density
#' @param t Nonnegative survival times. At infinity the hazard takes its
#'   limiting value.
#' @param eta Finite linear predictor on the log time scale.
#' @param n Nonnegative integer number of observations to generate.
#' @param p Probabilities from zero to one, inclusive.
#' @param q Nonnegative times for cumulative probabilities.
#'
#' @details
#' Use scalar arguments or vectors of a common length. Density, hazard,
#' survival and cumulative probability functions check this rule for
#' nonempty time inputs. Moments and quantiles can recycle shorter vectors.
#' For random draws use scalar parameters or vectors of length `n`. Longer
#' parameter vectors can recycle the same random probabilities and produce
#' more than `n` values.
#'
#' Density and hazard are per unit of time. Survival is the probability
#' of a time greater than `t`. The cumulative probability includes times
#' up to `q`. Quantiles at probabilities zero and one are zero and positive
#' infinity, respectively. Invalid inputs can raise `RoBSA_input_error`.
#' An unresolved numerical score can raise `RoBSA_score_error`.
#'
#' @returns Numeric vectors. `exp_aft_density()`, `exp_aft_hazard()` and
#'   `exp_aft_survival()` return the density, hazard and survival probability.
#'   The `log_density`, `log_hazard` and `log_survival` versions return their
#'   natural logarithms. `exp_aft_mean()` and `exp_aft_sd()` return the mean
#'   and standard deviation of survival time.
#'   `exp_aft_r()` generates random times, `exp_aft_q()` returns quantiles
#'   and `exp_aft_p()` returns cumulative probabilities.
#' @seealso [RoBSA()], [predict.RoBSA()]
exp_aft_density <- function(t, eta) {
  .aft("exp-aft", "density", eta, t=t)
}
#' @rdname exp-aft
exp_aft_hazard <- function(t, eta) {
  .aft("exp-aft", "hazard", eta, t=t)
}
#' @rdname exp-aft
exp_aft_survival <- function(t, eta) {
  .aft("exp-aft", "survival", eta, t=t)
}
#' @rdname exp-aft
exp_aft_log_density <- function(t, eta) {
  .aft("exp-aft", "log_density", eta, t=t)
}
#' @rdname exp-aft
exp_aft_log_hazard <- function(t, eta) {
  .aft("exp-aft", "log_hazard", eta, t=t)
}
#' @rdname exp-aft
exp_aft_log_survival <- function(t, eta) {
  .aft("exp-aft", "log_survival", eta, t=t)
}
#' @rdname exp-aft
exp_aft_mean <- function(eta) {
  .aft("exp-aft", "mean", eta)
}
#' @rdname exp-aft
exp_aft_sd <- function(eta) {
  .aft("exp-aft", "sd", eta)
}
#' @rdname exp-aft
exp_aft_r <- function(n, eta) {
  .aft("exp-aft", "r", eta, t=n)
}
#' @rdname exp-aft
exp_aft_q <- function(p, eta) {
  .aft("exp-aft", "q", eta, t=p)
}
#' @rdname exp-aft
exp_aft_p <- function(q, eta) {
  .aft("exp-aft", "p", eta, t=q)
}

# See `.aft()` for the model and estimand.
weibull_aft_density <- function(t, eta, shape) {
  .aft("weibull-aft", "density", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
weibull_aft_hazard <- function(t, eta, shape) {
  .aft("weibull-aft", "hazard", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
weibull_aft_survival <- function(t, eta, shape) {
  .aft("weibull-aft", "survival", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
weibull_aft_log_density <- function(t, eta, shape) {
  .aft("weibull-aft", "log_density", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
weibull_aft_log_hazard <- function(t, eta, shape) {
  .aft("weibull-aft", "log_hazard", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
weibull_aft_log_survival <- function(t, eta, shape) {
  .aft("weibull-aft", "log_survival", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
weibull_aft_mean <- function(eta, shape) {
  .aft("weibull-aft", "mean", eta, shape)
}
# See `.aft()` for the model and estimand.
weibull_aft_sd <- function(eta, shape) {
  .aft("weibull-aft", "sd", eta, shape)
}
# See `.aft()` for the model and estimand.
weibull_aft_r <- function(n, eta, shape) {
  .aft("weibull-aft", "r", eta, shape, t=n)
}
# See `.aft()` for the model and estimand.
weibull_aft_q <- function(p, eta, shape) {
  .aft("weibull-aft", "q", eta, shape, t=p)
}
# See `.aft()` for the model and estimand.
#' Weibull accelerated failure time distribution
#'
#' Evaluate the density, hazard and survival functions on the original
#' or natural log scale. The Weibull scale is `exp(eta)`. Shape one gives
#' the exponential distribution. For shape below one the hazard starts
#' at infinity and decreases to zero. Above one it increases from zero
#' without bound.
#'
#' @name weibull-aft
#' @aliases weibull_aft_density
#' @param t Nonnegative survival times. At infinity the hazard takes its
#'   limiting value.
#' @param eta Finite linear predictor on the log time scale.
#' @param shape Positive finite shape parameter.
#' @param n Nonnegative integer number of observations to generate.
#' @param p Probabilities from zero to one, inclusive.
#' @param q Nonnegative times for cumulative probabilities.
#'
#' @details
#' Use scalar arguments or vectors of a common length. Density, hazard,
#' survival and cumulative probability functions check this rule for
#' nonempty time inputs. Moments and quantiles can recycle shorter vectors.
#' For random draws use scalar parameters or vectors of length `n`. Longer
#' parameter vectors can recycle the same random probabilities and produce
#' more than `n` values.
#'
#' Density and hazard are per unit of time. Survival is the probability
#' of a time greater than `t`. The cumulative probability includes times
#' up to `q`. Quantiles at probabilities zero and one are zero and positive
#' infinity, respectively. Invalid inputs can raise `RoBSA_input_error`.
#' An unresolved numerical score can raise `RoBSA_score_error`.
#'
#' @returns Numeric vectors. `weibull_aft_density()`, `weibull_aft_hazard()` and
#'   `weibull_aft_survival()` return the density, hazard and survival probability.
#'   The `log_density`, `log_hazard` and `log_survival` versions return their
#'   natural logarithms. `weibull_aft_mean()` and `weibull_aft_sd()` return the mean
#'   and standard deviation of survival time.
#'   `weibull_aft_r()` generates random times, `weibull_aft_q()` returns quantiles
#'   and `weibull_aft_p()` returns cumulative probabilities.
#' @seealso [RoBSA()], [predict.RoBSA()]
weibull_aft_density <- function(t, eta, shape) {
  .aft("weibull-aft", "density", eta, shape, t=t)
}
#' @rdname weibull-aft
weibull_aft_hazard <- function(t, eta, shape) {
  .aft("weibull-aft", "hazard", eta, shape, t=t)
}
#' @rdname weibull-aft
weibull_aft_survival <- function(t, eta, shape) {
  .aft("weibull-aft", "survival", eta, shape, t=t)
}
#' @rdname weibull-aft
weibull_aft_log_density <- function(t, eta, shape) {
  .aft("weibull-aft", "log_density", eta, shape, t=t)
}
#' @rdname weibull-aft
weibull_aft_log_hazard <- function(t, eta, shape) {
  .aft("weibull-aft", "log_hazard", eta, shape, t=t)
}
#' @rdname weibull-aft
weibull_aft_log_survival <- function(t, eta, shape) {
  .aft("weibull-aft", "log_survival", eta, shape, t=t)
}
#' @rdname weibull-aft
weibull_aft_mean <- function(eta, shape) {
  .aft("weibull-aft", "mean", eta, shape)
}
#' @rdname weibull-aft
weibull_aft_sd <- function(eta, shape) {
  .aft("weibull-aft", "sd", eta, shape)
}
#' @rdname weibull-aft
weibull_aft_r <- function(n, eta, shape) {
  .aft("weibull-aft", "r", eta, shape, t=n)
}
#' @rdname weibull-aft
weibull_aft_q <- function(p, eta, shape) {
  .aft("weibull-aft", "q", eta, shape, t=p)
}
#' @rdname weibull-aft
weibull_aft_p <- function(q, eta, shape) {
  .aft("weibull-aft", "p", eta, shape, t=q)
}

# See `.aft()` for the model and estimand.
lnorm_aft_density <- function(t, eta, sd) {
  .aft("lnorm-aft", "density", eta, sd, t=t)
}
# See `.aft()` for the model and estimand.
lnorm_aft_hazard <- function(t, eta, sd) {
  .aft("lnorm-aft", "hazard", eta, sd, t=t)
}
# See `.aft()` for the model and estimand.
lnorm_aft_survival <- function(t, eta, sd) {
  .aft("lnorm-aft", "survival", eta, sd, t=t)
}
# See `.aft()` for the model and estimand.
lnorm_aft_log_density <- function(t, eta, sd) {
  .aft("lnorm-aft", "log_density", eta, sd, t=t)
}
# See `.aft()` for the model and estimand.
lnorm_aft_log_hazard <- function(t, eta, sd) {
  .aft("lnorm-aft", "log_hazard", eta, sd, t=t)
}
# See `.aft()` for the model and estimand.
lnorm_aft_log_survival <- function(t, eta, sd) {
  .aft("lnorm-aft", "log_survival", eta, sd, t=t)
}
# See `.aft()` for the model and estimand.
lnorm_aft_mean <- function(eta, sd) {
  .aft("lnorm-aft", "mean", eta, sd)
}
# See `.aft()` for the model and estimand.
lnorm_aft_sd <- function(eta, sd) {
  .aft("lnorm-aft", "sd", eta, sd)
}
# See `.aft()` for the model and estimand.
lnorm_aft_r <- function(n, eta, sd) {
  .aft("lnorm-aft", "r", eta, sd, t=n)
}
# See `.aft()` for the model and estimand.
lnorm_aft_q <- function(p, eta, sd) {
  .aft("lnorm-aft", "q", eta, sd, t=p)
}
# See `.aft()` for the model and estimand.
#' Log-normal accelerated failure time distribution
#'
#' Evaluate the density, hazard and survival functions on the original
#' or natural log scale. The mean of log time is `eta`. Median survival
#' time is `exp(eta)`. The hazard is zero at time zero and tends to zero
#' at infinity.
#'
#' @name lnorm-aft
#' @aliases lnorm_aft_density
#' @param t Nonnegative survival times. At infinity the hazard takes its
#'   limiting value.
#' @param eta Finite linear predictor on the log time scale.
#' @param sd Positive finite standard deviation of log time.
#' @param n Nonnegative integer number of observations to generate.
#' @param p Probabilities from zero to one, inclusive.
#' @param q Nonnegative times for cumulative probabilities.
#'
#' @details
#' Use scalar arguments or vectors of a common length. Density, hazard,
#' survival and cumulative probability functions check this rule for
#' nonempty time inputs. Moments and quantiles can recycle shorter vectors.
#' For random draws use scalar parameters or vectors of length `n`. Longer
#' parameter vectors can recycle the same random probabilities and produce
#' more than `n` values.
#'
#' Density and hazard are per unit of time. Survival is the probability
#' of a time greater than `t`. The cumulative probability includes times
#' up to `q`. Quantiles at probabilities zero and one are zero and positive
#' infinity, respectively. Invalid inputs can raise `RoBSA_input_error`.
#' An unresolved numerical score can raise `RoBSA_score_error`.
#'
#' @returns Numeric vectors. `lnorm_aft_density()`, `lnorm_aft_hazard()` and
#'   `lnorm_aft_survival()` return the density, hazard and survival probability.
#'   The `log_density`, `log_hazard` and `log_survival` versions return their
#'   natural logarithms. `lnorm_aft_mean()` and `lnorm_aft_sd()` return the mean
#'   and standard deviation of survival time.
#'   `lnorm_aft_r()` generates random times, `lnorm_aft_q()` returns quantiles
#'   and `lnorm_aft_p()` returns cumulative probabilities.
#' @seealso [RoBSA()], [predict.RoBSA()]
lnorm_aft_density <- function(t, eta, sd) {
  .aft("lnorm-aft", "density", eta, sd, t=t)
}
#' @rdname lnorm-aft
lnorm_aft_hazard <- function(t, eta, sd) {
  .aft("lnorm-aft", "hazard", eta, sd, t=t)
}
#' @rdname lnorm-aft
lnorm_aft_survival <- function(t, eta, sd) {
  .aft("lnorm-aft", "survival", eta, sd, t=t)
}
#' @rdname lnorm-aft
lnorm_aft_log_density <- function(t, eta, sd) {
  .aft("lnorm-aft", "log_density", eta, sd, t=t)
}
#' @rdname lnorm-aft
lnorm_aft_log_hazard <- function(t, eta, sd) {
  .aft("lnorm-aft", "log_hazard", eta, sd, t=t)
}
#' @rdname lnorm-aft
lnorm_aft_log_survival <- function(t, eta, sd) {
  .aft("lnorm-aft", "log_survival", eta, sd, t=t)
}
#' @rdname lnorm-aft
lnorm_aft_mean <- function(eta, sd) {
  .aft("lnorm-aft", "mean", eta, sd)
}
#' @rdname lnorm-aft
lnorm_aft_sd <- function(eta, sd) {
  .aft("lnorm-aft", "sd", eta, sd)
}
#' @rdname lnorm-aft
lnorm_aft_r <- function(n, eta, sd) {
  .aft("lnorm-aft", "r", eta, sd, t=n)
}
#' @rdname lnorm-aft
lnorm_aft_q <- function(p, eta, sd) {
  .aft("lnorm-aft", "q", eta, sd, t=p)
}
#' @rdname lnorm-aft
lnorm_aft_p <- function(q, eta, sd) {
  .aft("lnorm-aft", "p", eta, sd, t=q)
}

# See `.aft()` for the model and estimand.
llogis_aft_density <- function(t, eta, shape) {
  .aft("llogis-aft", "density", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
llogis_aft_hazard <- function(t, eta, shape) {
  .aft("llogis-aft", "hazard", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
llogis_aft_survival <- function(t, eta, shape) {
  .aft("llogis-aft", "survival", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
llogis_aft_log_density <- function(t, eta, shape) {
  .aft("llogis-aft", "log_density", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
llogis_aft_log_hazard <- function(t, eta, shape) {
  .aft("llogis-aft", "log_hazard", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
llogis_aft_log_survival <- function(t, eta, shape) {
  .aft("llogis-aft", "log_survival", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
llogis_aft_mean <- function(eta, shape) {
  .aft("llogis-aft", "mean", eta, shape)
}
# See `.aft()` for the model and estimand.
llogis_aft_sd <- function(eta, shape) {
  .aft("llogis-aft", "sd", eta, shape)
}
# See `.aft()` for the model and estimand.
llogis_aft_r <- function(n, eta, shape) {
  .aft("llogis-aft", "r", eta, shape, t=n)
}
# See `.aft()` for the model and estimand.
llogis_aft_q <- function(p, eta, shape) {
  .aft("llogis-aft", "q", eta, shape, t=p)
}
# See `.aft()` for the model and estimand.
#' Log-logistic accelerated failure time distribution
#'
#' Evaluate the density, hazard and survival functions on the original
#' or natural log scale. The log-logistic scale `exp(eta)` is the median
#' survival time. Log time has a logistic distribution with location `eta`
#' and scale `1 / shape`. The hazard tends to zero at infinity.
#'
#' @name llogis-aft
#' @aliases llogis_aft_density
#' @param t Nonnegative survival times. At infinity the hazard takes its
#'   limiting value.
#' @param eta Finite linear predictor on the log time scale.
#' @param shape Positive finite shape parameter.
#' @param n Nonnegative integer number of observations to generate.
#' @param p Probabilities from zero to one, inclusive.
#' @param q Nonnegative times for cumulative probabilities.
#'
#' @details
#' Use scalar arguments or vectors of a common length. Density, hazard,
#' survival and cumulative probability functions check this rule for
#' nonempty time inputs. Moments and quantiles can recycle shorter vectors.
#' For random draws use scalar parameters or vectors of length `n`. Longer
#' parameter vectors can recycle the same random probabilities and produce
#' more than `n` values.
#'
#' Density and hazard are per unit of time. Survival is the probability
#' of a time greater than `t`. The cumulative probability includes times
#' up to `q`. Quantiles at probabilities zero and one are zero and positive
#' infinity, respectively. Invalid inputs can raise `RoBSA_input_error`.
#' An unresolved numerical score can raise `RoBSA_score_error`.
#'
#' @returns Numeric vectors. `llogis_aft_density()`, `llogis_aft_hazard()` and
#'   `llogis_aft_survival()` return the density, hazard and survival probability.
#'   The `log_density`, `log_hazard` and `log_survival` versions return their
#'   natural logarithms. `llogis_aft_mean()` and `llogis_aft_sd()` return the mean
#'   and standard deviation of survival time.
#'   The mean is `NA` for shape at most one and the SD is `NA` for shape
#'   at most two. These functions return undefined moments without warning.
#'   `llogis_aft_r()` generates random times, `llogis_aft_q()` returns quantiles
#'   and `llogis_aft_p()` returns cumulative probabilities.
#' @seealso [RoBSA()], [predict.RoBSA()]
llogis_aft_density <- function(t, eta, shape) {
  .aft("llogis-aft", "density", eta, shape, t=t)
}
#' @rdname llogis-aft
llogis_aft_hazard <- function(t, eta, shape) {
  .aft("llogis-aft", "hazard", eta, shape, t=t)
}
#' @rdname llogis-aft
llogis_aft_survival <- function(t, eta, shape) {
  .aft("llogis-aft", "survival", eta, shape, t=t)
}
#' @rdname llogis-aft
llogis_aft_log_density <- function(t, eta, shape) {
  .aft("llogis-aft", "log_density", eta, shape, t=t)
}
#' @rdname llogis-aft
llogis_aft_log_hazard <- function(t, eta, shape) {
  .aft("llogis-aft", "log_hazard", eta, shape, t=t)
}
#' @rdname llogis-aft
llogis_aft_log_survival <- function(t, eta, shape) {
  .aft("llogis-aft", "log_survival", eta, shape, t=t)
}
#' @rdname llogis-aft
llogis_aft_mean <- function(eta, shape) {
  .aft("llogis-aft", "mean", eta, shape)
}
#' @rdname llogis-aft
llogis_aft_sd <- function(eta, shape) {
  .aft("llogis-aft", "sd", eta, shape)
}
#' @rdname llogis-aft
llogis_aft_r <- function(n, eta, shape) {
  .aft("llogis-aft", "r", eta, shape, t=n)
}
#' @rdname llogis-aft
llogis_aft_q <- function(p, eta, shape) {
  .aft("llogis-aft", "q", eta, shape, t=p)
}
#' @rdname llogis-aft
llogis_aft_p <- function(q, eta, shape) {
  .aft("llogis-aft", "p", eta, shape, t=q)
}

# See `.aft()` for the model and estimand.
gamma_aft_density <- function(t, eta, shape) {
  .aft("gamma-aft", "density", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
gamma_aft_hazard <- function(t, eta, shape) {
  .aft("gamma-aft", "hazard", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
gamma_aft_survival <- function(t, eta, shape) {
  .aft("gamma-aft", "survival", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
gamma_aft_log_density <- function(t, eta, shape) {
  .aft("gamma-aft", "log_density", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
gamma_aft_log_hazard <- function(t, eta, shape) {
  .aft("gamma-aft", "log_hazard", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
gamma_aft_log_survival <- function(t, eta, shape) {
  .aft("gamma-aft", "log_survival", eta, shape, t=t)
}
# See `.aft()` for the model and estimand.
gamma_aft_mean <- function(eta, shape) {
  .aft("gamma-aft", "mean", eta, shape)
}
# See `.aft()` for the model and estimand.
gamma_aft_sd <- function(eta, shape) {
  .aft("gamma-aft", "sd", eta, shape)
}
# See `.aft()` for the model and estimand.
gamma_aft_r <- function(n, eta, shape) {
  .aft("gamma-aft", "r", eta, shape, t=n)
}
# See `.aft()` for the model and estimand.
gamma_aft_q <- function(p, eta, shape) {
  .aft("gamma-aft", "q", eta, shape, t=p)
}
# See `.aft()` for the model and estimand.
#' Gamma accelerated failure time distribution
#'
#' Evaluate the density, hazard and survival functions on the original
#' or natural log scale. The gamma scale is `exp(eta)` and the rate is `exp(-eta)`.
#' Mean survival time is `shape * exp(eta)`. The hazard tends to the rate
#' at infinity. Shape one gives the exponential distribution.
#'
#' @name gamma-aft
#' @aliases gamma_aft_density
#' @param t Nonnegative survival times. At infinity the hazard takes its
#'   limiting value.
#' @param eta Finite linear predictor on the log time scale.
#' @param shape Positive finite shape parameter.
#' @param n Nonnegative integer number of observations to generate.
#' @param p Probabilities from zero to one, inclusive.
#' @param q Nonnegative times for cumulative probabilities.
#'
#' @details
#' Use scalar arguments or vectors of a common length. Density, hazard,
#' survival and cumulative probability functions check this rule for
#' nonempty time inputs. Moments and quantiles can recycle shorter vectors.
#' For random draws use scalar parameters or vectors of length `n`. Longer
#' parameter vectors can recycle the same random probabilities and produce
#' more than `n` values.
#'
#' Density and hazard are per unit of time. Survival is the probability
#' of a time greater than `t`. The cumulative probability includes times
#' up to `q`. Quantiles at probabilities zero and one are zero and positive
#' infinity, respectively. Invalid inputs can raise `RoBSA_input_error`.
#' An unresolved numerical score can raise `RoBSA_score_error`.
#'
#' @returns Numeric vectors. `gamma_aft_density()`, `gamma_aft_hazard()` and
#'   `gamma_aft_survival()` return the density, hazard and survival probability.
#'   The `log_density`, `log_hazard` and `log_survival` versions return their
#'   natural logarithms. `gamma_aft_mean()` and `gamma_aft_sd()` return the mean
#'   and standard deviation of survival time.
#'   `gamma_aft_r()` generates random times, `gamma_aft_q()` returns quantiles
#'   and `gamma_aft_p()` returns cumulative probabilities.
#' @seealso [RoBSA()], [predict.RoBSA()]
gamma_aft_density <- function(t, eta, shape) {
  .aft("gamma-aft", "density", eta, shape, t=t)
}
#' @rdname gamma-aft
gamma_aft_hazard <- function(t, eta, shape) {
  .aft("gamma-aft", "hazard", eta, shape, t=t)
}
#' @rdname gamma-aft
gamma_aft_survival <- function(t, eta, shape) {
  .aft("gamma-aft", "survival", eta, shape, t=t)
}
#' @rdname gamma-aft
gamma_aft_log_density <- function(t, eta, shape) {
  .aft("gamma-aft", "log_density", eta, shape, t=t)
}
#' @rdname gamma-aft
gamma_aft_log_hazard <- function(t, eta, shape) {
  .aft("gamma-aft", "log_hazard", eta, shape, t=t)
}
#' @rdname gamma-aft
gamma_aft_log_survival <- function(t, eta, shape) {
  .aft("gamma-aft", "log_survival", eta, shape, t=t)
}
#' @rdname gamma-aft
gamma_aft_mean <- function(eta, shape) {
  .aft("gamma-aft", "mean", eta, shape)
}
#' @rdname gamma-aft
gamma_aft_sd <- function(eta, shape) {
  .aft("gamma-aft", "sd", eta, shape)
}
#' @rdname gamma-aft
gamma_aft_r <- function(n, eta, shape) {
  .aft("gamma-aft", "r", eta, shape, t=n)
}
#' @rdname gamma-aft
gamma_aft_q <- function(p, eta, shape) {
  .aft("gamma-aft", "q", eta, shape, t=p)
}
#' @rdname gamma-aft
gamma_aft_p <- function(q, eta, shape) {
  .aft("gamma-aft", "p", eta, shape, t=q)
}

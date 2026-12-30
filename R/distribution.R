# Names on the R side and integer codes at the module boundary share this
# single ordering. The exponential has no auxiliary coordinate.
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

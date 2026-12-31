test_that("integrating the time density gives interval mass and lifetime moments", {
  scale <- 1.7
  a <- 3.5
  densities <- list(
    "exp-aft" = function(t) exp(-t / scale) / scale,
    "weibull-aft" = function(t) a / scale * (t / scale)^(a - 1) * exp(-(t / scale)^a),
    "lnorm-aft" = function(t) dnorm(log(t), log(scale), .6) / t,
    "llogis-aft" = function(t) a / scale * (t / scale)^(a - 1) / (1 + (t / scale)^a)^2,
    "gamma-aft" = function(t) t^(a - 1) * exp(-t / scale) / (scale^a * gamma(a))
  )
  for (family in names(densities)) {
    f <- densities[[family]]
    aux <- switch(family, "lnorm-aft" = .6, "exp-aft" = 1, a)
    integral <- function(g) integrate(g, 0, Inf, rel.tol = 1e-10)$value
    m <- integral(function(t) t * f(t))
    sd_time <- sqrt(integral(function(t) (t - m)^2 * f(t)))
    expect_equal(.aft(family, "mean", log(scale), aux), m, tolerance = 1e-8)
    expect_equal(.aft(family, "sd", log(scale), aux), sd_time, tolerance = 1e-8)
    for (lo in c(.2, 2)) {
      p <- integrate(f, lo, lo + 1, rel.tol = 1e-10)$value
      expect_equal(.score(lo, log(scale), aux, family, 3L, lo + 1), log(p), tolerance = 1e-8)
    }
  }
})

test_that("log-logistic calibration matches time quartiles and original auxiliary SD", {
  # The two outer quartiles are scale / 3^(1/a) and scale * 3^(1/a).
  a <- 2.4
  delta <- 5 * (3^(1 / a) - 3^(-1 / a))
  laws <- calibrate_quartiles(5, delta, c(.3, .7), "llogis-aft")
  location <- laws$intercept[["llogis-aft"]]$parameters
  aux <- laws$aux[["llogis-aft"]]$parameters
  density <- function(x) dlnorm(x, aux$meanlog, aux$sdlog)
  expect_equal(location$mean, log(5))
  expect_equal(location$sd, .3)
  expect_equal(integrate(function(x) x * density(x), 0, Inf, rel.tol = 1e-10)$value, a)
  variance <- integrate(function(x) (x - a)^2 * density(x), 0, Inf, rel.tol = 1e-10)$value
  expect_equal(sqrt(variance), .7)
})

test_that("four fixed AFT models give the directly enumerated odds and predictions", {
  d <- data.frame(time = c(.6, 1, 1.8), status = c(1, 0, 1), x = -1:1)
  point <- function(x, w = 1) prior("point", list(x), prior_weights = w)
  laws <- list(intercept = list("exp-aft" = point(.1), "weibull-aft" = point(-.2)),
               aux = list("weibull-aft" = point(2)),
               x = list(null = point(-.1, 3), alt = point(.4)))
  fit <- RoBSA(Surv(time, status) ~ x, d, distributions = c("exp-aft", "weibull-aft"),
               distributions_weights = c(2, 1), priors = laws)
  # Exponential is Weibull with shape one. Integrating a point prior
  # evaluates the observed likelihood at just one parameter vector.
  shape <- c(1, 2, 1, 2)
  intercept <- c(.1, -.2, .1, -.2)
  slope <- c(-.1, -.1, .4, .4)
  evidence <- vapply(1:4, function(i) {
    s <- exp(intercept[i] + slope[i] * d$x)
    prod(ifelse(d$status == 1, dweibull(d$time, shape[i], s),
                pweibull(d$time, shape[i], s, lower.tail = FALSE)))
  }, 0)
  mass <- c(6, 3, 2, 1) * evidence
  w <- mass / sum(mass)
  alt <- 3:4
  bf <- sum(w[alt]) / sum(w[1:2]) * 3
  expect_equal(fit$table$post_prob, w)
  estimates <- summary(fit, exp = TRUE)
  expect_equal(estimates$components$BF10, bf)
  expect_equal(estimates$estimates[["exp(Mean)"]], exp(sum(w * slope)))
  s <- exp(intercept + slope)
  h <- dweibull(1.2, shape, s) / pweibull(1.2, shape, s, lower.tail = FALSE)
  for (conditional in c(FALSE, TRUE)) {
    rows <- if (conditional) alt else 1:4
    q <- w[rows] / sum(w[rows])
    v <- h[rows]
    m <- sum(q * v)
    z <- predict(fit, 1.2, new_data = data.frame(x = 1), predictor = "x",
                 conditional = conditional, type = "hazard")
    expect_equal(z$Mean, m)
    expect_equal(z$SD, sqrt(sum(q * (v - m)^2)))
    expect_equal(z$Median, min(v[vapply(v, function(t) sum(q[v <= t]) >= .5, TRUE)]))
  }
})

test_that("a reflected curve retains the continuous panel mass", {
  v <- c(.05, .2, .4, .7, 1.1)
  w <- c(.03, .12, .15, .1, .2)
  curve <- .kernel_density(v, w, c(0, Inf))$data
  q <- w / sum(w)
  # The pairwise identity Var(X) = E[(X - X')^2] / 2 avoids centering.
  variance <- sum(outer(q, q) * outer(v, v, "-")^2) / 2
  h <- 1.06 * sqrt(variance) / (1 / sum(q^2))^.2
  expected <- vapply(curve$x, function(x) sum(w * (dnorm(x, v, h) + dnorm(x, -v, h))), 0)
  # Allow for binning and interpolation on the density grid.
  expect_lt(max(abs(curve$y - expected)), .001)
})

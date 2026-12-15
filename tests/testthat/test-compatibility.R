test_that("prior_factor defaults to orthonormal contrasts with exact level and difference covariances", {
  law <- prior_factor("mnormal", list(0, 1))
  expect_identical(law$contrast, "orthonormal")
  expect_identical(get_default_prior_factor_null()$contrast, "treatment")
  expect_identical(get_default_prior_factor_alt()$contrast, "treatment")

  for (k in 2:4) {
    d <- data.frame(time = seq_len(k * 2) / 2, status = rep(1, k * 2),
                    g = factor(rep(LETTERS[seq_len(k)], each = 2)))
    plan <- RoBSA(Surv(time, status) ~ g, d, distributions = "exp-aft",
                  priors = list(g = prior_factor("mnormal", list(0, 1))),
                  only_priors = TRUE)
    expect_identical(plan$design$contrast, c(g = "orthonormal"))
    C <- plan$design$contrasts$g
    cov_levels <- tcrossprod(C)
    expect_equal(diag(cov_levels), rep((k - 1) / k, k), tolerance = 1e-12)
    diff_vec <- C[1L, ] - C[2L, ]
    expect_equal(sum(diff_vec^2), 2, tolerance = 1e-12)
    expect_equal(C, contr.orthonormal(k), tolerance = 1e-12)
  }

  # Interactions inherit the orthonormal default basis consistently too.
  d <- data.frame(time = seq_len(12) / 3, status = rep(1, 12),
                  g = factor(rep(LETTERS[1:3], 4)), h = factor(rep(LETTERS[1:3], each = 4)))
  plan_int <- RoBSA(Surv(time, status) ~ g:h, d, distributions = "exp-aft",
                    priors = list("g:h" = prior_factor("mnormal", list(0, 1))),
                    only_priors = TRUE)
  expect_identical(plan_int$design$contrast, c(g = "orthonormal", h = "orthonormal"))
  C_prod <- kronecker(contr.orthonormal(3), contr.orthonormal(3))
  expect_equal(diag(tcrossprod(C_prod)), rep((2 / 3)^2, 9L), tolerance = 1e-12)
})

test_that("model numbering and positional model_weights follow formula order, not test_predictors order", {
  d <- data.frame(time = c(.5, 1, .8, 1.2, .6, 1.4), status = c(1, 1, 1, 1, 1, 1),
                  x = c(0, 1, 0, 1, 0, 1), z = c(0, 0, 1, 1, 0, 1))
  laws <- list(
    intercept = list("exp-aft" = prior("point", list(0))),
    x = prior("point", list(.4)),
    z = prior("point", list(-.6))
  )
  RoBSA.options_old <- RoBSA.options()
  on.exit(do.call(RoBSA.options, RoBSA.options_old), add = TRUE)
  RoBSA.options(check_scaling = FALSE)

  f_xz <- RoBSA(Surv(time, status) ~ x + z, d, distributions = "exp-aft",
                priors = laws, test_predictors = c("x", "z"))
  f_zx <- RoBSA(Surv(time, status) ~ x + z, d, distributions = "exp-aft",
                priors = laws, test_predictors = c("z", "x"))

  expect_identical(f_zx$table, f_xz$table)
  expect_identical(f_zx$plan$grid$id, f_xz$plan$grid$id)
  expect_identical(f_zx$table[["include:x"]], c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(f_zx$table[["include:z"]], c(FALSE, FALSE, TRUE, TRUE))

  # Model 2 includes x (eta = 0.4), giving S(1 | x=1, z=1) = exp(-exp(-0.4)).
  u_xz <- update(f_xz, model_weights = c(0, 1, 0, 0))
  u_zx <- update(f_zx, model_weights = c(0, 1, 0, 0))
  nd <- data.frame(x = 1, z = 1)
  expected <- exp(-exp(-.4))
  expect_equal(predict(u_xz, 1, new_data = nd)$mean, expected, tolerance = 1e-10)
  expect_equal(predict(u_zx, 1, new_data = nd)$mean, expected, tolerance = 1e-10)

  # Named model_weights resolve by component ID regardless of order.
  named_w <- setNames(c(0, 0, 1, 0), rev(f_zx$plan$grid$id))
  u_named <- update(f_zx, model_weights = named_w)
  expect_equal(u_named$table$prior_prob, c(0, 1, 0, 0))
  expect_error(update(f_zx, model_weights = setNames(c(1, 0, 0, 0), c("bad", f_zx$plan$grid$id[-1]))),
               class = "RoBSA_input_error")
})

test_that("calibrate_meta_analytic applies prior_mu on the flexsurv log-rate coordinate", {
  skip_if_not_installed("flexsurv")
  d1 <- data.frame(time = rep(1, 6), status = rep(1, 6))
  d2 <- data.frame(time = rep(1, 6), status = rep(1, 6))
  # Each dataset has MLE log(rate) = 0 with se^2 = 1/6; fixed tau = 0.2 gives
  # per-study variance 1/6 + 0.04 = 0.2066667. With prior_mu = Normal(1, 0.1),
  # conjugate posterior mean on log-rate scale is +0.9117647 -> AFT intercept -0.9117647.
  var_y <- 1 / 6 + 0.2^2
  prec_post <- 2 / var_y + 1 / 0.1^2
  expected_aft_mean <- -(1 / 0.1^2) / prec_post
  expected_sd <- sqrt(1 / prec_post + 0.2^2)

  cal <- calibrate_meta_analytic(
    list(d1, d2),
    distributions = "exp-aft",
    prior_mu = prior("normal", list(1, 0.1)),
    prior_tau = prior("point", list(0.2)),
    chains = 2L, sample = 1500L, burnin = 300L, adapt = 500L, seed = 41L, silent = TRUE
  )
  expect_lt(abs(cal$intercept[["exp-aft"]]$parameters$mean - expected_aft_mean), 0.015)
  expect_lt(abs(cal$intercept[["exp-aft"]]$parameters$sd - expected_sd), 0.015)
})

test_that("untested compulsory predictor weights are retained when extending an ensemble", {
  d <- .toy()
  laws <- list(
    intercept = list("exp-aft" = prior("point", list(0))),
    x = prior("point", list(.3), prior_weights = 4)
  )
  f <- RoBSA(Surv(time, status) ~ x, d, distributions = "exp-aft",
             priors = laws, test_predictors = FALSE, rescale_data = TRUE)
  expect_equal(f$plan$grid$log_weight, log(4))
  ext <- update(f, distribution = "exp-aft", formula = Surv(time, status) ~ 1,
                priors = list(intercept = laws$intercept))
  expect_equal(ext$table$prior_prob, c(4, 1) / 5, tolerance = 1e-12)
  rew <- update(ext, model_weights = c(1, 3))
  expect_equal(rew$table$prior_prob, c(1, 3) / 4, tolerance = 1e-12)
})

test_that("restored exports, controls, summary, check_RoBSA, check_setup, plots and JASP route work", {
  expect_identical(contr.orthonormal, BayesTools::contr.orthonormal)
  expect_identical(contr.meandif, BayesTools::contr.meandif)
  expect_identical(contr.independent, BayesTools::contr.independent)

  p0 <- prior_none(prior_weights = 2)
  expect_s3_class(p0, "bt_law")
  expect_equal(p0$weight, 2)
  expect_error(prior_none(0), class = "RoBSA_input_error")

  d <- .toy()
  expect_error(check_setup(Surv(time, status) ~ 1, d, distributions = "exp-aft",
                           prior_intercept = list("exp-aft" = prior_none()), silent = TRUE),
               class = "RoBSA_input_error")

  # prior_none works as a tested predictor null with its weight preserved.
  setup_out <- utils::capture.output(
    grid <- check_setup(Surv(time, status) ~ x, d, distributions = "exp-aft",
                        priors = list(x = list(null = prior_none(3), alt = prior("point", list(.2)))),
                        rescale_data = TRUE, silent = FALSE)
  )
  expect_true(any(grepl("Robust Bayesian survival analysis", setup_out)))
  expect_equal(grid$prior_prob, c(3, 1) / 4)
  expect_silent(check_setup(Surv(time, status) ~ x, d, distributions = "exp-aft",
                            rescale_data = TRUE, silent = TRUE))

  af <- set_autofit_control(check_indicators = TRUE, max_time = list(time = 1, unit = "weeks"))
  expect_true(af$check_indicators)
  cc <- set_convergence_checks(check_indicators = TRUE, balance_probability = FALSE)
  expect_true(cc$check_indicators)
  expect_false(cc$balance_probability)
  expect_error(set_autofit_control(check_indicators = 1), class = "RoBSA_input_error")
  expect_error(set_convergence_checks(balance_probability = "yes"), class = "RoBSA_input_error")

  # Exact fit with is_JASP = FALSE (and TRUE without JASP progress bar hooks attached).
  f <- RoBSA(Surv(time, status) ~ x, d, distributions = "exp-aft",
             priors = list(intercept = list("exp-aft" = prior("point", list(0))),
                           x = list(null = prior_none(2), alt = prior("point", list(.5)))),
             rescale_data = TRUE, is_JASP = TRUE)
  expect_null(check_RoBSA(f))
  expect_equal(names(stats::coef(f)), "x")

  # Compulsory-only fit sets summary(f)$components to NULL.
  f_comp <- RoBSA(Surv(time, status) ~ x, d, distributions = "exp-aft",
                  priors = list(intercept = list("exp-aft" = prior("point", list(0))),
                                x = prior("point", list(.3))),
                  test_predictors = FALSE, rescale_data = TRUE)
  expect_null(summary(f_comp)$components)
  expect_equal(names(stats::coef(f_comp)), "x")

  # Summary abbreviations, parameters = TRUE, short_name, remove_spike_0, aliases.
  s <- summary(f, type = "e", conditional = TRUE, parameters = TRUE)
  expect_true(all(c("components_distributions", "components", "estimates", "conditional",
                    "estimates_conditional", "estimates_intercept", "estimates_aux") %in% names(s)))
  expect_equal(nrow(s$estimates_intercept), 1L)
  expect_equal(nrow(s$estimates_aux), 0L)
  expect_equal(as.data.frame(summary(f, type = "m")), f$table)
  m_short <- summary(f, type = "m", parameters = TRUE, short_name = TRUE, remove_spike_0 = TRUE)
  expect_true(all(c("Intercept", "Auxiliary", "prior:x") %in% names(m_short)))
  expect_identical(m_short[["prior:x"]][1L], "None")

  # update.RoBSA explicit prior defaults & positional controls.
  f2 <- update(f, distribution = "lnorm-aft",
               prior_intercept = list("lnorm-aft" = prior("point", list(0))),
               prior_aux = list("lnorm-aft" = prior("point", list(1))),
               is_JASP = FALSE)
  expect_equal(nrow(f2$table), 3L)

  # check_RoBSA emits and returns warnings when convergence checks fail.
  strict <- set_convergence_checks(min_ESS = 1e9, remove_failed = FALSE)
  expect_warning(
    f_warn <- RoBSA(Surv(time, status) ~ 1, d, distributions = "exp-aft",
                    chains = 1L, sample = 80L, burnin = 40L, adapt = 200L,
                    seed = 11L, autofit = FALSE, convergence_checks = strict),
    class = "RoBSA_convergence_warning"
  )
  expect_warning(msgs <- check_RoBSA(f_warn), class = "RoBSA_check_warning")
  expect_true(is.character(msgs) && length(msgs) >= 1L)

  # dots_prior (including character lty and ggplot linewidth) and diagnostic title / prefix controls.
  fit <- .toy_fit()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(fit, "x", prior = TRUE, dots_prior = list(col = "red", lty = 2L)), "RoBSA_plot")
  expect_s3_class(plot(fit, "x", prior = TRUE, dots_prior = list(col = "red", lty = "dashed", lwd = 4)), "RoBSA_plot")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    gg <- plot(fit, "x", prior = TRUE, plot_type = "ggplot",
               dots_prior = list(col = "red", lty = "dashed", lwd = 4))
    built <- ggplot2::ggplot_build(gg)
    expect_true(any(unlist(lapply(built$data, function(df) df$linewidth)) == 4))
  }
  expect_error(plot(fit, "x", prior = TRUE, dots_prior = list(bad = 1)), class = "RoBSA_input_error")
  expect_error(plot(fit, "x", prior = TRUE, dots_prior = list(lty = "invalid")), class = "RoBSA_input_error")
  expect_s3_class(diagnostics(fit, "x", type = "d", show_models = 3L, title = FALSE, plot_type = "data"),
                  "RoBSA_plot")
  expect_false(diagnostics_trace(fit, "x", show_models = 3L, plot_type = "data")$title)
  expect_true(diagnostics_autocorrelation(fit, "x", show_models = c(3L, 4L), plot_type = "data")$title)
  expect_identical(names(formals(plot_survival))[1:5],
                   c("x", "time_range", "new_data", "predictor", "covariates_data"))

  # scipen invariance for survival plots and plot_models.
  old_scipen <- options(scipen = -6L)
  on.exit(options(old_scipen), add = TRUE)
  expect_s3_class(plot_survival(fit, plot_type = "data", samples = NULL), "RoBSA_plot")
  pm <- plot_models(f, "x", plot_type = "data")
  expect_true(all(is.finite(pm$data$lower) & is.finite(pm$data$upper)))

  # predict attributes across all 4 (averaged, summarize) routes.
  p_tt <- predict(fit, 1, averaged = TRUE, summarize = TRUE)
  p_tf <- predict(fit, 1, averaged = TRUE, summarize = FALSE)
  p_ft <- predict(fit, 1, averaged = FALSE, summarize = TRUE)
  p_ff <- predict(fit, 1, averaged = FALSE, summarize = FALSE)
  for (obj in list(p_tt, p_tf, p_ft, p_ff)) {
    expect_true(all(c("data", "time", "outcome") %in% names(attributes(obj))))
  }
  expect_identical(attr(p_ft[[1L]], "model"), 1L)
  expect_identical(attr(p_ft[[1L]], "distribution"), "exp-aft")
  expect_identical(attr(p_ff[[2L]], "model"), 2L)
  expect_identical(attr(p_ff[[2L]], "distribution"), "lnorm-aft")
})

test_that("update.RoBSA honors replacement priors and preserves per-component prior provenance", {
  d <- data.frame(time = 1:6, status = rep(1, 6), x = c(-1, -.6, -.2, .2, .6, 1))
  E <- function(v) list("exp-aft" = prior("point", list(v)))
  W <- function(v) list("weibull-aft" = prior("point", list(v)))

  # Replacement prior_intercept on an already-present family must take effect (not be shadowed).
  f <- RoBSA(Surv(time, status) ~ 1, d, distributions = "exp-aft", prior_intercept = E(0))
  g <- update(f, distribution = "exp-aft", prior_intercept = E(1))
  expect_equal(g$table$logml, c(-21, -6 - 21 * exp(-1)), tolerance = 1e-10)
  m_tab <- summary(g, type = "models", parameters = TRUE)
  expect_identical(m_tab$Intercept, c("point(0)", "point(1)"))

  # Same for prior_aux on an already-present auxiliary-bearing family.
  fw <- RoBSA(Surv(time, status) ~ 1, d, distributions = "weibull-aft",
              prior_intercept = W(0), prior_aux = W(1))
  gw <- update(fw, distribution = "weibull-aft", prior_aux = W(2))
  expect_false(isTRUE(all.equal(gw$table$logml[1L], gw$table$logml[2L])))
  mw <- summary(gw, type = "models", parameters = TRUE)
  expect_identical(mw$Auxiliary, c("point(1)", "point(2)"))

  # Appending a model with a different slope or nested formula never relabels earlier models,
  # and works in compact save = "min" storage too.
  old <- RoBSA.options()
  on.exit(do.call(RoBSA.options, old), add = TRUE)
  RoBSA.options(check_scaling = FALSE)
  f1 <- RoBSA(Surv(time, status) ~ x, d, distributions = "exp-aft",
              priors = list(intercept = E(0), x = prior("point", list(.4))), test_predictors = FALSE)
  f2 <- update(f1, distribution = "exp-aft",
               priors = list(intercept = E(1), x = prior("point", list(-.6))))
  f3 <- update(f2, distribution = "exp-aft", formula = Surv(time, status) ~ 1,
               priors = list(intercept = E(-2)))
  m3 <- summary(f3, type = "models", parameters = TRUE)
  expect_identical(m3$Intercept, c("point(0)", "point(1)", "point(-2)"))
  expect_identical(m3[["prior:x"]], c("point(0.4)", "point(-0.6)", "None"))
  f3_min <- update(f3, save = "min")
  m3_min <- summary(f3_min, type = "models", parameters = TRUE)
  expect_identical(m3_min$Intercept, c("point(0)", "point(1)", "point(-2)"))
  expect_identical(m3_min[["prior:x"]], c("point(0.4)", "point(-0.6)", "None"))

  # Replacement isotropic Normal factor templates in update() inherit existing factor coding
  # without becoming explicit contrast declarations, while incompatible non-Normal templates still fail.
  dg <- d
  dg$g <- factor(rep(c("A", "B"), length.out = nrow(dg)))
  g_fit <- RoBSA(
    Surv(time, status) ~ g, dg, distributions = "exp-aft", test_predictors = FALSE,
    prior_intercept = E(0), rescale_data = TRUE,
    chains = 1L, sample = 80L, burnin = 60L, adapt = 200L,
    autofit = FALSE, seed = 12L, convergence_checks = NULL
  )
  templ <- prior_factor("normal", list(0, 0.35))
  g_add <- update(g_fit, distribution = "exp-aft", prior_factor_alt = templ)
  expect_identical(g_add$plan$design$contrast[["g"]], "treatment")
  expect_identical(g_add$plan$component_priors[[2L]]$g$parameters$sd, 0.35)
  g_add_null <- update(g_fit, distribution = "exp-aft", test_predictors = TRUE,
                       prior_factor_null = prior_factor("normal", list(0, 0.2)))
  expect_identical(g_add_null$plan$design$contrast[["g"]], "treatment")
  expect_error(
    update(g_fit, distribution = "exp-aft",
           prior_factor_alt = prior_factor("cauchy", list(0, 0.5), contrast = "independent")),
    class = "RoBSA_contrast_error"
  )

  # coef.RoBSA() preserves genuine 'mu_' prefixes in factor names (full and compact storage)
  # while stripping the internal 'mu_' prefix from scalar numeric covariates.
  dm <- data.frame(
    time = 1:8, status = 1,
    arm = factor(rep(c("A", "B"), 4)),
    mu_arm = factor(rep(c("A", "B"), each = 4)),
    mu_x = seq(-1, 1, length.out = 8)
  )
  pt <- function(v) prior("point", list(v))
  fm <- RoBSA(
    Surv(time, status) ~ arm + mu_arm + mu_x, dm,
    distributions = "exp-aft",
    priors = list(intercept = E(0), arm = pt(0.25), mu_arm = pt(-0.75), mu_x = pt(0.5)),
    test_predictors = FALSE
  )
  cf <- coef(fm)
  expect_identical(names(cf), c("arm[A]", "arm[B]", "mu_arm[A]", "mu_arm[B]", "mu_x"))
  expect_equal(unname(cf["mu_arm[B]"]), -0.75)
  expect_equal(unname(cf["mu_x"]), 0.5)
  fm_min <- update(fm, save = "min")
  expect_identical(coef(fm_min), cf)

  # summary(..., exp = TRUE) appends exp(mean) and exp(q...) columns for both ensemble
  # and individual summaries (including compact save = "min"), with NA for aux parameters.
  f_aux <- RoBSA(Surv(time, status) ~ x, d, distributions = c("exp-aft", "weibull-aft"),
                 priors = list(intercept = list("exp-aft" = pt(0.5), "weibull-aft" = pt(0.2)),
                               aux = list("weibull-aft" = pt(1.5)), x = pt(0.4)),
                 test_predictors = FALSE)
  s_exp <- summary(f_aux, exp = TRUE)
  expect_true(all(c("mean", "exp(mean)", "exp(q0.025)", "exp(q0.5)", "exp(q0.975)") %in% names(s_exp$estimates)))
  x_row <- s_exp$estimates$parameter == "mu_x"
  aux_row <- s_exp$estimates$parameter == "aux"
  expect_equal(s_exp$estimates[["exp(mean)"]][x_row], exp(s_exp$estimates$mean[x_row]))
  expect_true(all(is.na(s_exp$estimates[["exp(mean)"]][aux_row])))
  s_ind_exp <- summary(f_aux, type = "individual", exp = TRUE)
  expect_true(all(c("mean", "exp(mean)", "exp(q0.025)", "exp(q0.5)", "exp(q0.975)") %in% names(s_ind_exp)))
  expect_equal(s_ind_exp[["exp(mean)"]][s_ind_exp$parameter != "aux"],
               exp(s_ind_exp$mean[s_ind_exp$parameter != "aux"]))
  expect_true(all(is.na(s_ind_exp[["exp(mean)"]][s_ind_exp$parameter == "aux"])))
  f_aux_min <- update(f_aux, save = "min")
  expect_identical(summary(f_aux_min, exp = TRUE)$estimates, s_exp$estimates)
  expect_identical(summary(f_aux_min, type = "individual", exp = TRUE), s_ind_exp)

  # Hex dash patterns and wrapping integer line types render cleanly in both base and ggplot.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(g_fit, "g", prior = TRUE, dots_prior = list(lty = "44", lwd = 2)), "RoBSA_plot")
  expect_s3_class(plot(g_fit, "g", prior = TRUE, dots_prior = list(lty = 7, lwd = 2)), "RoBSA_plot")
  gg_hex <- plot(g_fit, "g", prior = TRUE, plot_type = "ggplot", dots_prior = list(lty = "22", lwd = 1.5))
  expect_s3_class(gg_hex, "ggplot")
  gg_num <- plot(g_fit, "g", prior = TRUE, plot_type = "ggplot", dots_prior = list(lty = 7, lwd = 1.5))
  expect_s3_class(gg_num, "ggplot")
  expect_silent(print(gg_hex))
  expect_silent(print(gg_num))
})

test_that("seeded retries advance deterministically, stale convergence warnings clear, and parallel warning order matches serial", {
  old <- RoBSA.options()
  on.exit(do.call(RoBSA.options, old), add = TRUE)
  RoBSA.options(max_cores = 2L)
  d <- .toy()

  # Seeded retries advance component seeds deterministically while remaining reproducible.
  strict <- set_convergence_checks(min_ESS = 1e9, remove_failed = TRUE)
  f_fail <- suppressWarnings(RoBSA(
    Surv(time, status) ~ 1, d, distributions = c("exp-aft", "lnorm-aft"),
    chains = 1L, sample = 60L, burnin = 40L, adapt = 200L,
    seed = 29L, autofit = FALSE, parallel = TRUE, convergence_checks = strict
  ))
  r1 <- suppressWarnings(update(f_fail, refit_failed = TRUE))
  r1_again <- suppressWarnings(update(f_fail, refit_failed = TRUE))
  r2 <- suppressWarnings(update(r1, refit_failed = TRUE))
  expect_identical(as.matrix(r1$components[[1L]]$fit$population),
                   as.matrix(r1_again$components[[1L]]$fit$population))
  expect_false(identical(as.matrix(r1$components[[1L]]$fit$population),
                         as.matrix(f_fail$components[[1L]]$fit$population)))
  expect_false(identical(as.matrix(r2$components[[1L]]$fit$population),
                         as.matrix(r1$components[[1L]]$fit$population)))

  # Reassessing with relaxed checks clears stale convergence warnings from check_RoBSA().
  relaxed <- update(f_fail, convergence_checks = NULL, refit_failed = FALSE)
  expect_silent(expect_null(check_RoBSA(relaxed)))

  # Backend adaptation warnings are captured and surfaced by check_RoBSA().
  f_adapt <- suppressWarnings(RoBSA(
    Surv(time, status) ~ 1, d, distributions = "lnorm-aft",
    chains = 1L, sample = 60L, burnin = 40L, adapt = 1L,
    seed = 21L, autofit = FALSE, convergence_checks = NULL
  ))
  expect_warning(msgs <- check_RoBSA(f_adapt), class = "RoBSA_check_warning")
  expect_true(any(grepl("adapt", msgs, ignore.case = TRUE)))

  # Exact + sampled parallel warning forwarding preserves model order (1, 2, 3).
  bad_exact <- list(
    intercept = list("exp-aft" = prior("normal", list(0, 5)),
                     "weibull-aft" = prior("point", list(-1e6)),
                     "lnorm-aft" = prior("normal", list(0, 5))),
    aux = list("weibull-aft" = prior("point", list(100)),
               "lnorm-aft" = prior("normal", list(0, 1), list(0, Inf)))
  )
  capture_order <- function(par) {
    models <- integer()
    withCallingHandlers(
      RoBSA(Surv(time, status) ~ 1, d, distributions = c("exp-aft", "weibull-aft", "lnorm-aft"),
            priors = bad_exact, chains = 1L, sample = 60L, burnin = 40L, adapt = 200L,
            seed = 19L, autofit = FALSE, parallel = par, convergence_checks = strict),
      warning = function(w) {
        if (!is.null(w$model)) models <<- c(models, as.integer(w$model))
        invokeRestart("muffleWarning")
      }
    )
    models
  }
  expect_identical(capture_order(TRUE), capture_order(FALSE))
})

test_that("outer PSOCK pool matches serial fitting identically and respects max_cores", {
  old <- RoBSA.options()
  on.exit(do.call(RoBSA.options, old), add = TRUE)
  expect_true(is.integer(old$max_cores) && old$max_cores >= 1L)

  RoBSA.options(max_cores = 2L)
  d <- .toy()
  serial <- RoBSA(Surv(time, status) ~ x, d, distributions = c("exp-aft", "lnorm-aft"),
                  rescale_data = TRUE, chains = 2L, sample = 120L, burnin = 80L,
                  adapt = 300L, seed = 29L, autofit = FALSE, parallel = FALSE,
                  convergence_checks = NULL)
  workers <- RoBSA(Surv(time, status) ~ x, d, distributions = c("exp-aft", "lnorm-aft"),
                   rescale_data = TRUE, chains = 2L, sample = 120L, burnin = 80L,
                   adapt = 300L, seed = 29L, autofit = FALSE, parallel = TRUE,
                   convergence_checks = NULL)

  expect_identical(workers$table$logml, serial$table$logml)
  expect_identical(as.matrix(survival_samples(workers)), as.matrix(survival_samples(serial)))

  # Parallel warning forwarding matches serial warning class for every failing model.
  strict <- set_convergence_checks(min_ESS = 1e9, remove_failed = TRUE)
  caught <- list()
  w_fail <- withCallingHandlers(
    RoBSA(Surv(time, status) ~ 1, d, distributions = c("exp-aft", "lnorm-aft"),
          chains = 1L, sample = 60L, burnin = 40L, adapt = 200L,
          seed = 19L, autofit = FALSE, parallel = TRUE,
          convergence_checks = strict),
    warning = function(w) {
      caught <<- c(caught, list(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(length(caught), 2L)
  expect_true(all(vapply(caught, inherits, logical(1), "RoBSA_convergence_warning")))
  expect_identical(w_fail$table$status, c("failed", "failed"))
  # Retrying both failed models via update() uses the pool cleanly.
  retried <- update(w_fail, sample = 80L, convergence_checks = NULL, refit_failed = TRUE)
  expect_identical(retried$table$status, c("sampled", "sampled"))
  relaxed <- update(w_fail, convergence_checks = NULL, refit_failed = FALSE)
  expect_identical(relaxed$table$status, c("sampled", "sampled"))
})

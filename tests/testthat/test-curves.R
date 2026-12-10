# Dose-response curves of the stressors alone, ray designs and the contrasts
# estimated from the curves (concentration addition and Bliss independence).

test_that("each curve family recovers the curve that generated the data", {
  dose <- c(1, 3, 10, 30, 100)
  u <- log(dose)
  ll3 <- 0.2 + 0.8 / (1 + (dose / 10)^2)
  fit <- fit_curve(matrix(ll3, nrow = 1), u, "log-logistic-lower")
  expect_equal(unname(fit[1, ]), c(2 * log(10), -2, 0.2), tolerance = 1e-6)
  # Without a lower limit the curve misses the plateau
  fit2 <- fit_curve(matrix(ll3, nrow = 1), u, "log-logistic")
  expect_gt(max(abs(curve_response(fit2, dose[[5L]]) - ll3[[5L]])), 0.05)
  # Weibull (type 1, as W1.2 in drc): w = exp(-(x / e)^b)
  w1 <- exp(-(dose / 20)^0.8)
  fitw <- fit_curve(matrix(w1, nrow = 1), u, "weibull")
  expect_equal(unname(fitw[1, 1:2]), c(0.8 * log(20), -0.8), tolerance = 1e-6)
  expect_equal(unname(fitw[1, 3]), 0)
  w3 <- 0.1 + 0.9 * exp(-(dose / 20)^0.8)
  fitw3 <- fit_curve(matrix(w3, nrow = 1), u, "weibull-lower")
  expect_equal(unname(fitw3[1, ]), c(0.8 * log(20), -0.8, 0.1), tolerance = 1e-5)
  # Rows are fitted separately and agree with nls()
  set.seed(4)
  noisy <- rbind(ll3 + stats::rnorm(5, 0, 0.02), ll3 + stats::rnorm(5, 0, 0.02))
  fits <- fit_curve(noisy, u, "log-logistic-lower")
  ref <- stats::nls(y ~ c + (1 - c) * stats::plogis(a + b * u),
                    data = data.frame(y = noisy[2, ], u = u),
                    start = list(a = 4.6, b = -2, c = 0.2))
  expect_equal(unname(fits[2, ]), unname(stats::coef(ref)), tolerance = 1e-4)
})

test_that("the dose of a curve inverts its response", {
  cv <- cbind(alpha = c(4, 3), beta = c(-2, -1.5), lower = c(0, 0.3))
  for (family in curve_families()) {
    w <- curve_response(cv, 7, family)
    expect_equal(curve_dose(cv, w, family), c(7, 7), tolerance = 1e-8)
  }
  # Below the lower limit, and with a curve that does not decrease, no dose
  expect_equal(curve_dose(cv, c(0.2, 0.2), "log-logistic-lower"), c(curve_dose(cv[1, , drop = FALSE], 0.2, "log-logistic-lower"), Inf))
  expect_equal(curve_dose(cbind(alpha = 1, beta = 0.5, lower = 0), 0.5), Inf)
})

test_that("concentration addition with lower limits counts only the stressors that reach w", {
  a <- cbind(alpha = 2 * log(10), beta = -2, lower = 0)
  b <- cbind(alpha = 1.5 * log(40), beta = -1.5, lower = 0.6)
  # Below 0.6 only a contributes: CA equals a's curve at its own dose
  w <- ca_expected(list(a, b), c(40, 1e6), "log-logistic-lower")
  expect_lt(w, 0.6)
  equation <- function(v) 40 / curve_dose(a, v, "log-logistic-lower") +
    1e6 / curve_dose(b, v, "log-logistic-lower") - 1
  expect_equal(w, stats::uniroot(equation, c(1e-6, 0.999), tol = 1e-12)$root, tolerance = 1e-6)
  # Without lower limits the result is that of the two-parameter curves
  b0 <- b
  b0[, 3] <- 0
  expect_equal(ca_expected(list(a, b0), c(5, 20), "log-logistic-lower"),
               ca_expected(list(a[, 1:2, drop = FALSE], b0[, 1:2, drop = FALSE]), c(5, 20)),
               tolerance = 1e-10)
  # A sham mixture of a Weibull curve with itself is the curve at the summed dose
  wb <- cbind(alpha = 0.8 * log(20), beta = -0.8, lower = 0.1)
  expect_equal(ca_expected(list(wb, wb), c(3, 4), "weibull-lower"),
               curve_response(wb, 7, "weibull-lower"), tolerance = 1e-8)
  # Bliss independence from the curves: the product of the responses
  expect_equal(bl_expected(list(a, b), c(5, 20), "log-logistic-lower"),
               curve_response(a, 5, "log-logistic-lower") * curve_response(b, 20, "log-logistic-lower"))
})

test_that("describe_design() finds fixed-ratio rays and the sets that curves identify", {
  d <- ray_mixture()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  expect_equal(nrow(des$rays), 3L)
  expect_equal(des$rays$proportions, c("25:75", "50:50", "75:25"))
  expect_equal(des$rays$n_doses, c(3L, 3L, 3L))
  expect_equal(des$rays$doses, rep("12-75", 3L))
  expect_equal(des$rays$n_from_cells, c(0L, 0L, 0L))
  expect_equal(des$rays$n_from_curves, c(3L, 3L, 3L))
  expect_true(all(!des$sets$net_identifiable & des$sets$curve_identifiable))
  expect_setequal(des$sets$ray, c("R1", "R2", "R3"))
  # Not a problem: the curves identify the sets; the absent combinations are
  # explained by the rays
  expect_false(any(des$checks$severity == "problem"))
  expect_match(des$checks$message[des$checks$check == "rays"],
               "3 fixed-ratio rays of a:b \\(25:75, 50:50, 75:25\\), each at 3 doses")
  expect_false("missing_combinations" %in% des$checks$check)
  # A ray design is analysed from the curves, not as a surface
  expect_false("gradients" %in% des$checks$check)
  expect_match(des$checks$message[des$checks$check == "identifiable_sets"],
               "^No combination has each stressor tested alone")
  expect_output(print(des), "9 more from dose-response curves")
  expect_output(print(des), "Rays: 3 fixed-ratio mixture\\(s\\) of a:b")
  # A factorial has no rays, and its sets need the cells
  f <- describe_design(ca_factorial(), c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  expect_equal(nrow(f$rays), 0L)
  expect_true(all(is.na(f$sets$ray)))
  expect_true(all(f$sets$net_identifiable & f$sets$curve_identifiable))
  # Two-level factorials cannot have curves
  g <- describe_design(two_by_two_gaussian(), c("a", "b"), control = c(a = "0", b = "0"))
  expect_false(any(g$sets$curve_identifiable))
  # Levels that are not numbers cannot have curves
  txt <- d
  txt$a <- paste0("dose", txt$a)
  t_des <- describe_design(txt, c("a", "b"), control = c(a = "dose0", b = "0"), unit = "id")
  expect_false(any(t_des$sets$curve_identifiable))
  expect_equal(nrow(t_des$rays), 0L)
  expect_true(any(t_des$checks$severity == "problem"))
})

test_that("sets without each stressor alone are estimated from curves under CA and BL", {
  d <- ray_mixture()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "BL", "CA"), inference = "delta")
  e <- est$estimates
  expect_false("AD" %in% e$null_model)
  expect_true(all(e$expected_from == "curves"))
  int <- e[e$component == "interaction", ]
  expect_equal(nrow(int), 18L)
  expect_true(all(int$status == "ok"))
  # The data follow CA: its interactions are near zero; BL departs from it
  ca <- int[int$null_model == "CA", ]
  expect_true(all(abs(ca$estimate) < 0.01))
  expect_gt(max(abs(int$estimate[int$null_model == "BL"])), 0.03)
  # By hand: curves fitted to the relative means of the doses alone
  mu <- tapply(d$y, paste(d$a, d$b), mean)
  w <- mu / mu[["0 0"]]
  curve_a <- fit_curve(matrix(w[paste(c(2.5, 5, 10, 20, 40), 0)], nrow = 1),
                       log(c(2.5, 5, 10, 20, 40)))
  curve_b <- fit_curve(matrix(w[paste(0, c(10, 20, 40, 80, 160))], nrow = 1),
                       log(c(10, 20, 40, 80, 160)))
  first <- int[int$null_model == "BL", ][1L, ]
  xa <- as.numeric(sub("a=([0-9.]+).*", "\\1", first$levels))
  xb <- as.numeric(sub(".*b=([0-9.]+)", "\\1", first$levels))
  bl_hand <- w[[paste(xa, xb)]] - curve_response(curve_a, xa) * curve_response(curve_b, xb)
  expect_equal(first$estimate, bl_hand, tolerance = 1e-6)
  single <- e[e$null_model == "BL" & e$component == "single" & e$set_id == first$set_id &
                e$stressor == "a", ]
  expect_equal(single$estimate, curve_response(curve_a, xa) - 1, tolerance = 1e-6)
  # The simulation agrees with the delta method
  sim <- estimate_interactions(fit, null_models = "CA", n_sim = 2000, seed = 3)
  sim_int <- sim$estimates[sim$estimates$component == "interaction", ]
  expect_equal(sim_int$estimate, ca$estimate, tolerance = 1e-6)
  expect_equal(sim_int$se, ca$se, tolerance = 0.15)
  # Without CA or BL there is nothing to estimate in these sets
  ad <- estimate_interactions(fit, null_models = "AD", inference = "delta")
  expect_equal(nrow(ad$estimates), 0L)
  # The print and the report say where the expectations came from
  expect_output(print(est), "Dose-response curves: two-parameter log-logistic")
  rep <- report_interactions(est)
  expect_match(paste(rep$methods, collapse = " "), "ray design")
  expect_match(paste(rep$methods, collapse = " "),
               "under BL for the 9 combination\\(s\\) without each stressor tested alone")
})

test_that("BL uses the cells where the design has them, and the curves elsewhere", {
  d <- ray_mixture(matching = TRUE)
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  expect_equal(sum(des$sets$net_identifiable), 2L)
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "BL", "CA"), inference = "delta")
  int <- est$estimates[est$estimates$component == "interaction", ]
  net_sets <- des$sets$set_id[des$sets$net_identifiable]
  expect_setequal(int$set_id[int$null_model == "AD"], net_sets)
  bl <- int[int$null_model == "BL", ]
  expect_equal(bl$expected_from[bl$set_id %in% net_sets], c("cells", "cells"))
  expect_true(all(bl$expected_from[!bl$set_id %in% net_sets] == "curves"))
  expect_true(all(int$expected_from[int$null_model == "CA"] == "curves"))
  expect_true(all(int$expected_from[int$null_model == "AD"] == "cells"))
  # In those two sets BL is the observed Bliss interaction of the cells
  mu <- tapply(d$y, paste(d$a, d$b), mean)
  w <- mu / mu[["0 0"]]
  at10 <- bl[bl$levels == "a=10 | b=10", ]
  expect_equal(at10$estimate, w[["10 10"]] - w[["10 0"]] * w[["0 10"]], tolerance = 1e-6)
})

test_that("a curve with a lower limit follows a plateau that a two-parameter one misses", {
  d <- ray_mixture(lower = 0.3)
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  two <- estimate_interactions(fit, null_models = "CA", inference = "delta")
  three <- estimate_interactions(fit, null_models = "CA", inference = "delta",
                                 curve = "log-logistic-lower")
  int2 <- two$estimates[two$estimates$component == "interaction", ]
  int3 <- three$estimates[three$estimates$component == "interaction", ]
  expect_true(all(abs(int3$estimate) < 0.01))
  expect_gt(max(abs(int2$estimate)), 0.03)
  expect_equal(three$settings$curve, "log-logistic-lower")
  expect_output(print(three), "three-parameter log-logistic \\(with a lower limit\\)")
  dec <- report_interactions(three)$decisions
  expect_equal(dec$value[dec$argument == "curve"], "log-logistic-lower")
  # The curve family is checked
  expect_error(estimate_interactions(fit, null_models = "CA", curve = "probit"),
               class = "must_error_input")
})

test_that("a curve with a lower limit needs three doses alone", {
  d <- ca_factorial(a = c(0, 1, 4), b = c(0, 2, 10))
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = "CA", inference = "delta",
                               curve = "weibull-lower")
  int <- est$estimates[est$estimates$component == "interaction", ]
  expect_true(all(int$status == "not_defined"))
  expect_match(int$reason[[1L]], "three-parameter Weibull .* needs at least three doses of 'a' alone")
})

test_that("a curve evaluated beyond the doses tested alone is noted", {
  d <- ray_mixture()
  # A mixture with more of b than was ever tested alone
  extra <- data.frame(a = 1, b = 400, w = NA)
  extra <- extra[rep(1, 4), ]
  extra$y <- c(8, 9, 10, 11)
  extra$id <- max(d$id) + 1:4
  d2 <- rbind(d, extra)
  des <- describe_design(d2, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d2, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = "BL", inference = "delta")
  e <- est$estimates
  far <- e[e$levels == "a=1 | b=400" & e$component %in% c("interaction", "expected"), ]
  expect_true(all(grepl("curve_extrapolated", far$note)))
  single_b <- e[e$levels == "a=1 | b=400" & e$component == "single", ]
  expect_equal(grepl("curve_extrapolated", single_b$note), c(TRUE, TRUE))
  inside <- e[e$levels == "a=7.5 | b=22.5" & e$component == "interaction", ]
  expect_false(grepl("curve_extrapolated", inside$note))
})

test_that("designs described before the curves keep working", {
  d <- ray_mixture(matching = TRUE)
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  fit$design$sets$curve_identifiable <- NULL
  fit$design$rays <- NULL
  est <- estimate_interactions(fit, null_models = c("BL", "CA"), inference = "delta")
  expect_equal(length(unique(est$estimates$set_id)), 2L)
})

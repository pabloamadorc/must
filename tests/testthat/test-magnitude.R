# Interactions of a 2 x 2 Gaussian factorial with known cell means.
magnitude_fixture <- function(margin = NULL, inference = "simulation", ...) {
  d <- two_by_two_gaussian()
  design <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", design, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, seed = 1, quiet = TRUE)
  estimate_interactions(fit, null_models = c("AD", "MU"), margin = margin,
                        inference = inference, n_sim = 4000, seed = 3, ...)
}

net_rows <- function(est) {
  e <- est$estimates
  e[e$component == "interaction" & e$estimand == "net", , drop = FALSE]
}

test_that("the relative deviation comes with its standard error, resolution and min_margin", {
  for (inference in c("simulation", "delta")) {
    est <- magnitude_fixture(inference = inference)
    int <- net_rows(est)
    expect_true(all(c("relative_se", "resolution", "min_margin") %in% names(int)))
    expect_true(all(is.finite(int$relative_se) & int$relative_se > 0))
    # The resolution is the half-width of the interval of the relative deviation.
    expect_equal(int$resolution, (int$relative_upper - int$relative_lower) / 2)
    # min_margin is the bound of the 90% interval farthest from zero.
    expect_true(all(int$min_margin >= abs(int$relative)))
    expect_true(all(int$min_margin <= pmax(abs(int$relative_lower), abs(int$relative_upper))))
    # Rows other than interactions have none.
    other <- est$estimates[est$estimates$component != "interaction", ]
    expect_true(all(is.na(other$min_margin)))
  }
  # With the delta method, exactly |relative| + t(0.95, df) se.
  est <- magnitude_fixture(inference = "delta")
  int <- net_rows(est)
  expect_equal(int$min_margin, abs(int$relative) + stats::qt(0.95, int$df) * int$relative_se)
  expect_equal(int$resolution, stats::qt(0.975, int$df) * int$relative_se)
})

test_that("min_margin agrees with the verdicts of the test of equivalence", {
  est <- magnitude_fixture(inference = "delta")
  int <- net_rows(est)
  # Margins a little wider than min_margin are met, a little narrower are not.
  wide <- magnitude_fixture(margin = max(int$min_margin) * 1.2, inference = "delta")
  expect_true(all(net_rows(wide)$p_equivalence < 0.05))
  narrow <- magnitude_fixture(margin = min(int$min_margin) * 0.8, inference = "delta")
  expect_true(all(net_rows(narrow)$p_equivalence > 0.05))
})

test_that("averages over times get min_margin from their own interval", {
  d <- repeated_counts()
  design <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "tank",
                            time = "day")
  fit <- fit_responses(d, "count", design, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, seed = 1, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = "MU", n_sim = 2000, seed = 4)
  int <- net_rows(est)
  overall <- int[int$time == "overall", ]
  expect_equal(nrow(overall), 1L)
  expect_true(is.finite(overall$min_margin) && is.finite(overall$relative_se))
  expect_equal(overall$resolution, (overall$relative_upper - overall$relative_lower) / 2)
  expect_lt(overall$resolution, max(int$resolution[int$time != "overall"]))
})

test_that("design_analysis() gives the power and the errors of Gelman and Carlin", {
  # Against closed forms for the normal distribution and a t with 10 df.
  e <- design_errors(D = 1, se = 1, df = Inf, alpha = 0.05)
  z <- stats::qnorm(0.975)
  power <- stats::pnorm(1 - z) + stats::pnorm(-z - 1)
  expect_equal(e$power, power)
  expect_equal(e$wrong_sign, stats::pnorm(-z - 1) / power)
  # E(|D + Z| ; significant) / (D power), by numerical integration.
  f <- function(x) abs(x) * stats::dnorm(x - 1)
  expected <- stats::integrate(f, z, Inf)$value + stats::integrate(f, -Inf, -z)$value
  expect_equal(e$exaggeration, expected / power, tolerance = 1e-6)
  t10 <- design_errors(D = 0.3, se = 0.2, df = 10, alpha = 0.05)
  crit <- stats::qt(0.975, 10)
  g <- function(x) abs(0.3 + 0.2 * x) * stats::dt(x, 10)
  num <- stats::integrate(g, crit - 1.5, Inf)$value + stats::integrate(g, -Inf, -crit - 1.5)$value
  expect_equal(t10$power, stats::pt(crit - 1.5, 10, lower.tail = FALSE) + stats::pt(-crit - 1.5, 10))
  expect_equal(t10$exaggeration, num / (0.3 * t10$power), tolerance = 1e-6)
  # A precise design neither exaggerates nor errs in sign.
  sharp <- design_errors(D = 1, se = 0.01, df = 20, alpha = 0.05)
  expect_equal(sharp$power, 1)
  expect_equal(sharp$exaggeration, 1, tolerance = 1e-6)
  expect_lt(sharp$wrong_sign, 1e-12)
  # Without a mean of the t distribution, no exaggeration.
  expect_true(is.na(design_errors(D = 1, se = 1, df = 1, alpha = 0.05)$exaggeration))
  expect_true(is.na(design_errors(D = 1, se = NA, df = 5, alpha = 0.05)$power))

  est <- magnitude_fixture(margin = 0.25)
  da <- design_analysis(est)
  expect_equal(nrow(da), nrow(net_rows(est)) + 0L)
  expect_true(all(da$plausible == 0.25))
  expect_true(all(da$power > 0 & da$power <= 1))
  expect_true(all(da$exaggeration > 1 - 1e-8))
  expect_equal(da$low_power, da$power < 0.5)
  # A smaller plausible deviation means less power and more exaggeration.
  small <- design_analysis(est, plausible = 0.05)
  expect_true(all(small$power < da$power))
  expect_true(all(small$exaggeration > da$exaggeration))
  expect_error(design_analysis(magnitude_fixture()), "`plausible` has no default",
               class = "must_error_input")
  expect_error(design_analysis(est, plausible = -0.1), class = "must_error_input")
  expect_error(design_analysis(data.frame()), "estimate_interactions", class = "must_error_input")
})

test_that("effect_sizes() gives every interaction with yi, vi and selection-adjusted intervals", {
  est <- magnitude_fixture(margin = 0.25)
  es <- effect_sizes(est)
  int <- est$estimates[est$estimates$component == "interaction", ]
  expect_equal(nrow(es), nrow(int))
  expect_equal(es$yi, int$relative)
  expect_equal(es$vi, int$relative_se^2)
  expect_true(all(c("min_units", "verdict", "detected", "fcr_level", "fcr_lower",
                    "fcr_upper", "resolution", "min_margin") %in% names(es)))
  expect_true(all(es$min_units == 5L))
  # Every interaction of one family detected: the level stays at 95%.
  detected <- es$detected %in% TRUE
  expect_true(all(es$fcr_level[detected] == 0.95))
  expect_true(all(is.na(es$fcr_level[!detected])))
  # With R of m detected, the level is 1 - R alpha / m.
  fcr <- fcr_intervals(data.frame(response = "y", null_model = "AD", estimand = "net",
                                  time = NA, relative = c(0.5, 0.1, 0.02, 0.4),
                                  relative_se = 0.1, df = 12,
                                  detected = c(TRUE, FALSE, FALSE, TRUE)),
                       tested = rep(TRUE, 4), alpha = 0.05)
  expect_equal(fcr$level, c(1 - 2 * 0.05 / 4, NA, NA, 1 - 2 * 0.05 / 4))
  crit <- stats::qt(1 - 0.025 / 2, 12)
  expect_equal(fcr$lower[[1L]], 0.5 - crit * 0.1)
  expect_equal(fcr$upper[[4L]], 0.4 + crit * 0.1)
  # Without a margin, no verdict.
  expect_false("verdict" %in% names(effect_sizes(magnitude_fixture())))
})

test_that("the summary lists every interaction by its magnitude, in the order of the design", {
  d <- three_way_gaussian()
  design <- describe_design(d, c("n", "s", "f"), control = c(n = "0", s = "0", f = "0"),
                            unit = "id")
  fit <- fit_responses(d, "y", design, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, seed = 1, quiet = TRUE)
  est <- estimate_interactions(fit, n_sim = 1000, seed = 5)
  sm <- summary(est)
  # All the net interactions tested, not only those detected.
  expect_equal(nrow(sm$deviations), 4L)
  expect_identical(sm$deviations$set_id, unique(est$design$sets$set_id))
  out <- capture.output(print(sm))
  expect_true(any(grepl("Net interactions, in the order of the design (4)", out, fixed = TRUE)))
  expect_true(any(grepl("Resolution: the intervals spanned", out, fixed = TRUE)))
  expect_true(any(grepl("median of `min_margin`", paste(out, collapse = " "), fixed = TRUE)))
})

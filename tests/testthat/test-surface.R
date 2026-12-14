# Response surfaces over two stressor gradients: the model of fit_surfaces(),
# the interactions of estimate_surfaces() and the simulations of
# simulate_surfaces().

surface_jars <- function(seed = 1, reps = 2, interaction = 0.002) {
  jars <- expand.grid(temperature = c(0, 2, 4, 6, 8), copper = c(0, 5, 10, 20, 40),
                      jar = seq_len(reps))
  withr::with_seed(seed, {
    jars$biomass <- stats::rgamma(nrow(jars), shape = 25,
      scale = 100 * exp(-0.06 * jars$temperature - 0.02 * jars$copper -
                          interaction * jars$temperature * jars$copper) / 25)
  })
  jars
}

surface_design <- function(jars, ...) {
  describe_design(jars, c("temperature", "copper"),
                  control = c(temperature = "0", copper = "0"), ...)
}

gamma_only <- list(gamma = stats::Gamma("log"))

test_that("surface quantities equal the contrasts of estimate_interactions()", {
  w <- contrast_weights(2L)
  withr::with_seed(3, {
    M <- matrix(stats::runif(40, 0.2, 1.5), ncol = 4)
  })
  M[2L, 2L] <- 0
  for (nm in c("AD", "MU", "BL", "SAM", "DO")) {
    specs <- component_specs(nm, 2L, c("a", "b"), w)
    q <- surf_quantities(nm, M[, 1L], M[, 2L], M[, 3L], M[, 4L], shape = 3.2)
    for (sp in specs) {
      if (identical(sp$component, "expected")) next
      if (identical(nm, "SAM")) sp$shape <- 3.2
      use <- if (identical(nm, "DO")) 1:4 else which(sp$weights != 0)
      fun <- contrast_function(nm, sp, 2L, use)
      generic <- suppressWarnings(fun(M[, use, drop = FALSE]))
      mine <- switch(
        sp$component,
        single = surf_effect(nm, M[, 1L], M[, 1L + match(sp$stressor, c("a", "b"))]),
        combined = q$combined,
        interaction = q$interaction
      )
      expect_equal(mine, generic, info = paste(nm, sp$component, sp$stressor))
      if (identical(sp$component, "interaction")) {
        rel <- relative_function(nm, sp, 2L, use, fun)
        expect_equal(q$relative, suppressWarnings(rel(M[, use, drop = FALSE])), info = nm)
      }
    }
  }
  # Matrices of draws give the same values as vectors
  D <- surf_quantities("SAM", matrix(M[, 1L], 5), matrix(M[, 2L], 5), matrix(M[, 3L], 5),
                       matrix(M[, 4L], 5), shape = 3.2)
  expect_equal(as.vector(D$interaction), surf_quantities("SAM", M[, 1L], M[, 2L], M[, 3L],
                                                         M[, 4L], 3.2)$interaction)
})

test_that("fit_surfaces() builds one smooth surface per response", {
  jars <- surface_jars()
  design <- surface_design(jars)
  fit <- fit_surfaces(jars, "biomass", design, residual_checks = FALSE, quiet = TRUE)
  f <- fit$fits$biomass
  expect_s3_class(fit, "must_surface_fit")
  expect_identical(f$status, "ok")
  expect_identical(f$family, "gamma")
  expect_setequal(f$selection$family, c("gaussian", "gamma"))
  expect_match(f$formula, "ti(.s1, .s2, k = c(5, 5), bs = \"cr\")", fixed = TRUE)
  expect_match(f$formula, "s(.s1, k = 5)", fixed = TRUE)
  expect_identical(fit$settings$interaction, "smooth")
  expect_output(print(fit), "gamma \\(log\\), 50 observations")
  shrink <- fit_surfaces(jars, "biomass", design, families = gamma_only,
                         interaction = "shrink", k = list(ti = 4), residual_checks = FALSE, quiet = TRUE)
  expect_match(shrink$fits$biomass$formula, "ti(.s1, .s2, k = c(4, 4), bs = \"cs\")",
               fixed = TRUE)
  expect_output(print(shrink), "towards no interaction")
  # "shrink" pulls towards no interaction on the scale of the log link: the
  # multiplicative model's; simple addition is biased, and a warning says so
  expect_warning(
    est <- estimate_surfaces(shrink, null_models = c("AD", "MU"), n_grid = 5, n_sim = 200,
                             seed = 1),
    "not the scale of AD for 'biomass' (log link)", fixed = TRUE,
    class = "must_warning_shrink"
  )
  expect_identical(est$settings$shrink_mismatch$null_model, "AD")
  expect_output(print(est), "Note: The surfaces were fitted with `interaction = \"shrink\"`",
                fixed = TRUE)
  expect_silent(estimate_surfaces(shrink, null_models = "MU", n_grid = 5, n_sim = 200, seed = 1))
  expect_null(surf_shrink_mismatch(fit, c("AD", "MU"), NULL))
  # Counts get the negative binomial; repeated samplings of a jar a random
  # intercept
  counts <- jars
  withr::with_seed(2, counts$cells <- stats::rnbinom(nrow(counts), mu = 30, size = 5))
  fc <- fit_surfaces(counts, "cells", design, residual_checks = FALSE, quiet = TRUE)
  expect_identical(fc$fits$cells$family, "negative.binomial")
  days <- merge(jars, data.frame(day = c(0, 7)))
  days$id <- paste(days$temperature, days$copper, days$jar)
  withr::with_seed(3, {
    jar_effect <- stats::rnorm(50, 0, 0.1)[match(days$id, unique(days$id))]
    after <- days$day > 0
    days$biomass <- stats::rgamma(nrow(days), shape = 25, scale = 100 * exp(
      jar_effect - after * (0.06 * days$temperature + 0.02 * days$copper)) / 25)
  })
  timed <- surface_design(days, unit = "id", time = "day", baseline = 0)
  ft <- fit_surfaces(days, "biomass", timed, families = gamma_only, residual_checks = FALSE, quiet = TRUE)
  expect_match(ft$fits$biomass$formula, "s(.unit, bs = \"re\")", fixed = TRUE)
  expect_match(ft$fits$biomass$formula, "by = .surf", fixed = TRUE)
})

test_that("counts get the Poisson only if the negative binomial fails", {
  jars <- surface_jars()
  withr::with_seed(2, jars$cells <- stats::rnbinom(nrow(jars), mu = 30, size = 3))
  fit <- fit_surfaces(jars, "cells", surface_design(jars), residual_checks = FALSE, seed = 1,
                      quiet = TRUE)
  sel <- fit$fits$cells$selection
  expect_setequal(sel$family, c("poisson", "negative.binomial"))
  expect_identical(sel$family[sel$selected], "negative.binomial")
  expect_true(all(c("aic", "p_uniformity", "p_dispersion", "p_zero_inflation",
                    "n_tests_passed", "residuals_ok", "selected") %in% names(sel)))
  expect_true(is.na(fit$fits$cells$checks_passed))
})

test_that("residual checks need DHARMa and say how to skip them", {
  jars <- surface_jars()
  local_mocked_bindings(is_installed = function(pkg, ...) FALSE)
  expect_error(fit_surfaces(jars, "biomass", surface_design(jars), quiet = TRUE),
               "residual_checks = FALSE", class = "must_error_missing_package")
})

test_that("candidates that pass the residual checks are preferred", {
  jars <- surface_jars()
  design <- surface_design(jars)
  local_mocked_bindings(
    is_installed = function(pkg, ...) TRUE,
    surf_residual_tests = function(model, observed, trials, n_sim) {
      ok <- identical(model$family$family, "gaussian")
      list(p_uniformity = if (ok) 0.5 else 0.01, p_dispersion = 0.5,
           p_zero_inflation = 0.5, n_passed = if (ok) 3L else 2L, ok = ok, message = "")
    }
  )
  fit <- fit_surfaces(jars, "biomass", design, seed = 1, quiet = TRUE)
  sel <- fit$fits$biomass$selection
  # The gamma has the lower AIC but fails a check
  expect_lt(sel$aic[sel$family == "gamma"], sel$aic[sel$family == "gaussian"])
  expect_identical(fit$fits$biomass$family, "gaussian")
  expect_true(fit$fits$biomass$checks_passed)
  expect_equal(unname(fit$fits$biomass$residual_checks[["p_uniformity"]]), 0.5)
  expect_output(print(fit), "residual checks passed")
  # If none passes, those passing the most tests compete by AIC, flagged
  local_mocked_bindings(
    surf_residual_tests = function(model, observed, trials, n_sim) {
      list(p_uniformity = 0.01, p_dispersion = 0.5, p_zero_inflation = 0.5, n_passed = 2L,
           ok = FALSE, message = "")
    }
  )
  none <- fit_surfaces(jars, "biomass", design, seed = 1, quiet = TRUE)
  expect_false(none$fits$biomass$checks_passed)
  expect_identical(none$fits$biomass$family, "gamma")
  expect_match(none$fits$biomass$reason, "lowest AIC")
  expect_output(print(none), "no candidate passed all the residual checks")
})

test_that("an overdispersed binomial becomes quasi-binomial on the evidence available", {
  jars <- surface_jars()
  withr::with_seed(6, {
    p <- stats::rbeta(nrow(jars), 4, 4)
    jars$alive <- stats::rbinom(nrow(jars), 20, p)
  })
  jars$n <- 20
  design <- surface_design(jars)
  quick <- fit_surfaces(jars, "alive", design, trials = c(alive = "n"),
                        residual_checks = FALSE, seed = 1, quiet = TRUE)
  expect_identical(quick$fits$alive$family, "quasibinomial")
  expect_match(quick$fits$alive$reason, "overdispersed")
  # With residual checks, only if the binomial fails the dispersion test
  local_mocked_bindings(
    is_installed = function(pkg, ...) TRUE,
    surf_residual_tests = function(model, observed, trials, n_sim) {
      list(p_uniformity = 0.5, p_dispersion = 0.5, p_zero_inflation = 0.5, n_passed = 3L,
           ok = TRUE, message = "")
    }
  )
  kept <- fit_surfaces(jars, "alive", design, trials = c(alive = "n"), seed = 1, quiet = TRUE)
  expect_identical(kept$fits$alive$family, "binomial")
  local_mocked_bindings(
    surf_residual_tests = function(model, observed, trials, n_sim) {
      list(p_uniformity = 0.5, p_dispersion = 0.001, p_zero_inflation = 0.5, n_passed = 2L,
           ok = FALSE, message = "")
    }
  )
  quasi <- fit_surfaces(jars, "alive", design, trials = c(alive = "n"), seed = 1, quiet = TRUE)
  expect_identical(quasi$fits$alive$family, "quasibinomial")
  expect_true(is.na(quasi$fits$alive$checks_passed))
  expect_match(quasi$fits$alive$reason, "DHARMa dispersion test")
})

test_that("residual checks run with DHARMa when it is installed", {
  skip_if_not_installed("DHARMa")
  jars <- surface_jars()
  withr::with_seed(2, jars$cells <- stats::rnbinom(nrow(jars), mu = 30, size = 3))
  design <- surface_design(jars)
  fit <- fit_surfaces(jars, c("biomass", "cells"), design, n_sim_residuals = 250, seed = 1,
                      quiet = TRUE)
  for (r in c("biomass", "cells")) {
    sel <- fit$fits[[r]]$selection
    p <- unlist(sel[sel$converged, c("p_uniformity", "p_dispersion", "p_zero_inflation")])
    expect_true(all(is.na(p) | (p >= 0 & p <= 1)))
    expect_true(all(sel$n_tests_passed[sel$converged] %in% 0:3))
    expect_false(is.na(fit$fits[[r]]$checks_passed))
  }
  again <- fit_surfaces(jars, c("biomass", "cells"), design, n_sim_residuals = 250, seed = 1,
                        quiet = TRUE)
  expect_identical(again$fits$cells$selection, fit$fits$cells$selection)
})

test_that("responses simulated from a fitted surface model follow its family", {
  withr::local_seed(7)
  n <- 40L
  d <- data.frame(x = rep(1:4, 10))
  d$mu <- exp(1 + 0.3 * d$x)
  check <- function(model, mean, var, trials = NULL) {
    sims <- surf_simulate_responses(model, 4000, trials)
    expect_identical(dim(sims), c(n, 4000L))
    expect_equal(mean(sims[n, ]), mean, tolerance = 0.05)
    expect_equal(stats::var(sims[n, ]), var, tolerance = 0.1)
  }
  d$yg <- stats::rnorm(n, d$mu, 2)
  m <- mgcv::gam(yg ~ factor(x), data = d)
  check(m, stats::fitted(m)[[n]], m$sig2)
  d$ygam <- stats::rgamma(n, shape = 4, scale = d$mu / 4)
  m <- mgcv::gam(ygam ~ factor(x), family = stats::Gamma("log"), data = d)
  check(m, stats::fitted(m)[[n]], m$sig2 * stats::fitted(m)[[n]]^2)
  d$yp <- stats::rpois(n, d$mu)
  m <- mgcv::gam(yp ~ factor(x), family = stats::poisson(), data = d)
  check(m, stats::fitted(m)[[n]], stats::fitted(m)[[n]])
  d$ynb <- stats::rnbinom(n, mu = d$mu, size = 3)
  m <- mgcv::gam(ynb ~ factor(x), family = mgcv::nb(), data = d)
  theta <- m$family$getTheta(TRUE)
  mu <- stats::fitted(m)[[n]]
  check(m, mu, mu + mu^2 / theta)
  d$trials <- 20
  d$s <- stats::rbinom(n, 20, stats::plogis(-1 + 0.4 * d$x))
  m <- mgcv::gam(cbind(s, trials - s) ~ factor(x), family = stats::binomial(), data = d)
  p <- stats::fitted(m)[[n]]
  check(m, 20 * p, 20 * p * (1 - p), trials = d$trials)
  m <- mgcv::gam(cbind(s, trials - s) ~ factor(x), family = stats::quasibinomial(), data = d)
  expect_null(surf_simulate_responses(m, 10, d$trials))
})

test_that("a basis that is too small is enlarged and the model refitted", {
  d <- expand.grid(x1 = seq(0, 22, by = 2), x2 = c(0, 1, 2, 3), rep = 1:2)
  withr::with_seed(3, d$y <- 10 + 3 * sin(d$x1 / 2) + d$x2 + stats::rnorm(nrow(d), 0, 0.5))
  design <- describe_design(d, c("x1", "x2"), control = c(x1 = "0", x2 = "0"))
  gauss <- list(gaussian = stats::gaussian())
  fit <- fit_surfaces(d, "y", design, families = gauss, k = list(s = 4),
                      residual_checks = FALSE, seed = 1, quiet = TRUE)
  f <- fit$fits$y
  expect_identical(f$k_raised$smooth, "s(x1)")
  expect_identical(c(f$k_raised$from, f$k_raised$to), c(4L, 8L))
  expect_identical(f$k$s1, 8L)
  expect_match(f$formula, "s(.s1, k = 8)", fixed = TRUE)
  expect_false(any(f$k_check$too_small))
  expect_output(print(fit), "basis enlarged: s\\(x1\\) 4 -> 8")
  kept <- fit_surfaces(d, "y", design, families = gauss, k = list(s = 4), adapt_k = FALSE,
                       residual_checks = FALSE, seed = 1, quiet = TRUE)
  expect_identical(nrow(kept$fits$y$k_raised), 0L)
  expect_true(kept$fits$y$k_check$too_small[kept$fits$y$k_check$smooth == "s(x1)"])
  expect_output(print(kept), "adapt_k = TRUE")
  expect_lt(stats::AIC(f$model), stats::AIC(kept$fits$y$model))
  # The basis never exceeds the number of levels: at the limit, no refit
  local_mocked_bindings(surf_k_table = function(model) {
    data.frame(type = "s1", too_small = TRUE)
  })
  out <- surf_adapt_k(NULL, list(s1 = 5L, s2 = 5L, t1 = 5L, t2 = 5L), list(s1 = 5L, s2 = 5L),
                      TRUE, function(kk) stop("no refit expected"),
                      c(s1 = "a", s2 = "b", t1 = "c", t2 = "d"))
  expect_identical(out$k$s1, 5L)
  expect_identical(nrow(out$raised), 0L)
})

test_that("fit_surfaces() refuses designs that are not two numeric gradients", {
  jars <- surface_jars()
  design <- surface_design(jars)
  expect_error(fit_surfaces(jars, "biomass", design, interaction = "both"),
               class = "must_error_input")
  expect_error(fit_surfaces(jars, "biomass", design, k = list(s = 2)),
               class = "must_error_input")
  expect_error(fit_surfaces(jars, "biomass", design, families = stats::Gamma()),
               class = "must_error_input")
  three <- expand.grid(a = c(0, 1, 2), b = c(0, 1, 2), c = c(0, 1, 2))
  three$y <- 1
  d3 <- describe_design(three, c("a", "b", "c"), control = c(a = "0", b = "0", c = "0"))
  expect_error(fit_surfaces(three, "y", d3), "exactly two stressors", class = "must_error_input")
  two_levels <- expand.grid(a = c(0, 1), b = c(0, 1, 2, 3), r = 1:2)
  two_levels$y <- 1
  d2 <- describe_design(two_levels, c("a", "b"), control = c(a = "0", b = "0"))
  expect_error(fit_surfaces(two_levels, "y", d2), "at least three levels",
               class = "must_error_input")
  words <- expand.grid(a = c("none", "low", "high"), b = c(0, 1, 2), r = 1:2,
                       stringsAsFactors = FALSE)
  words$y <- 1
  dw <- describe_design(words, c("a", "b"), control = c(a = "none", b = "0"))
  expect_error(fit_surfaces(words, "y", dw), "numeric levels", class = "must_error_input")
})

test_that("estimate_surfaces() estimates and classifies the interaction at every point", {
  jars <- surface_jars()
  design <- surface_design(jars)
  fit <- fit_surfaces(jars, "biomass", design, families = gamma_only, interaction = "smooth",
                      residual_checks = FALSE, quiet = TRUE)
  surf <- estimate_surfaces(fit, null_models = c("AD", "MU", "DO"), n_grid = 10, n_sim = 400,
                            margin = 0.2, seed = 1)
  expect_s3_class(surf, "must_surfaces")
  g <- surf$grid
  expect_true(all(c("response", "context", "time", "temperature", "copper", "null_model",
                    "status", "estimate", "se", "lower", "upper", "p_simultaneous",
                    "relative", "code_interaction", "class", "verdict") %in% names(g)))
  # 10 x 10 points (from the control to the highest level), none left out
  # of a complete grid of combinations
  expect_identical(nrow(g), 3L * 100L)
  expect_false(any(g$status == "outside"))
  ctrl <- g$temperature == 0 | g$copper == 0
  expect_true(all(g$status[ctrl] == "control"))
  expect_true(all(g$estimate[ctrl] == 0))
  ok <- g$status == "ok"
  expect_true(all(ok[!ctrl]))
  # The band excludes zero where the simultaneous p-value is below alpha
  band <- (g$lower > 0 | g$upper < 0)[ok]
  expect_gt(mean(band == (g$p_simultaneous[ok] < 0.05)), 0.98)
  s <- surf$surfaces
  for (nm in c("AD", "MU", "DO")) {
    here <- ok & g$null_model == nm
    expect_equal(s$p_global[s$null_model == nm], min(g$p_simultaneous[here]))
  }
  expect_true(all(s$critical > stats::qnorm(0.975)))
  expect_true(all(is.na(g$class[g$null_model == "DO"])))
  expect_true(all(g$class[ok & g$null_model == "MU"] %in% c("AD", "+S", "-S", "+A", "-A")))
  # MU interaction of this surface: negative, largest at the highest levels
  mu <- s[s$null_model == "MU", ]
  expect_lt(mu$max_estimate, 0)
  expect_identical(c(mu$max_temperature, mu$max_copper), c(8, 40))
  expect_true(all(c("share_equivalent", "share_inconclusive") %in% names(s)))
  # Reproducible with a seed
  again <- estimate_surfaces(fit, null_models = c("AD", "MU", "DO"), n_grid = 10, n_sim = 400,
                             margin = 0.2, seed = 1)
  expect_identical(again$grid, surf$grid)
  expect_output(print(surf), "simultaneous 95% bands from 400 draws")
  expect_error(estimate_surfaces(fit, null_models = "CA"), "Concentration addition",
               class = "must_error_input")
  expect_error(estimate_surfaces(fit, null_models = "XX"), class = "must_error_input")
})

test_that("points far from every tested combination are left out", {
  jars <- surface_jars()
  corner <- jars[!(jars$temperature >= 6 & jars$copper >= 20), ]
  design <- surface_design(corner)
  fit <- fit_surfaces(corner, "biomass", design, families = gamma_only, residual_checks = FALSE, quiet = TRUE)
  surf <- estimate_surfaces(fit, null_models = "MU", n_grid = 10, n_sim = 200, seed = 1)
  g <- surf$grid
  expect_true(all(g$status[g$temperature > 7 & g$copper > 30] == "outside"))
  expect_true(all(g$status[g$temperature <= 4 & g$copper <= 10 & g$temperature > 0 &
                             g$copper > 0] == "ok"))
  # The default distance keeps every point of a complete grid; a small one
  # leaves out the gaps between levels
  tight <- estimate_surfaces(fit, null_models = "MU", n_grid = 10, n_sim = 200, seed = 1,
                             too_far = 0.02)
  expect_gt(sum(tight$grid$status == "outside"), sum(g$status == "outside"))
  # Distances in the unit square of the two gradients
  expect_true(surf_too_far(0.5, 0.5, 0, 0, c(0, 1), c(0, 1), 0.70))
  expect_false(surf_too_far(0.5, 0.5, 0, 0, c(0, 1), c(0, 1), 0.71))
  expect_false(surf_too_far(5, 0.5, 0, 0, c(0, 10), c(0, 1), 0.71))
})

test_that("surfaces follow sampling times and by groups, with their average", {
  skip_on_cran()
  jars <- surface_jars(reps = 1)
  jars$site <- "lake"
  river <- surface_jars(seed = 2, reps = 1, interaction = 0)
  river$site <- "river"
  both <- rbind(jars, river)
  both$id <- paste(both$site, both$temperature, both$copper)
  days <- merge(both, data.frame(day = c(0, 7, 14)))
  withr::with_seed(4, {
    days$biomass <- days$biomass * ifelse(days$day == 0, 1, stats::rgamma(nrow(days), 50, 50))
  })
  days$biomass[days$day == 0] <- stats::rgamma(sum(days$day == 0), 25, 0.25)
  design <- surface_design(days, unit = "id", time = "day", baseline = 0, by = "site")
  fit <- fit_surfaces(days, "biomass", design, families = gamma_only, residual_checks = FALSE, quiet = TRUE)
  surf <- estimate_surfaces(fit, null_models = "MU", n_grid = 6, n_sim = 200, seed = 2)
  s <- surf$surfaces
  expect_setequal(paste(s$context, s$time),
                  paste(rep(c("site=lake", "site=river"), each = 3), c("7", "14", "overall")))
  expect_true(all(s$site %in% c("lake", "river")))
  g <- surf$grid[surf$grid$status == "ok" & surf$grid$context == "site=lake", ]
  at <- function(t) g$estimate[g$time == t]
  expect_equal(at("overall"), (at("7") + at("14")) / 2)
  no_overall <- estimate_surfaces(fit, null_models = "MU", n_grid = 6, n_sim = 200, seed = 2,
                                  overall = FALSE)
  expect_false(any(no_overall$surfaces$time == "overall"))
  # Local interactions: the average over times of the surfaces and of their
  # averages over the observations
  loc <- estimate_surfaces(fit, null_models = "MU", type = "local", n_grid = 6, n_sim = 200,
                           seed = 2)
  g <- loc$grid[loc$grid$status == "ok" & loc$grid$context == "site=lake", ]
  expect_equal(at("overall"), (at("7") + at("14")) / 2)
  a <- loc$surfaces[loc$surfaces$context == "site=lake", ]
  expect_equal(a$average[a$time == "overall"],
               mean(a$average[a$time %in% c("7", "14")]))
  expect_identical(a$n_observations, c(25L, 25L, 50L))
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(surf, context = "site=river", time = "7")
  expect_true(all(drawn$context == "site=river" & drawn$time == "7"))
  expect_error(plot(surf, context = "river"), class = "must_error_input")
})

test_that("every group of a design without a baseline gets its own surface", {
  jars <- surface_jars()
  jars$site <- "lake"
  river <- surface_jars(seed = 2)
  river$site <- "river"
  both <- rbind(jars, river)
  design <- surface_design(both, by = "site")
  fit <- fit_surfaces(both, "biomass", design, families = gamma_only, residual_checks = FALSE,
                      quiet = TRUE)
  labels <- vapply(fit$fits$biomass$model$smooth, function(s) s$label, character(1))
  expect_true(all(c("s(.s1):.surfS1", "ti(.s1,.s2):.surfS1", "ti(.s1,.s2):.surfS2") %in%
                    labels))
  surf <- estimate_surfaces(fit, null_models = "MU", n_grid = 5, n_sim = 100, seed = 1)
  expect_identical(surf$surfaces$status, c("ok", "ok"))
})

test_that("deaths analysed with sensitivity are the survivors analysed without", {
  jars <- surface_jars()
  withr::with_seed(5, {
    p <- stats::plogis(-3 + 0.2 * jars$temperature + 0.04 * jars$copper)
    jars$dead <- stats::rbinom(nrow(jars), 20, p)
  })
  jars$survivors <- 20 - jars$dead
  jars$n <- 20
  design <- surface_design(jars)
  fit <- fit_surfaces(jars, c("dead", "survivors", "biomass"), design,
                      trials = c(dead = "n", survivors = "n"), residual_checks = FALSE, quiet = TRUE)
  expect_identical(fit$fits$dead$family, fit$fits$survivors$family)
  surf <- estimate_surfaces(fit, null_models = c("AD", "BL"), n_grid = 8, n_sim = 300,
                            sensitivity = c("dead", "biomass"), seed = 3)
  g <- surf$grid
  for (nm in c("AD", "BL")) {
    dead <- g[g$response == "dead" & g$null_model == nm, ]
    alive <- g[g$response == "survivors" & g$null_model == nm, ]
    expect_equal(dead$estimate, alive$estimate, info = nm)
    expect_equal(dead$se, alive$se, tolerance = 0.1, info = nm)
    # The draws of the complement mirror those of the survivors (logit(1 - p)
    # = -logit(p)), so a class can differ only where a p-value is borderline
    both <- !is.na(dead$class) & !is.na(alive$class)
    expect_gt(mean(dead$class[both] == alive$class[both]), 0.95)
  }
  # A response that is not a proportion: only the additive model applies
  b <- surf$surfaces[surf$surfaces$response == "biomass", ]
  expect_identical(b$status, c("ok", "not_applicable"))
  # The same for the local interactions, on the scale of the survivors
  loc <- estimate_surfaces(fit, null_models = c("AD", "MU"), type = "local", n_grid = 8,
                           n_sim = 300, sensitivity = c("dead", "biomass"), seed = 3)
  g <- loc$grid
  for (nm in c("AD", "MU")) {
    dead <- g[g$response == "dead" & g$null_model == nm, ]
    alive <- g[g$response == "survivors" & g$null_model == nm, ]
    expect_equal(dead$estimate, alive$estimate, info = nm)
  }
  b <- loc$surfaces[loc$surfaces$response == "biomass", ]
  expect_identical(b$status, c("ok", "not_applicable"))
  expect_true(all(g$status[g$response == "biomass" & g$null_model == "MU"] %in%
                    c("not_applicable", "outside")))
})

test_that("local interactions are the cross derivatives of the fitted surface", {
  # Central differences of a polynomial
  f <- function(a, b) a^2 * b^3
  h <- c(1e-3, 2e-3)
  v <- list(pp = f(2 + h[[1L]], 3 + h[[2L]]), pm = f(2 + h[[1L]], 3 - h[[2L]]),
            mp = f(2 - h[[1L]], 3 + h[[2L]]), mm = f(2 - h[[1L]], 3 - h[[2L]]))
  d <- surf_local_differences(v, h)
  expect_equal(d$interaction, 6 * 2 * 3^2, tolerance = 1e-5)
  expect_equal(d$slope_a, 2 * 2 * 3^3, tolerance = 1e-5)
  expect_equal(d$slope_b, 2^2 * 3 * 3^2, tolerance = 1e-5)
  # Proportions near 0 and 1 keep their precision on the log scale
  logit <- stats::binomial()
  expect_equal(surf_local_scale("MU", 40, logit, complement = TRUE), -40)
  expect_equal(surf_local_scale("MU", -40, logit, complement = FALSE), -40)
  expect_equal(surf_local_scale("AD", 40, logit, complement = TRUE), stats::plogis(-40))
  expect_equal(surf_local_scale("MU", c(0.5, 2), stats::gaussian(), FALSE), c(log(0.5), log(2)))
  expect_true(is.nan(surf_local_scale("MU", -1, stats::gaussian(), FALSE)))
  m <- surf_local_scale("MU", matrix(1:4, 2), stats::poisson(), FALSE)
  expect_identical(dim(m), c(2L, 2L))
  # A surface whose local interaction is the same everywhere
  grid <- expand.grid(A = seq(0, 10, length.out = 9), B = seq(0, 40, length.out = 9))
  grid$id <- seq_len(nrow(grid))
  withr::with_seed(1, {
    grid$y <- 50 + 2 * grid$A + 0.5 * grid$B - 0.05 * grid$A * grid$B +
      stats::rnorm(nrow(grid), 0, 1e-6)
  })
  design <- describe_design(grid, c("A", "B"), control = c(A = 0, B = 0), unit = "id")
  fit <- fit_surfaces(grid, "y", design, families = list(gaussian = stats::gaussian()),
                      residual_checks = FALSE, seed = 1, quiet = TRUE)
  loc <- estimate_surfaces(fit, null_models = "AD", type = "local", n_grid = 7, n_sim = 200,
                           seed = 1)
  g <- loc$grid
  expect_true(all(g$status == "ok"))
  expect_equal(g$estimate, rep(-0.05, nrow(g)), tolerance = 1e-4)
  # At the edges, the centre of the stencil stays a half step inside
  b <- pmin(pmax(g$B, 0.02), 40 - 0.02)
  a <- pmin(pmax(g$A, 0.005), 10 - 0.005)
  expect_equal(g$slope_a, 2 - 0.05 * b, tolerance = 1e-4)
  expect_equal(g$slope_b, 0.5 - 0.05 * a, tolerance = 1e-4)
  # Positive slopes that flatten: antagonism
  expect_true(all(g$class %in% c("+A", "-S")))
  expect_gt(mean(g$class == "+A"), 0.9)
  expect_equal(loc$surfaces$average, -0.05, tolerance = 1e-4)
  expect_identical(loc$surfaces$n_observations, 81L)
  # The estimate is the cross difference of the fitted means
  jars <- surface_jars()
  fit <- fit_surfaces(jars, "biomass", surface_design(jars), families = gamma_only,
                      residual_checks = FALSE, seed = 1, quiet = TRUE)
  loc <- estimate_surfaces(fit, null_models = c("AD", "MU"), type = "local", n_grid = 6,
                           n_sim = 200, seed = 1)
  model <- fit$fits$biomass$model
  g <- loc$grid
  point <- g$temperature[which.min(abs(g$temperature - 4.8))]
  point <- c(point, g$copper[which.min(abs(g$copper - 16))])
  pick <- g[g$temperature == point[[1L]] & g$copper == point[[2L]], ]
  h <- 5e-4 * c(8, 40)
  at <- expand.grid(a = point[[1L]] + c(1, -1) * h[[1L]], b = point[[2L]] + c(1, -1) * h[[2L]])
  mu <- stats::predict(model, data.frame(.s1 = at$a, .s2 = at$b), type = "response")
  cross <- function(v) (v[[1L]] - v[[3L]] - v[[2L]] + v[[4L]]) / (4 * h[[1L]] * h[[2L]])
  expect_equal(pick$estimate[pick$null_model == "AD"], cross(mu), tolerance = 1e-6)
  expect_equal(pick$estimate[pick$null_model == "MU"], cross(log(mu)), tolerance = 1e-6)
})

test_that("local interactions need no control and are averaged over the observations", {
  withr::with_seed(7, {
    lhs <- data.frame(A = 10 * (stats::runif(1) + sample(60) - 1) / 60,
                      B = 40 * (stats::runif(1) + sample(60) - 1) / 60)
    lhs$A <- 0.5 + 0.95 * lhs$A
    lhs$B <- 2 + 0.95 * lhs$B
    lhs$biomass <- stats::rgamma(60, shape = 100, scale = 100 * exp(
      -0.06 * lhs$A - 0.02 * lhs$B - 0.004 * lhs$A * lhs$B) / 100)
  })
  lhs$jar <- seq_len(60)
  design <- describe_design(lhs, c("A", "B"), control = c(A = 0, B = 0), unit = "jar")
  fit <- fit_surfaces(lhs, "biomass", design, families = gamma_only, residual_checks = FALSE,
                      seed = 1, quiet = TRUE)
  expect_error(estimate_surfaces(fit), "Estimate local interactions instead",
               class = "must_error_input")
  loc <- estimate_surfaces(fit, type = "local", n_grid = 12, n_sim = 400, seed = 1)
  s <- loc$surfaces
  expect_identical(s$null_model, c("AD", "MU"))
  expect_identical(s$n_observations, c(60L, 60L))
  # The whole hull of the hypercube is kept
  expect_gt(mean(loc$grid$status == "ok"), 0.9)
  mu <- s[s$null_model == "MU", ]
  expect_lt(mu$average_lower, -0.004)
  expect_gt(mu$average_upper, -0.004)
  expect_lt(mu$average_p_value, 0.05)
  expect_lt(mu$p_global, 0.05)
  expect_gt(mu$share_minusS, 0)
  expect_identical(loc$settings$type, "local")
  expect_false(any(c("relative", "single_a", "combined", "verdict") %in% names(loc$grid)))
  expect_output(print(loc), "local interactions over A x B")
  expect_output(print(loc), "average")
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(loc, null_model = "MU"))
  expect_silent(plot(loc, type = "class", null_model = "MU"))
  expect_error(plot(loc, type = "relative"), "no relative deviation",
               class = "must_error_input")
  # Null models without a local interaction, and the margin
  expect_error(estimate_surfaces(fit, null_models = "BL", type = "local"), "use \"MU\"",
               class = "must_error_input")
  expect_error(estimate_surfaces(fit, null_models = c("AD", "DO"), type = "local"),
               "dominance model", class = "must_error_input")
  expect_error(estimate_surfaces(fit, null_models = "SAM", type = "local"),
               "stress addition", class = "must_error_input")
  expect_error(estimate_surfaces(fit, type = "local", margin = 0.1), "no relative scale",
               class = "must_error_input")
  expect_error(estimate_surfaces(fit, type = "both"), class = "must_error_input")
})

test_that("a response whose model failed keeps its row in the summary", {
  jars <- surface_jars()
  jars$other <- jars$biomass * 1.1
  fit <- fit_surfaces(jars, c("biomass", "other"), surface_design(jars), families = gamma_only,
                      residual_checks = FALSE, seed = 1, quiet = TRUE)
  fit$fits$other$status <- "failed"
  fit$fits$other$reason <- "it did not converge."
  for (type in c("net", "local")) {
    s <- estimate_surfaces(fit, null_models = "MU", type = type, n_grid = 5, n_sim = 200,
                           seed = 1)
    expect_identical(s$surfaces$status, c("ok", "not_estimable"), info = type)
    expect_match(s$surfaces$reason[[2L]], "The model failed: it did not converge.",
                 fixed = TRUE)
    expect_true(all(s$grid$response == "biomass"))
    expect_output(print(s), "other")
  }
})

test_that("the default distance keeps the region that the design covers", {
  # A complete grid: half the diagonal of its widest cell
  g <- seq(0, 1, length.out = 5)
  full <- expand.grid(x = g, y = g)
  grid <- seq(0, 1, length.out = 21)
  expect_equal(surf_default_distance(full$x, full$y, c(0, 1), c(0, 1), grid, grid),
               0.5 * sqrt(2 * 0.25^2), tolerance = 1e-6)
  # A Latin hypercube: every point of the grid inside its hull
  withr::with_seed(2, {
    u <- (sample(30) - stats::runif(30)) / 30
    v <- (sample(30) - stats::runif(30)) / 30
  })
  r1 <- range(u)
  r2 <- range(v)
  g1 <- seq(r1[[1L]], r1[[2L]], length.out = 25)
  g2 <- seq(r2[[1L]], r2[[2L]], length.out = 25)
  dist <- surf_default_distance(u, v, r1, r2, g1, g2)
  expect_gt(dist, 0.5 * sqrt(2) * 2 / 30)
  q <- expand.grid(x = g1, y = g2)
  hull <- grDevices::chull(u, v)
  inside <- surf_in_hull(q$x, q$y, u[hull], v[hull])
  expect_gt(mean(inside), 0.5)
  expect_false(any(surf_too_far(q$x[inside], q$y[inside], u, v, r1, r2, dist)))
  # A grid without one corner leaves the corner out
  corner <- full[!(full$x == 1 & full$y == 1), ]
  dist <- surf_default_distance(corner$x, corner$y, c(0, 1), c(0, 1), grid, grid)
  expect_true(surf_too_far(1, 1, corner$x, corner$y, c(0, 1), c(0, 1), dist))
})

test_that("the surface plots draw heat maps, outlines and classes", {
  jars <- surface_jars()
  design <- surface_design(jars)
  fit <- fit_surfaces(jars, "biomass", design, families = gamma_only, interaction = "smooth",
                      residual_checks = FALSE, quiet = TRUE)
  surf <- estimate_surfaces(fit, null_models = c("MU", "DO"), n_grid = 8, n_sim = 200, seed = 1)
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(surf))
  expect_silent(plot(surf, type = "relative"))
  expect_silent(plot(surf, type = "class", null_model = "MU", points = FALSE))
  expect_error(plot(surf, type = "class", null_model = "DO"), class = "must_error_input")
  expect_error(plot(surf, type = "map"), class = "must_error_input")
  # The outline closes along the edges of the grid
  ez <- matrix(c(-1, -1, -1, -1, 1, 1, -1, 1, 1), 3)
  expect_silent({
    plot(0:2, 0:2, type = "n")
    surf_outline(0:2, 0:2, ez, "black")
  })
})

test_that("autoplot() draws surfaces as heat maps or classes, legends at the bottom", {
  skip_if_not_installed("ggplot2", "3.5.0")
  jars <- surface_jars()
  design <- surface_design(jars)
  fit <- fit_surfaces(jars, "biomass", design, families = gamma_only, residual_checks = FALSE,
                      quiet = TRUE)
  surf <- estimate_surfaces(fit, null_models = c("MU", "AD", "DO"), n_grid = 8, n_sim = 200,
                            seed = 1)
  local_null_device()
  p <- ggplot2::autoplot(surf)
  expect_s3_class(p, "ggplot")
  geoms <- vapply(p$layers, function(l) class(l$geom)[[1L]], character(1))
  expect_identical(geoms[[1L]], "GeomRaster")
  expect_true("GeomContour" %in% geoms)
  expect_identical(geoms[[length(geoms)]], "GeomPoint")
  # Every point of the grid, and colours symmetric around zero
  expect_identical(nrow(p$data), sum(surf$grid$null_model == "MU"))
  limits <- p$scales$get_scales("fill")$limits
  expect_equal(limits[[1L]], -limits[[2L]])
  expect_identical(p$theme$legend.position, "bottom")
  expect_silent(ggplot2::ggplotGrob(p))
  # Several null models in panels: relative deviations or classes
  rel <- ggplot2::autoplot(surf, type = "relative", null_model = c("MU", "AD"))
  expect_true(inherits(rel$facet, "FacetWrap"))
  expect_identical(levels(rel$data$panel), c("multiplicative model", "simple addition model"))
  cls <- ggplot2::autoplot(surf, type = "class", null_model = c("MU", "AD"), points = FALSE)
  # Every class in the legend, present or not
  expect_identical(levels(cls$layers[[1L]]$data$class), surf_class_order)
  expect_true(isTRUE(cls$layers[[1L]]$show.legend))
  expect_false("GeomPoint" %in% vapply(cls$layers, function(l) class(l$geom)[[1L]],
                                       character(1)))
  expect_silent(ggplot2::ggplotGrob(rel))
  expect_silent(ggplot2::ggplotGrob(cls))
  # Interactions on different scales cannot share a colour bar
  expect_error(ggplot2::autoplot(surf, null_model = c("MU", "AD")), "different scales",
               class = "must_error_input")
  expect_error(ggplot2::autoplot(surf, type = "class", null_model = "DO"), "no classes",
               class = "must_error_input")
  expect_error(ggplot2::autoplot(surf, null_model = "CA"), "must be among",
               class = "must_error_input")
  expect_error(ggplot2::autoplot(surf, n_grid = 5), "Unknown argument",
               class = "must_error_input")
})

test_that("grids with the control lines inside the gradients are drawn cell by cell", {
  skip_if_not_installed("ggplot2", "3.5.0")
  d <- expand.grid(x1 = c(0, 1, 1.5, 3), x2 = c(0, 2, 4))
  d$value <- seq_len(nrow(d))
  d$panel <- factor(rep("a", nrow(d)))
  cells <- gg_cells(d, "value")
  expect_true(inherits(cells$geom, "GeomRect"))
  # Each cell reaches halfway to its neighbours, as image() draws them
  expect_equal(sort(unique(cells$data$xmin)), c(-0.5, 0.5, 1.25, 2.25))
  expect_equal(sort(unique(cells$data$xmax)), c(0.5, 1.25, 2.25, 3.75))
  d$x1 <- rep(0:3, 3)
  expect_true(inherits(gg_cells(d, "value")$geom, "GeomRaster"))
})

test_that("autoplot() draws by groups and sampling times as panels", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", "3.5.0")
  jars <- surface_jars(reps = 1)
  jars$site <- "lake"
  river <- surface_jars(seed = 2, reps = 1, interaction = 0)
  river$site <- "river"
  both <- rbind(jars, river)
  both$id <- paste(both$site, both$temperature, both$copper)
  days <- merge(both, data.frame(day = c(7, 14)))
  withr::with_seed(4, {
    days$biomass <- days$biomass * stats::rgamma(nrow(days), 50, 50)
  })
  # Without a baseline: every group and time has its surface
  design <- surface_design(days, unit = "id", time = "day", by = "site")
  fit <- fit_surfaces(days, "biomass", design, families = gamma_only, residual_checks = FALSE,
                      quiet = TRUE)
  surf <- estimate_surfaces(fit, null_models = "MU", n_grid = 6, n_sim = 100, seed = 2)
  local_null_device()
  p <- ggplot2::autoplot(surf, context = c("site=lake", "site=river"), time = c("7", "14"))
  expect_identical(nlevels(p$data$panel), 4L)
  # The observed combinations of each group, in its panels
  observed <- p$layers[[length(p$layers)]]$data
  expect_setequal(as.character(unique(observed$panel)), levels(p$data$panel))
  expect_silent(ggplot2::ggplotGrob(p))
  # By default, the first group and the average over the times
  expect_match(ggplot2::autoplot(surf)$labels$title, "site=lake.*average over times")
})

test_that("the true surfaces of a simulation follow the generating null model", {
  jars <- surface_jars()
  jars$biomass <- NULL
  design <- surface_design(jars)
  effects <- list(temperature = function(x) exp(-0.06 * x), copper = function(x) exp(-0.02 * x))
  frame <- design_model_frame(jars, design)
  setup <- sim_setup(jars, design, frame, 100, effects, c(0, -0.1), NULL, "MU", "gamma", 3.2)
  w <- simsurf_default_weights(setup$cells, setup$effects, design$spec)
  expect_equal(w$scale, (1 - exp(-0.48)) * (1 - exp(-0.8)))
  expect_equal(max(w$weight), 1)
  expect_true(all(w$weight[setup$cells$n_stressed < 2L] == 0))
  opts <- list(n_grid = 6L, too_far = NULL, overall = TRUE, sam_shape = 3.2)
  truth <- simsurf_truth(setup, design, surf_frame(jars, design), jars, opts, c(0, -0.1),
                         c("MU", "AD"), "MU", NULL, w$scale)
  t0 <- truth[[1L]]
  expect_true(all(t0$zero[t0$null_model == "MU"]))
  ad <- t0[t0$null_model == "AD", ]
  wa <- exp(-0.06 * ad$temperature)
  wb <- exp(-0.02 * ad$copper)
  expect_equal(ad$true, 100 * (1 - wa) * (1 - wb))
  t1 <- truth[[2L]]
  corner <- t1$null_model == "MU" & t1$temperature == 8 & t1$copper == 40
  expect_equal(t1$true_relative[corner], -0.1)
  # Local interactions: cross derivatives of the true surface, at every point
  # of the grid (the control lines included)
  local <- simsurf_truth(setup, design, surf_frame(jars, design), jars,
                         c(opts, list(type = "local")), c(0, -0.1), c("MU", "AD"), "MU", NULL,
                         w$scale)
  l0 <- local[[1L]]
  expect_identical(sum(l0$null_model == "AD"), 36L)
  expect_true(all(l0$true[l0$null_model == "MU"] == 0))
  expect_true(all(l0$zero[l0$null_model == "MU"]))
  expect_true(all(is.na(l0$true_relative)))
  ad <- l0[l0$null_model == "AD", ]
  a <- pmin(pmax(ad$temperature, 0.004), 8 - 0.004)
  b <- pmin(pmax(ad$copper, 0.02), 40 - 0.02)
  expect_equal(ad$true, 100 * 0.06 * exp(-0.06 * a) * 0.02 * exp(-0.02 * b), tolerance = 1e-5)
  l1 <- local[[2L]]
  expect_false(all(l1$zero[l1$null_model == "MU"]))
  expect_true(all(l1$true[l1$null_model == "MU"] <= 1e-12))
})

test_that("simulate_surfaces() simulates local interactions without a control", {
  skip_on_cran()
  withr::with_seed(8, {
    lhs <- data.frame(A = 0.5 + 9.5 * (sample(30) - stats::runif(30)) / 30,
                      B = 2 + 38 * (sample(30) - stats::runif(30)) / 30)
  })
  lhs$jar <- seq_len(30)
  design <- describe_design(lhs, c("A", "B"), control = c(A = 0, B = 0), unit = "jar")
  effects <- list(A = function(x) exp(-0.06 * x), B = function(x) exp(-0.02 * x))
  run <- function(...) {
    simulate_surfaces(lhs, design, control_mean = 100, effects = effects, family = "gamma",
                      parameters = list(cv = 0.2), null_models = "MU",
                      families = gamma_only, n_experiments = 2, seed = 1, quiet = TRUE, ...)
  }
  sim <- run(deviation = c(0, -0.1),
             estimate_args = list(type = "local", n_grid = 6, n_sim = 200))
  r <- sim$results
  expect_identical(r$quantity, c("type I error", "power"))
  expect_true(all(is.na(r$true_relative_max)))
  expect_gt(r$true_max[[2L]], 0)
  expect_true(all(r$n_estimated == 2L))
  expect_output(print(sim), "(local interactions)", fixed = TRUE)
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(sim))
  expect_silent(plot(sim, type = "truth"))
  # A flat surface (every point detected) has no contour lines to draw, and
  # contour() would warn that all z values are equal.
  flat <- sim
  flat$power$detected <- 1
  expect_silent(plot(flat))
  expect_error(run(deviation = 0), "estimate_args = list\\(type", class = "must_error_input")
  # One warning for the experiments fitted with a penalty on another scale
  expect_warning(
    simulate_surfaces(lhs, design, control_mean = 100,
                      effects = list(A = function(x) exp(-0.03 * x),
                                     B = function(x) exp(-0.01 * x)),
                      family = "gamma", parameters = list(cv = 0.2), null_models = "AD",
                      deviation = 0,
                      families = gamma_only, n_experiments = 2, seed = 1, quiet = TRUE,
                      fit_args = list(interaction = "shrink"),
                      estimate_args = list(type = "local", n_grid = 5, n_sim = 200)),
    "not the scale of AD (log link)", fixed = TRUE, class = "must_warning_shrink"
  )
  expect_error(run(deviation = 0, margin = 0.1, estimate_args = list(type = "local")),
               "no relative scale", class = "must_error_input")
})

test_that("simulate_surfaces() estimates rates over the surface and a map of power", {
  skip_on_cran()
  jars <- surface_jars()
  jars$biomass <- NULL
  design <- surface_design(jars)
  effects <- list(temperature = function(x) exp(-0.06 * x), copper = function(x) exp(-0.02 * x))
  sim <- simulate_surfaces(jars, design, control_mean = 100, effects = effects,
                           family = "gamma", parameters = list(cv = 0.2),
                           deviation = c(0, -0.15), null_models = c("MU", "AD"),
                           families = gamma_only, n_experiments = 3,
                           estimate_args = list(n_grid = 6, n_sim = 200), seed = 1,
                           quiet = TRUE)
  expect_s3_class(sim, "must_surface_simulation")
  r <- sim$results
  expect_identical(nrow(r), 4L)
  expect_identical(r$quantity[r$null_model == "MU" & r$deviation == 0], "type I error")
  expect_true(all(r$quantity[r$null_model == "AD"] == "power"))
  expect_true(all(r$n_estimated == 3L))
  expect_true(all(c("detected", "share_detected", "false_detected", "coverage") %in% names(r)))
  expect_identical(nrow(sim$experiments), 3L * 2L * 2L)
  p <- sim$power
  # 6 x 6 points, of which 5 x 5 are off the control lines
  expect_identical(nrow(p), 2L * 2L * 25L)
  expect_true(all(p$detected >= 0 & p$detected <= 1))
  expect_output(print(sim), "true_max")
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(plot(sim))
  expect_silent(plot(sim, type = "truth", null_model = "AD", deviation = 0))
  expect_error(plot(sim, deviation = 0.3), class = "must_error_input")
  again <- simulate_surfaces(jars, design, control_mean = 100, effects = effects,
                             family = "gamma", parameters = list(cv = 0.2),
                             deviation = c(0, -0.15), null_models = c("MU", "AD"),
                             families = gamma_only, n_experiments = 3,
                             estimate_args = list(n_grid = 6, n_sim = 200), seed = 1,
                             quiet = TRUE)
  expect_identical(again$results, sim$results)
})

test_that("autoplot() draws maps of power and of the true interaction", {
  skip_on_cran()
  skip_if_not_installed("ggplot2", "3.5.0")
  jars <- surface_jars()
  jars$biomass <- NULL
  design <- surface_design(jars)
  effects <- list(temperature = function(x) exp(-0.06 * x), copper = function(x) exp(-0.02 * x))
  sim <- simulate_surfaces(jars, design, control_mean = 100, effects = effects,
                           family = "gamma", parameters = list(cv = 0.2),
                           deviation = c(0, -0.15), null_models = c("MU", "AD"),
                           families = gamma_only, n_experiments = 2,
                           estimate_args = list(n_grid = 6, n_sim = 100), seed = 1,
                           quiet = TRUE)
  local_null_device()
  p <- ggplot2::autoplot(sim)
  # The full grid, where the control lines are never detected
  expect_identical(nrow(p$data), 36L)
  expect_true(all(p$data$value[p$data$x1 == 0 | p$data$x2 == 0] == 0))
  expect_identical(p$scales$get_scales("fill")$limits, c(0, 1))
  both <- ggplot2::autoplot(sim, null_model = c("MU", "AD"), deviation = c(0, -0.15))
  expect_identical(nlevels(both$data$panel), 4L)
  truth <- ggplot2::autoplot(sim, type = "truth", null_model = "AD")
  limits <- truth$scales$get_scales("fill")$limits
  expect_equal(limits[[1L]], -limits[[2L]])
  for (q in list(p, both, truth)) {
    expect_identical(q$theme$legend.position, "bottom")
    expect_silent(ggplot2::ggplotGrob(q))
  }
  expect_error(ggplot2::autoplot(sim, type = "truth", null_model = c("MU", "AD")),
               "different scales", class = "must_error_input")
  expect_error(ggplot2::autoplot(sim, deviation = 0.3), "deviation", class = "must_error_input")
})

test_that("simulate_surfaces() needs effects and weights defined at any dose", {
  jars <- surface_jars()
  jars$biomass <- NULL
  design <- surface_design(jars)
  effects <- list(temperature = function(x) exp(-0.06 * x), copper = function(x) exp(-0.02 * x))
  run <- function(...) {
    args <- list(data = jars, design = design, control_mean = 100, effects = effects,
                 family = "gamma", parameters = list(cv = 0.2), deviation = 0,
                 n_experiments = 1, quiet = TRUE)
    extra <- list(...)
    args[names(extra)] <- extra
    do.call(simulate_surfaces, args)
  }
  expect_error(run(effects = list(temperature = c("2" = 0.9, "4" = 0.8, "6" = 0.7, "8" = 0.6),
                                  copper = effects$copper)),
               "function of its dose", class = "must_error_input")
  expect_error(run(deviation_weights = data.frame(weight = 1)), "NULL or a function",
               class = "must_error_input")
  expect_error(run(null_models = "CA"), "Concentration addition", class = "must_error_input")
  expect_error(run(estimate_args = list(alpha = 0.1)), "simulate_surfaces\\(\\) sets it",
               class = "must_error_input")
  expect_error(run(fit_args = list(seed = 1)), "simulate_surfaces\\(\\) sets it",
               class = "must_error_input")
  local_mocked_bindings(is_installed = function(pkg, ...) FALSE)
  expect_error(run(residual_checks = TRUE), "residual_checks = FALSE",
               class = "must_error_missing_package")
  expect_error(run(deviation = NULL), class = "must_error_input")
  flat <- list(temperature = function(x) rep(1, length(x)), copper = function(x) rep(1, length(x)))
  expect_error(run(effects = flat, deviation = -0.1), "deviation_weights",
               class = "must_error_input")
})

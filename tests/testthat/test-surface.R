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
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(surf, context = "site=river", time = "7")
  expect_true(all(drawn$context == "site=river" & drawn$time == "7"))
  expect_error(plot(surf, context = "river"), class = "must_error_input")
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

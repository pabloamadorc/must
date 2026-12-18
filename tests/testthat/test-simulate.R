# Simulated experiments: true means, true interactions, draws of each
# distribution and the rates that simulate_design() returns.

jars_layout <- function(n = 4) {
  jars <- expand.grid(salinity = c("ambient", "high"), warming = c("no", "yes"),
                      replicate = seq_len(n), stringsAsFactors = FALSE)
  jars$jar <- seq_len(nrow(jars))
  jars
}

jars_design <- function(jars) {
  describe_design(jars, c("salinity", "warming"),
                  control = c(salinity = "ambient", warming = "no"), unit = "jar")
}

jars_effects <- function() {
  list(salinity = c(high = 0.6), warming = c(yes = 0.8))
}

# Places, effects, cells and true means of a layout, as simulate_design()
# builds them.
setup_of <- function(data, design, effects, truth, deviation, control_mean,
                     deviation_weights = NULL, family = "gaussian", sam_shape = 3.2) {
  frame <- design_model_frame(data, design)
  sim_setup(data, design, frame, control_mean, effects, deviation, deviation_weights, truth,
            family, sam_shape)
}

true_values_of <- function(data, design, effects, truth, deviation, control_mean, null_models,
                           deviation_weights = NULL, overall = TRUE) {
  setup <- setup_of(data, design, effects, truth, deviation, control_mean, deviation_weights)
  sim_true_values(design, setup, truth, deviation, null_models, sam_shape = 3.2,
                  overall = overall)
}

test_that("the true means follow each generating null model", {
  expect_equal(sim_expected_relative(c(0.6, 0.8), "AD", 3.2), 0.4)
  expect_equal(sim_expected_relative(c(0.6, 0.8), "MU", 3.2), 0.48)
  expect_equal(sim_expected_relative(c(0.6, 0.8), "BL", 3.2), 0.48)
  expect_equal(sim_expected_relative(c(0.6, 0.8), "DO", 3.2), 0.6)
  expect_equal(sim_expected_relative(c(0.6, 0.8), "SAM", 3.2),
               sam_expected(matrix(c(0.6, 0.8), nrow = 1), 3.2))
  # A stressor alone and the control are their own effect
  expect_equal(sim_expected_relative(c(a = 0.7), "SAM", 3.2), 0.7)
  expect_equal(sim_expected_relative(numeric(0), "AD", 3.2), 1)

  jars <- jars_layout()
  design <- jars_design(jars)
  tab <- setup_of(jars, design, jars_effects(), "AD", c(0, -0.25), control_mean = 100)$truth
  combination <- tab$salinity == "high" & tab$warming == "yes"
  expect_equal(tab$mean[combination], c(40, 15))
  expect_equal(tab$expected[combination], c(0.4, 0.4))
  expect_equal(tab$mean[!combination & tab$deviation == 0], c(100, 80, 60))
  expect_equal(tab$n_units, rep(4L, 8))
})

test_that("concentration addition from dose-response functions matches the curves of must", {
  f1 <- function(x) 1 / (1 + (x / 2)^2)
  f2 <- function(x) 1 / (1 + (x / 5)^1.5)
  x <- c(a = 1, b = 3)
  # The same curves in the parameterisation of must: w = F(alpha + beta log x)
  curves <- list(cbind(2 * log(2), -2, 0), cbind(1.5 * log(5), -1.5, 0))
  expect_equal(sim_ca_relative(list(a = f1, b = f2), x),
               ca_expected(curves, list(1, 3)), tolerance = 1e-8)
  # One stressor in two halves: its own curve at the summed dose
  expect_equal(sim_ca_relative(list(a = f1, b = f1), c(a = 0.5, b = 1)), f1(1.5),
               tolerance = 1e-8)
  # A stressor whose curve never goes down to w adds no dose
  floor_f <- function(x) 0.5 + 0.5 / (1 + (x / 2)^2)
  w <- sim_ca_relative(list(a = floor_f, b = f1), c(a = 1000, b = 2))
  expect_lt(w, 0.5)
  expect_equal(sim_inverse_dose(floor_f, 0.4), Inf)
  expect_equal(sim_inverse_dose(f1, 0.5), 2, tolerance = 1e-8)
})

test_that("true interactions are those of estimate_interactions() on the true means", {
  jars <- jars_layout()
  design <- jars_design(jars)
  tv <- true_values_of(jars, design, jars_effects(), "MU", c(0, -0.2), control_mean = 50,
                       null_models = c("AD", "MU", "DO", "BL", "SAM"))
  get <- function(d, nm, col) tv[[col]][tv$deviation == d & tv$null_model == nm]
  # MU truth without deviation: no MU or BL interaction, an AD one
  expect_equal(get(0, "MU", "true_relative"), 0)
  expect_equal(get(0, "BL", "true_relative"), 0)
  expect_equal(get(0, "AD", "true_relative"), 0.48 - 0.4)
  expect_equal(get(0, "AD", "true_estimate"), 50 * (0.48 - 0.4))
  # With the deviation: the relative deviation under MU is the deviation
  expect_equal(get(-0.2, "MU", "true_relative"), -0.2)
  expect_equal(get(-0.2, "MU", "true_estimate"), log(0.28) - log(0.6) - log(0.8))
  expect_equal(get(-0.2, "DO", "true_estimate"), 50 * 0.28 - 50 * 0.6)
  expect_equal(get(-0.2, "SAM", "true_relative"),
               0.28 - sam_expected(matrix(c(0.6, 0.8), nrow = 1), 3.2))

  # Three stressors: every combination deviates, so the pure interaction
  # is d - 3d = -2d under AD
  lay <- expand.grid(a = c("0", "1"), b = c("0", "1"), c = c("0", "1"), rep = 1:2,
                     stringsAsFactors = FALSE)
  d3 <- describe_design(lay, c("a", "b", "c"), control = c(a = "0", b = "0", c = "0"))
  e3 <- list(a = c("1" = 0.8), b = c("1" = 0.7), c = c("1" = 0.9))
  tv3 <- true_values_of(lay, d3, e3, "AD", -0.1, control_mean = 10, null_models = "AD")
  full <- tv3[tv3$set_id == d3$sets$set_id[d3$sets$order == 3L], ]
  expect_equal(full$true_relative[full$estimand == "net"], -0.1)
  expect_equal(full$true_relative[full$estimand == "pure"], 0.2)
  expect_true(all(is.na(tv3$time)))

  # Only the three-stressor combination deviates: the pure interaction is the
  # deviation, and the pairs follow the null model
  only3 <- data.frame(a = "1", b = "1", c = "1", weight = 1)
  tw <- true_values_of(lay, d3, e3, "AD", -0.1, control_mean = 10, null_models = "AD",
                       deviation_weights = only3)
  full <- tw[tw$set_id == d3$sets$set_id[d3$sets$order == 3L], ]
  expect_equal(full$true_relative, c(-0.1, -0.1))
  expect_equal(tw$true_relative[tw$set_id %in% d3$sets$set_id[d3$sets$order == 2L]],
               rep(0, 3))

  # Background sets: the reference is the background cell
  db <- describe_design(lay, c("a", "b", "c"), control = c(a = "0", b = "0", c = "0"),
                        background = "all")
  tvb <- true_values_of(lay, db, e3, "AD", -0.1, control_mean = 10, null_models = "AD")
  bg <- db$sets$set_id[db$sets$order == 2L & db$sets$background == "c=1"]
  expect_equal(tvb$true_relative[tvb$set_id == bg], 0.1 / 0.9)
})

test_that("the control mean, the effects and the weights can change with time and group", {
  jars <- jars_layout(2)
  days <- merge(jars, data.frame(day = c(0, 7, 21)))
  timed <- describe_design(days, c("salinity", "warming"),
                           control = c(salinity = "ambient", warming = "no"), unit = "jar",
                           time = "day", baseline = 0)
  control <- data.frame(day = c(0, 7, 21), control_mean = c(8, 10, 14))
  effects <- list(salinity = data.frame(level = "high", day = c(7, 21), effect = c(0.8, 0.5)),
                  warming = c(yes = 0.8))
  setup <- setup_of(days, timed, effects, "MU", c(0, -0.1), control_mean = control)
  tab <- setup$truth
  at <- function(d, day, s, w) {
    tab$mean[tab$deviation == d & tab$time == day & tab$salinity == s & tab$warming == w]
  }
  # Before the stressors (baseline) every combination has the control mean
  expect_equal(unique(tab$mean[tab$time == "0"]), 8)
  expect_equal(unique(tab$weight[tab$time == "0"]), 0)
  expect_equal(at(0, "7", "high", "no"), 10 * 0.8)
  expect_equal(at(0, "21", "high", "yes"), 14 * 0.5 * 0.8)
  expect_equal(at(-0.1, "21", "high", "yes"), 14 * 0.5 * 0.8 - 0.1 * 14)
  expect_equal(tab$control_mean[tab$time == "21"], rep(14, 8))
  # True interactions at each time after the baseline, and their average
  tv <- sim_true_values(timed, setup, "MU", c(0, -0.1), c("MU", "AD"), 3.2, overall = TRUE)
  mu <- tv[tv$deviation == -0.1 & tv$null_model == "MU", ]
  expect_equal(mu$time, c("7", "21", "overall"))
  expect_equal(mu$true_relative, c(-0.1, -0.1, -0.1))
  expect_equal(mu$true_estimate[3], mean(mu$true_estimate[1:2]))
  ad <- tv[tv$deviation == 0 & tv$null_model == "AD", ]
  expect_equal(ad$true_estimate[1:2], c(10 * (0.64 - 0.6), 14 * (0.4 - 0.3)))
  expect_equal(ad$true_estimate[3], mean(ad$true_estimate[1:2]))
  expect_false(ad$all_zero[3])
  # No average without `overall`
  tv1 <- sim_true_values(timed, setup, "MU", 0, "MU", 3.2, overall = FALSE)
  expect_equal(tv1$time, c("7", "21"))

  # A stressor applied after the first sampling: no effect before, and its
  # sets are not estimated then
  late <- describe_design(days, c("salinity", "warming"),
                          control = c(salinity = "ambient", warming = "no"), unit = "jar",
                          time = "day", baseline = list(warming = c(0, 7)))
  s2 <- setup_of(days, late, jars_effects(), "MU", 0, control_mean = 10)
  t2 <- s2$truth
  expect_equal(t2$mean[t2$time == "7" & t2$salinity == "high" & t2$warming == "yes"], 6)
  expect_equal(t2$mean[t2$time == "0" & t2$salinity == "high"], c(6, 6))
  expect_equal(sim_set_times(late, s2$places, late$sets[1, ], TRUE), "21")

  # Effects and control by `by` group, and functions of the dose that take
  # the group
  sp <- expand.grid(a = c(0, 2), b = c(0, 3), rep = 1:2, species = c("x", "y"),
                    stringsAsFactors = FALSE)
  dsp <- describe_design(sp, c("a", "b"), control = c(a = "0", b = "0"), by = "species")
  ec50 <- c(x = 2, y = 10)
  fx <- list(a = function(x, species) 1 / (1 + (x / ec50[[species]])^2),
             b = data.frame(level = "3", species = c("x", "y"), effect = c(0.5, 0.9)))
  t3 <- setup_of(sp, dsp, fx, "MU", 0,
                 control_mean = data.frame(species = c("x", "y"), control_mean = c(10, 40)))$truth
  expect_equal(t3$mean[t3$context == "species=x" & t3$a == "2" & t3$b == "0"], 5)
  expect_equal(t3$mean[t3$context == "species=y" & t3$a == "2" & t3$b == "3"],
               40 / (1 + 0.04) * 0.9)

  # Weights from a function of the combinations
  lay <- expand.grid(a = c("0", "1"), b = c("0", "1"), c = c("0", "1"), rep = 1:2,
                     stringsAsFactors = FALSE)
  d3 <- describe_design(lay, c("a", "b", "c"), control = c(a = "0", b = "0", c = "0"))
  seen <- NULL
  w <- setup_of(lay, d3, list(a = c("1" = 0.8), b = c("1" = 0.8), c = c("1" = 0.8)), "AD",
                -0.5, control_mean = 10, deviation_weights = function(cells) {
                  seen <<- cells
                  1 - cells$expected
                })$truth
  expect_equal(names(seen), c("a", "b", "c", "n_stressed", "expected"))
  expect_equal(seen$n_stressed, c(2L, 2L, 2L, 3L))
  expect_equal(w$weight, c(0, 0, 0, 0, 0.4, 0.4, 0.4, 0.6), tolerance = 1e-12)
  expect_equal(w$mean[8], 10 * 0.4 - 0.5 * 0.6 * 10)
})

test_that("the random effects of a unit can be autoregressive over time", {
  withr::local_seed(4)
  n <- 4000L
  time <- rep(1:3, each = 2)
  unit <- rep(1:2, times = 3)
  b <- sim_ar1_effects(unit, 2L, time, 3L, sd = 2, rho = 0.6, n = n)
  expect_equal(stats::sd(b[1, ]), 2, tolerance = 0.05)
  expect_equal(stats::cor(b[1, ], b[3, ]), 0.6, tolerance = 0.05)
  expect_equal(stats::cor(b[1, ], b[5, ]), 0.36, tolerance = 0.1)
  expect_equal(stats::cor(b[1, ], b[2, ]), 0, tolerance = 0.05)
})

test_that("each distribution draws the mean and the variance it declares", {
  withr::local_seed(1)
  n <- 40000L
  mu <- matrix(rep(c(4, 20), each = n / 2), ncol = 1)
  check <- function(family, parameters, variance, trials = NULL, m = mu) {
    y <- sim_draw(m, family, parameters, trials)
    half <- seq_len(n / 2)
    size <- if (is.null(trials)) 1 else trials
    expect_equal(mean(y[half]), size * m[1], tolerance = 0.03)
    expect_equal(mean(y[-half]), size * m[n], tolerance = 0.03)
    expect_equal(stats::var(y[-half]), variance(m[n]), tolerance = 0.08)
  }
  check("gaussian", list(sd = 2), function(m) 4)
  check("poisson", list(), function(m) m)
  check("negative.binomial", list(size = 3), function(m) m + m^2 / 3)
  check("gamma", list(cv = 0.3), function(m) (0.3 * m)^2)
  check("lognormal", list(cv = 0.3), function(m) (0.3 * m)^2)
  check("tweedie", list(phi = 2, power = 1.5), function(m) 2 * m^1.5)
  p <- matrix(rep(c(0.2, 0.7), each = n / 2), ncol = 1)
  check("binomial", list(trials = 20), function(m) 20 * m * (1 - m), trials = 20, m = p)
  check("beta-binomial", list(trials = 20, phi = 5),
        function(m) 20 * m * (1 - m) * (1 + 19 / 6), trials = 20, m = p)
  # Tweedie zeros: P(Y = 0) = exp(-lambda)
  y <- sim_draw(matrix(1, n, 1), "tweedie", list(phi = 2, power = 1.5))
  expect_equal(mean(y == 0), exp(-1 / (2 * 0.5)), tolerance = 0.03)
})

test_that("simulate_design() returns rates, experiments and the truth", {
  jars <- jars_layout(4)
  design <- jars_design(jars)
  before <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  } else {
    NULL
  }
  sim <- simulate_design(jars, design, control_mean = 100, effects = jars_effects(),
                         family = "gaussian", parameters = list(sd = 5),
                         deviation = c(0, -0.3), null_models = c("AD", "MU"), margin = 0.25,
                         families = list(gaussian = stats::gaussian()), n_experiments = 4,
                         seed = 11, quiet = TRUE)
  after <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  } else {
    NULL
  }
  expect_identical(before, after)
  expect_s3_class(sim, "must_simulation")
  res <- sim$results
  expect_equal(nrow(res), 4L)
  expect_equal(res$deviation, c(0, 0, -0.3, -0.3))
  expect_equal(res$null_model, c("AD", "MU", "AD", "MU"))
  expect_equal(res$truth, rep("AD", 4))
  expect_equal(res$quantity, c("type I error", "power", "power", "power"))
  expect_equal(res$true_relative, c(0, -0.08, -0.3, -0.38))
  expect_equal(res$n_estimated, rep(4L, 4))
  expect_true(all(res$detected >= 0 & res$detected <= 1))
  expect_equal(res$detected, res$detected_positive + res$detected_negative)
  verdicts <- res$equivalent + res$negligible + res$deviation_verdict + res$inconclusive
  expect_equal(verdicts, rep(1, 4))
  # A deviation of 30% of the control with sd 5 is found every time
  expect_equal(res$detected[res$deviation == -0.3 & res$null_model == "AD"], 1)
  expect_equal(nrow(sim$experiments), 16L)
  expect_equal(sort(unique(sim$experiments$experiment)), 1:4)
  expect_equal(unique(sim$experiments$family), "gaussian (identity)")
  expect_equal(nrow(sim$truth), 8L)
  expect_equal(sim$settings$seed, 11L)
  expect_equal(nrow(sim$diagnostics$failed), 0L)
  # The detection is that of the adjusted p-values
  e <- sim$experiments
  expect_equal(e$detected, e$p_adjusted < 0.05)
  # Resolution of each experiment and its median; errors of the detections.
  expect_equal(e$resolution, (e$relative_upper - e$relative_lower) / 2)
  first <- e$deviation == 0 & e$null_model == "AD"
  expect_equal(res$resolution[[1L]], stats::median(e$resolution[first]))
  # No exaggeration without a true interaction (MU at deviation 0 has one).
  expect_true(all(is.na(res$exaggeration[res$quantity == "type I error"])))
  expect_true(is.finite(res$exaggeration[res$deviation == 0 & res$null_model == "MU"]) ||
                res$detected[res$deviation == 0 & res$null_model == "MU"] == 0)
  strong <- e[e$deviation == -0.3 & e$null_model == "AD" & e$detected, ]
  expect_equal(res$exaggeration[res$deviation == -0.3 & res$null_model == "AD"],
               mean(abs(strong$estimate) / abs(res$true_estimate[[3L]])))
  expect_equal(res$wrong_sign[res$deviation == -0.3 & res$null_model == "AD"],
               mean(sign(strong$estimate) != sign(res$true_estimate[[3L]])))
  expect_output(print(sim), "exaggeration")

  # The same seed gives the same experiments
  again <- simulate_design(jars, design, control_mean = 100, effects = jars_effects(),
                           family = "gaussian", parameters = list(sd = 5),
                           deviation = c(0, -0.3), null_models = c("AD", "MU"),
                           margin = 0.25, families = list(gaussian = stats::gaussian()),
                           n_experiments = 4, seed = 11, quiet = TRUE)
  expect_equal(again$experiments, sim$experiments)

  expect_output(print(sim), "type I error")
  expect_output(print(sim), "Sets: S01 = salinity=high \\+ warming=yes")
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  drawn <- plot(sim)
  expect_equal(nrow(drawn), 4L)
  expect_error(plot(sim, set_id = "S09"), "set_id")
})

test_that("binomial responses get their trials, and random intercepts their groups", {
  rooms <- expand.grid(temperature = c("15", "20"), room_rep = 1:2,
                       nutrients = c("no", "yes"), jar = 1:2, stringsAsFactors = FALSE)
  rooms$room <- paste0("R", rooms$temperature, "_", rooms$room_rep)
  rooms$id <- seq_len(nrow(rooms))
  rooms$animals <- 10
  design <- describe_design(rooms, c("temperature", "nutrients"),
                            control = c(temperature = "15", nutrients = "no"), unit = "id",
                            groups = "room")
  sim <- simulate_design(rooms, design, control_mean = 0.8,
                         effects = list(temperature = c("20" = 0.8), nutrients = c(yes = 0.9)),
                         family = "binomial", parameters = list(trials = "animals"),
                         deviation = 0, null_models = "BL", random_sd = c(room = 0.3),
                         n_experiments = 2, seed = 3, quiet = TRUE)
  expect_equal(sim$results$quantity, "type I error")
  expect_true(all(grepl("binomial", sim$experiments$family)))
  # The room intercepts are shared by the units of a room
  frame <- design_model_frame(rooms, design)
  withr::local_seed(2)
  y <- sim_responses(rep(0.5, nrow(frame)), "gaussian", list(sd = 1e-8), c(room = 1),
                     list(room = factor(frame$.g_room)), 1)
  expect_equal(length(unique(round(y[, 1], 4))), 4L)
})

test_that("ray designs are simulated from functions of the dose", {
  ll <- function(ec50) function(x) 1 / (1 + (x / ec50)^2)
  ray <- data.frame(a = c(0, 1, 2, 4, 0, 0, 0, 1, 2), b = c(0, 0, 0, 0, 2, 4, 8, 2, 4))
  ray <- ray[rep(seq_len(nrow(ray)), each = 2), ]
  design <- describe_design(ray, c("a", "b"), control = c(a = "0", b = "0"))
  setup <- setup_of(ray, design, list(a = ll(2), b = ll(4)), "CA", 0, control_mean = 10)
  expect_equal(unname(setup$effects$W$a[1, ]), c(1, ll(2)(c(1, 2, 4))))
  tab <- setup$truth
  # a = 1 and b = 2 are half an EC50 each: together one EC50
  expect_equal(tab$mean[tab$a == "1" & tab$b == "2"], 5, tolerance = 1e-8)
  sim <- simulate_design(ray, design, control_mean = 10,
                         effects = list(a = ll(2), b = ll(4)), family = "gaussian",
                         parameters = list(sd = 0.5), deviation = 0, null_models = "CA",
                         families = list(gaussian = stats::gaussian()),
                         estimate_args = list(inference = "delta"), n_experiments = 2,
                         seed = 1, quiet = TRUE)
  expect_true(all(sim$results$true_relative == 0))
  expect_true(all(sim$results$n_estimated == 2L))
})

test_that("simulate_design() refuses inputs it cannot simulate", {
  jars <- jars_layout(3)
  design <- jars_design(jars)
  base <- list(data = jars, design = design, control_mean = 20, effects = jars_effects(),
               family = "poisson", deviation = 0, n_experiments = 2, quiet = TRUE)
  run <- function(...) {
    args <- base
    changes <- list(...)
    args[names(changes)] <- changes
    do.call(simulate_design, args)
  }
  expect_error(run(effects = list(salinity = c(high = 0.6))), "missing: 'warming'",
               class = "must_error_input")
  expect_error(run(effects = list(salinity = c(high = 0.6), warming = c(no2 = 0.8))),
               "not levels: 'no2'", class = "must_error_input")
  expect_error(run(effects = list(salinity = c(high = 0.6), warming = function(x) 1)),
               "not numeric", class = "must_error_input")
  expect_error(run(parameters = list(size = 2)), "needs nothing", class = "must_error_input")
  expect_error(run(family = "negative.binomial"), "'size'", class = "must_error_input")
  expect_error(run(family = "binomial", parameters = list(trials = 10)),
               "control_mean", class = "must_error_input")
  expect_error(run(deviation = -0.6, truth = "AD"), "cannot have the mean",
               class = "must_error_input")
  expect_error(run(truth = "CA"), "function of its dose", class = "must_error_input")
  expect_error(run(truth = "DO", effects = list(salinity = c(high = 1.2), warming = c(yes = 0.8))),
               "must not raise", class = "must_error_input")
  expect_error(run(fit_args = list(seed = 1)), "sets it", class = "must_error_input")
  expect_error(run(estimate_args = list(margin = 0.1)), "sets it", class = "must_error_input")
  expect_error(run(random_sd = c(block = 1)), "'jar'", class = "must_error_input")
  expect_error(run(deviation = c(0, 0)), "repeat", class = "must_error_input")
  expect_error(run(time_correlation = 0.5), "needs sampling times", class = "must_error_input")
  expect_error(run(cores = 1.5), "whole number", class = "must_error_input")
  local({
    local_mocked_bindings(is_installed = function(pkg, ...) FALSE)
    expect_error(run(residual_checks = TRUE), "residual_checks = FALSE",
                 class = "must_error_missing_package")
  })
  expect_error(run(control_mean = data.frame(day = 1, control_mean = 2)),
               "can only have the columns", class = "must_error_input")
  expect_error(run(deviation_weights = data.frame(salinity = "high", weight = "a")),
               "numeric column `weight`", class = "must_error_input")
  expect_error(run(deviation_weights = data.frame(salinity = "hgih", weight = 1)),
               "match no combination", class = "must_error_input")
  expect_error(run(deviation_weights = function(cells) 1:10),
               "one finite weight", class = "must_error_input")
  base$deviation <- NULL
  expect_error(do.call(simulate_design, base), "`deviation` is required",
               class = "must_error_input")

  timed <- expand.grid(a = c("0", "1"), b = c("0", "1"), tank = 1:2, day = c(0, 1, 2),
                       stringsAsFactors = FALSE)
  timed$unit <- paste(timed$a, timed$b, timed$tank)
  td <- describe_design(timed, c("a", "b"), control = c(a = "0", b = "0"), unit = "unit",
                        time = "day", baseline = 0)
  base_t <- list(data = timed, design = td, control_mean = 5,
                 effects = list(a = c("1" = 0.5), b = c("1" = 0.5)), family = "poisson",
                 deviation = 0, n_experiments = 2, quiet = TRUE)
  run_t <- function(...) {
    args <- base_t
    changes <- list(...)
    args[names(changes)] <- changes
    do.call(simulate_design, args)
  }
  expect_error(run_t(control_mean = data.frame(day = c(0, 1), control_mean = c(5, 6))),
               "no value for day = 2", class = "must_error_input")
  expect_error(run_t(effects = list(a = data.frame(level = "1", day = 0:2, effect = 0.5),
                                    b = c("1" = 0.5))),
               "not applied yet at its baseline", class = "must_error_input")
  expect_error(run_t(effects = list(a = data.frame(level = "1", day = 1, effect = 0.5),
                                    b = c("1" = 0.5))),
               "no effect for level '1' at day = 2", class = "must_error_input")
  expect_error(run_t(effects = list(a = function(x, depth) 1, b = c("1" = 0.5))),
               "argument 'depth' without a default", class = "must_error_input")
  expect_error(run_t(time_correlation = 0.5), "random_sd = c\\(unit = 0.2\\)",
               class = "must_error_input")
  expect_error(run_t(time_correlation = 1, random_sd = c(unit = 0.2)), "time_correlation",
               class = "must_error_input")
})

test_that("designs with sampling times give rates at each time and over time", {
  jars <- jars_layout(3)
  days <- merge(jars, data.frame(day = c(0, 7, 21)))
  timed <- describe_design(days, c("salinity", "warming"),
                           control = c(salinity = "ambient", warming = "no"), unit = "jar",
                           time = "day", baseline = 0)
  sim <- simulate_design(days, timed, control_mean = 50, effects = jars_effects(),
                         family = "gaussian", parameters = list(sd = 2),
                         deviation = c(0, -0.3), null_models = "AD",
                         random_sd = c(jar = 0.5), time_correlation = 0.5,
                         families = list(gaussian = stats::gaussian()), n_experiments = 3,
                         seed = 5, quiet = TRUE)
  res <- sim$results
  expect_equal(res$time, rep(c("7", "21", "overall"), 2))
  expect_equal(res$quantity, rep(c("type I error", "power"), each = 3))
  expect_equal(res$true_relative, rep(c(0, -0.3), each = 3))
  expect_equal(res$n_estimated, rep(3L, 6))
  expect_equal(sort(unique(sim$experiments$time)), c("21", "7", "overall"))
  expect_equal(nrow(sim$truth), 2 * 4 * 3)
  expect_output(print(sim), "3 sampling times")
  expect_output(print(sim), "overall")
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_equal(unique(plot(sim)$time), "overall")
  expect_equal(unique(plot(sim, time = 7)$time), "7")
  expect_error(plot(sim, time = 3), "time")
})

test_that("autoplot() draws the rates of each null model, a panel per time", {
  skip_if_not_installed("ggplot2", "3.5.0")
  jars <- jars_layout(3)
  days <- merge(jars, data.frame(day = c(0, 7, 21)))
  timed <- describe_design(days, c("salinity", "warming"),
                           control = c(salinity = "ambient", warming = "no"), unit = "jar",
                           time = "day", baseline = 0)
  sim <- simulate_design(days, timed, control_mean = 50, effects = jars_effects(),
                         family = "gaussian", parameters = list(sd = 2),
                         deviation = c(0, -0.3), null_models = c("AD", "MU"),
                         families = list(gaussian = stats::gaussian()), n_experiments = 2,
                         seed = 5, quiet = TRUE)
  local_null_device()
  p <- ggplot2::autoplot(sim)
  expect_s3_class(p, "ggplot")
  expect_identical(unique(p$data$time), "overall")
  expect_true(inherits(p$facet, "FacetNull"))
  expect_identical(p$labels$title, levels(p$data$panel))
  # The significance level as a reference line
  expect_identical(p$layers[[1L]]$data$yintercept, 0.05)
  times <- ggplot2::autoplot(sim, time = c("7", "21"))
  expect_true(inherits(times$facet, "FacetWrap"))
  expect_identical(nlevels(times$data$panel), 2L)
  one <- ggplot2::autoplot(sim, null_model = "MU")
  expect_identical(levels(one$data$model), "MU")
  for (q in list(p, times, one)) {
    expect_identical(q$theme$legend.position, "bottom")
    expect_silent(ggplot2::ggplotGrob(q))
  }
  expect_error(ggplot2::autoplot(sim, time = "3"), "time", class = "must_error_input")
  expect_error(ggplot2::autoplot(sim, set_id = "S09"), "set_id", class = "must_error_input")
  expect_error(ggplot2::autoplot(sim, main = "x"), "Unknown argument",
               class = "must_error_input")
})

test_that("responses whose increase means sensitivity are simulated and analysed", {
  beakers <- expand.grid(insecticide = c("no", "yes"), warming = c("no", "yes"),
                         beaker = 1:3, stringsAsFactors = FALSE)
  design <- describe_design(beakers, c("insecticide", "warming"),
                            control = c(insecticide = "no", warming = "no"))
  survival <- list(insecticide = c(yes = 0.6 / 0.9), warming = c(yes = 0.8 / 0.9))
  # Mortality: the null models, the control mean and the effects are those
  # of survival, and the simulated response is its complement
  frame <- design_model_frame(beakers, design)
  setup <- sim_setup(beakers, design, frame, 0.9, survival, c(0, -0.15), NULL, "BL",
                     "binomial", 3.2, complement = TRUE)
  tab <- setup$truth
  both <- tab$insecticide == "yes" & tab$warming == "yes"
  expect_equal(tab$complement[both], c(0.6 * 0.8 / 0.9, 0.6 * 0.8 / 0.9 - 0.15 * 0.9))
  expect_equal(tab$mean, 1 - tab$complement)
  expect_equal(tab$mean[!both & tab$deviation == 0], c(0.1, 0.2, 0.4))
  # Dead individuals analysed with `sensitivity` give the rates of the
  # survivors analysed without it (the same draws, complemented)
  args <- list(data = beakers, design = design, control_mean = 0.9, effects = survival,
               family = "binomial", parameters = list(trials = 20),
               deviation = c(0, -0.15), null_models = c("BL", "AD"),
               families = list(binomial = stats::binomial()), n_experiments = 3,
               seed = 7, quiet = TRUE)
  dead <- do.call(simulate_design, c(args, list(sensitivity = TRUE)))
  alive <- do.call(simulate_design, args)
  same <- setdiff(names(dead$results), "resolution")
  expect_equal(dead$results[same], alive$results[same])
  # The intervals come from the draws of the model of the complement, which
  # are not the mirror image of those of the survivors: close, not equal.
  expect_equal(dead$results$resolution, alive$results$resolution, tolerance = 0.02)
  expect_equal(dead$experiments$estimate, alive$experiments$estimate)
  expect_equal(dead$results$true_relative, c(0, 0.0370370370, -0.15, -0.1129629630),
               tolerance = 1e-8)
  expect_true(dead$settings$sensitivity)
  expect_output(print(dead), "complement \\(1 - p\\)")
  # Other responses: the additive null model only
  damage <- list(insecticide = c(yes = 2), warming = c(yes = 1.5))
  expect_error(simulate_design(beakers, design, control_mean = 5, effects = damage,
                               family = "poisson", sensitivity = TRUE, deviation = 0,
                               null_models = c("AD", "MU"), quiet = TRUE),
               "only the additive null model", class = "must_error_input")
  expect_error(simulate_design(beakers, design, control_mean = 5, effects = damage,
                               family = "poisson", sensitivity = TRUE, deviation = 0,
                               truth = "MU", quiet = TRUE),
               "only the additive null model", class = "must_error_input")
  ad <- sim_setup(beakers, design, frame, 5, damage, 0.5, NULL, "AD", "poisson", 3.2)$truth
  expect_null(ad$complement)
  expect_equal(ad$mean[ad$insecticide == "yes" & ad$warming == "yes"], 5 * (1 + 1 + 0.5) + 2.5)
})

test_that("the results do not depend on the number of R processes", {
  skip_on_cran()
  skip_if_not(testthat::is_checking(), "needs the installed package (R CMD check)")
  jars <- jars_layout(3)
  design <- jars_design(jars)
  run <- function(cores) {
    simulate_design(jars, design, control_mean = 20, effects = jars_effects(),
                    family = "poisson", deviation = c(0, -0.3), null_models = "MU",
                    families = list(poisson = stats::poisson()), n_experiments = 25,
                    cores = cores, seed = 8, quiet = TRUE)
  }
  one <- run(1)
  two <- run(2)
  expect_equal(two$results, one$results)
  expect_equal(two$experiments, one$experiments)
})

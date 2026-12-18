# Integrity of the analysis when parts of it fail or when the data collide
# with what must expects: resamples and draws that are lost, the domains of
# the null models, reserved and internal names, designs that no longer match
# their data, numeric doses in models fitted outside must, the limits of the
# boundary probabilities and responses that cannot be modelled.

integrity_data <- function() {
  cells <- expand.grid(a = 0:1, b = 0:1)
  d <- cells[rep(1:4, each = 6), ]
  d$id <- seq_len(nrow(d))
  d$y <- rep(c(10, 8, 7, 3), each = 6) + rep(c(-1, -0.6, -0.2, 0.2, 0.6, 1), 4)
  rownames(d) <- NULL
  d
}

integrity_design <- function(d, by = NULL) {
  describe_design(d, c("a", "b"), c(a = 0, b = 0), unit = "id", by = by)
}

integrity_fit <- function(d, design, responses = "y") {
  fit_responses(d, responses, design, families = list(gaussian = stats::gaussian()),
                residual_checks = FALSE, quiet = TRUE, seed = 1)
}

integrity_gradient <- function() {
  g <- expand.grid(a = seq(0, 1, length.out = 5), b = seq(0, 1, length.out = 5), rep = 1:3)
  g$id <- seq_len(nrow(g))
  g$y <- 10 + 3 * g$a + 2 * g$b + 0.1 * sin(seq_len(nrow(g)) * 1.7)
  g
}

# Resampling ----------------------------------------------------------------------

test_that("resamples that cannot be fitted are left out, and too many leave no p-value", {
  d <- integrity_data()
  layout <- rs_layout(data.frame(.s1 = factor(d$a == 1, levels = c(FALSE, TRUE)),
                                 .s2 = factor(d$b == 1, levels = c(FALSE, TRUE))),
                      c(".s1", ".s2"), FALSE)
  Y <- matrix(d$y, ncol = 1L, dimnames = list(NULL, "y"))
  original <- rs_null
  run <- function(failing) {
    calls <- 0L
    local_mocked_bindings(rs_null = function(...) {
      calls <<- calls + 1L
      if (calls %in% failing) {
        stop("injected failure")
      }
      original(...)
    })
    withr::with_seed(1, rs_test(Y, NULL, layout, factor(d$id),
                                list(rs_family("gaussian")), "AD", 99L))
  }
  # The first call fits the observed data; the next 99, the resamples.
  every <- run(2:100)
  expect_true(is.na(every$p_value))
  expect_identical(every$n_boot_valid, 0L)
  expect_match(every$problem, "only 0 of 99 resamples could be fitted")
  few <- run(c(3L, 7L))
  expect_true(is.finite(few$p_value))
  expect_identical(few$n_boot_valid, 97L)
  expect_identical(few$problem, "")
  expect_true(any(grepl("2 of 99 resamples could not be fitted (injected failure)",
                        few$warnings, fixed = TRUE)))
  # The p-value counts the valid resamples only.
  expect_gte(few$p_value, 1 / 98)
})

test_that("community draws that are not finite are left out up to 5% of them", {
  sp <- list(component = "interaction")
  two_valid <- community_summary(0.5, c(rep(NaN, 98), 0.4, 0.6), c(rep(NaN, 98), 0.4, 0.6),
                                 sp, 0.95, Inf, 100)
  expect_identical(two_valid$status, "not_estimable")
  expect_true(is.na(two_valid$p_value))
  expect_match(two_valid$reason, "not finite in 98 of 100 draws")
  set.seed(2)
  draws <- c(rnorm(97, 0.5, 0.1), NaN, NaN, Inf)
  three_lost <- community_summary(0.5, draws, draws, sp, 0.95, Inf, 100)
  expect_identical(three_lost$status, "ok")
  expect_identical(three_lost$note, "nonfinite_draws_dropped")
  expect_equal(three_lost$mc_se, mc_error(three_lost$p_value, 97))
  # The relative deviation of a community interaction is the interaction.
  expect_identical(three_lost$relative, three_lost$estimate)
  expect_identical(c(three_lost$relative_lower, three_lost$relative_upper),
                   c(three_lost$lower, three_lost$upper))
})

# Domains of the null models ------------------------------------------------------

test_that("the stress addition model is not applied where a stressor raises the response", {
  g <- integrity_gradient()
  f <- fit_surfaces(g, "y", integrity_design(g), families = list(gaussian = stats::gaussian()),
                    residual_checks = FALSE, adapt_k = FALSE, k = list(s = 4, ti = 3),
                    quiet = TRUE, seed = 1)
  e <- estimate_surfaces(f, null_models = "SAM", n_grid = 8, n_sim = 200, seed = 1)
  expect_false(any(e$grid$status == "ok"))
  # Points with both stressors: the stressors alone (status "control") have
  # no interaction.
  inside <- e$grid$status != "control"
  expect_true(any(inside))
  expect_true(all(e$grid$status[inside] == "not_applicable"))
  expect_true(all(is.na(e$grid$estimate[inside])))
})

test_that("simulated truths respect the domain of each null model", {
  d <- expand.grid(a = 0:1, b = 0:1, rep = 1:6)
  d$id <- seq_len(nrow(d))
  s <- simulate_design(d, integrity_design(d), control_mean = 20,
                       effects = list(a = c("1" = 0.1), b = c("1" = 0.1)), family = "poisson",
                       truth = "SAM", null_models = "SAM", deviation = 0, n_experiments = 1,
                       families = list(poisson = stats::poisson()),
                       estimate_args = list(n_sim = 100), seed = 1, quiet = TRUE)
  expect_equal(s$results$true_estimate, 0)
  expect_equal(s$results$true_relative, 0)
  expect_error(
    simulate_design(d, integrity_design(d), control_mean = 20,
                    effects = list(a = c("1" = 1.5), b = c("1" = 0.5)), family = "poisson",
                    truth = "SAM", deviation = 0, n_experiments = 1, quiet = TRUE),
    "general stress that reduces the response", class = "must_error_input"
  )
})

# Names ---------------------------------------------------------------------------

test_that("names of output columns and internal names are rejected", {
  x <- rbind(transform(integrity_data(), null_model = "spring"),
             transform(integrity_data(), null_model = "lake"))
  x$id <- seq_len(nrow(x))
  expect_error(integrity_design(x, by = "null_model"), class = "must_error_input")
  d <- integrity_data()
  d$.time <- d$y
  expect_error(integrity_fit(d, integrity_design(d), ".time"), "start with a dot",
               class = "must_error_input")
  names(d)[names(d) == "a"] <- ".a"
  expect_error(describe_design(d, c(".a", "b"), c(.a = 0, b = 0), unit = "id"),
               "start with a dot", class = "must_error_input")
  dup <- integrity_data()
  dup <- cbind(dup, dup["y"])
  expect_error(integrity_design(dup), "several columns named", class = "must_error_input")
})

test_that("a design describes only data with its structure", {
  d <- integrity_data()
  design <- integrity_design(d)
  # The same units relabelled: each now spans four treatment combinations.
  d$id <- rep(1:6, 4)
  expect_error(integrity_fit(d, design), "does not have the structure",
               class = "must_error_input")
  # New values of the response do not change the structure.
  d <- integrity_data()
  d$y <- d$y + 1
  expect_identical(integrity_fit(d, design)$fits$y$status, "ok")
  # A duplicate sample changes the replication although its labels already
  # occur in the design. Reordering the original samples is harmless.
  expect_error(design_model_frame(rbind(d, d[1L, ]), design),
               "does not have the structure", class = "must_error_input")
  expect_equal(nrow(design_model_frame(d[nrow(d):1L, ], design)), nrow(d))
  subsamples <- rbind(d, d)
  subsample_design <- integrity_design(subsamples)
  expect_equal(nrow(design_model_frame(subsamples, subsample_design)), nrow(subsamples))
  expect_error(design_model_frame(subsamples[-1L, ], subsample_design),
               "does not have the structure", class = "must_error_input")
})

test_that("label separators cannot merge distinct treatments or groups", {
  d <- integrity_data()
  d$a <- as.character(d$a)
  d$b <- as.character(d$b)
  d$a[d$a == "1" & d$b == "0"] <- "1 | b=2"
  expect_error(integrity_design(d), "Recode the levels of 'a' that contain ' | ' ('1 | b=2')",
               fixed = TRUE, class = "must_error_input")
  names(d)[names(d) == "a"] <- "a x c"
  expect_error(describe_design(d, c("a x c", "b"), c(`a x c` = "0", b = "0"), unit = "id"),
               "Rename the stressor column 'a x c'", fixed = TRUE, class = "must_error_input")
  d <- integrity_data()
  names(d)[names(d) == "a"] <- "a=c"
  expect_error(describe_design(d, c("a=c", "b"), c(`a=c` = 0, b = 0), unit = "id"),
               "cannot contain '='", fixed = TRUE, class = "must_error_input")
  d <- integrity_data()
  d$id <- paste0(d$id, "\r")
  expect_error(integrity_design(d), "Recode the levels of 'id' that contain carriage returns",
               fixed = TRUE, class = "must_error_input")
  d <- integrity_data()
  d$site <- "lake || a=0"
  expect_error(integrity_design(d, by = "site"), "contain ' || ' ('lake || a=0')",
               fixed = TRUE, class = "must_error_input")
})

test_that("designs saved by earlier versions keep describing their own data", {
  # Before must 0.5.1 a design kept each key of its structure once. Without a
  # unit, the replicates of a treatment share their key.
  d <- integrity_data()
  design <- describe_design(d, c("a", "b"), c(a = 0, b = 0))
  old <- design
  old$structure <- unique(old$structure)
  expect_lt(length(old$structure), old$n_rows)
  expect_equal(nrow(design_model_frame(d, old)), nrow(d))
  expect_error(design_model_frame(rbind(d, d[1L, ]), old), "does not have the structure",
               class = "must_error_input")
  expect_error(design_model_frame(d[-1L, ], old), "does not have the structure",
               class = "must_error_input")
  # The new structure keeps the replicates.
  expect_length(design$structure, nrow(d))
  expect_error(design_model_frame(d[-1L, ], design), "does not have the structure",
               class = "must_error_input")
})

test_that("models fitted outside must distinguish small numeric doses", {
  skip_if_not_installed("emmeans")
  d <- integrity_data()
  d$a <- d$a * 1e-10
  d$b <- d$b * 1e-10
  design <- integrity_design(d)
  m <- stats::lm(y ~ factor(a) * factor(b), data = d)
  est <- estimate_interactions(m, design, inference = "delta", seed = 1)
  net <- est$estimates[est$estimates$component == "interaction", ]
  expect_equal(net$estimate, 3 - 8 - 7 + 10, tolerance = 1e-8)
  expect_identical(match_numeric(c(1, 2, 3), c(3, 1 + 1e-12, 2)), c(2L, 3L, 1L))
  expect_identical(match_numeric(1, c(1 + 1e-12, 1 - 1e-12)), NA_integer_)
})

# Models --------------------------------------------------------------------------

test_that("boundary probabilities of the negative binomial tend to the Poisson ones", {
  expect_equal(prob_boundary_obs("nbinom1", 1, NA, 1e-18, NA, "zero"), exp(-1),
               tolerance = 1e-10)
  expect_equal(prob_boundary_obs("nbinom2", 1, NA, 1e18, NA, "zero"), exp(-1),
               tolerance = 1e-10)
  expect_equal(nb_zero_probability(2, 3, "nbinom2"), (3 / (3 + 2))^3)
  expect_equal(nb_zero_probability(2, 0.5, "nbinom1"), (1 + 0.5)^(-2 / 0.5))
})

test_that("a response that cannot be modelled fails alone", {
  d <- integrity_data()
  d$partial <- ifelse(d$a == 0 & d$b == 0, d$y, NA_real_)
  fit <- integrity_fit(d, integrity_design(d), c("y", "partial"))
  expect_identical(fit$fits$y$status, "ok")
  expect_identical(fit$fits$partial$status, "failed")
  expect_match(fit$fits$partial$reason, "single treatment combination")
})

test_that("a quasi family given alone is selected without AIC", {
  g <- integrity_gradient()
  f <- fit_surfaces(g, "y", integrity_design(g),
                    families = list(quasi = stats::quasi(link = "identity",
                                                         variance = "constant")),
                    residual_checks = FALSE, adapt_k = FALSE, k = list(s = 4, ti = 3),
                    quiet = TRUE, seed = 1)
  expect_identical(f$fits$y$status, "ok")
})

test_that("the null models compared in plots keep the community estimates", {
  d <- integrity_data()
  d$sp1 <- round(d$y * 3)
  d$sp2 <- rep(c(15, 20, 11, 14), each = 6) + rep(c(-3, -2, -1, 1, 2, 3), 4)
  f <- fit_responses(d, c("sp1", "sp2"), integrity_design(d),
                     families = list(poisson = stats::poisson()), residual_checks = FALSE,
                     quiet = TRUE, seed = 1)
  e <- estimate_community(f, properties = "abundance", n_sim = 200, seed = 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  plotted <- plot(e, type = "models", response = "abundance")
  actual <- e$estimates[e$estimates$component == "interaction", ]
  expect_equal(plotted$estimate, actual$estimate[match(plotted$null_model, actual$null_model)])
})

test_that("the advice on concentration addition counts sets estimated from curves", {
  cells <- rbind(data.frame(a = 0, b = 0), data.frame(a = c(1, 2), b = 0),
                 data.frame(a = 0, b = c(1, 2)), data.frame(a = c(0.5, 1.5), b = c(0.5, 1.5)))
  d <- cells[rep(seq_len(nrow(cells)), each = 4), ]
  d$id <- seq_len(nrow(d))
  s <- suggest_null_models(integrity_design(d), similar_action = TRUE, stressor_effect = TRUE,
                           effects = c(a = 0.2, b = 0.2))
  ca <- s$models[s$models$null_model == "CA", ]
  expect_identical(ca$design, "yes")
  # Without sets of the stressors alone at their doses, the other null models
  # cannot be estimated.
  expect_true(all(s$models$design[s$models$null_model != "CA"] == "no"))
})

test_that("boundary tests flag random structures they only approximate", {
  set.seed(4)
  d <- data.frame(y = stats::rpois(60, 3), g1 = factor(rep(1:12, 5)),
                  g2 = factor(rep(1:5, each = 12)))
  one <- suppressWarnings(glmmTMB::glmmTMB(y ~ 1 + (1 | g1), family = stats::poisson,
                                           data = d))
  two <- suppressWarnings(glmmTMB::glmmTMB(y ~ 1 + (1 | g1) + (1 | g2),
                                           family = stats::poisson, data = d))
  rows <- data.frame(.row = 1:3)
  expect_false(boundary_parameters(one, rows)$approximate)
  expect_true(boundary_parameters(two, rows)$approximate)
})

test_that("contrast sets enumerate only the subsets of the sizes needed", {
  expect_identical(all_subsets(3), list(integer(0), 1L, 2L, 3L, c(1L, 2L), c(1L, 3L),
                                        c(2L, 3L), 1:3))
  expect_identical(all_subsets(4, 2L, 2L), utils::combn(4, 2, simplify = FALSE))
  expect_length(all_subsets(30, 2L, 2L), choose(30, 2))
})

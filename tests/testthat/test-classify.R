test_that("the reduced rules reproduce the 45 rows of Piggott et al. (2015, Table 1)", {
  # Typed from Table 1 (p. 1541): for each interaction type, the rows for an
  # interaction coded ++, +, 0, - and --.
  types <- list(
    c("+", "+"), c("-", "-"), c("+", "-"), c("-", "+"), c("0", "-"),
    c("-", "0"), c("+", "0"), c("0", "+"), c("0", "0")
  )
  classes <- list(
    c("+S", "+S", "AD", "+A", "-S"),  # double positive
    c("+S", "-A", "AD", "-S", "-S"),  # double negative
    c("+S", "-A", "AD", "+A", "-S"),  # opposing
    c("+S", "-A", "AD", "+A", "-S"),  # opposing
    c("+S", "-A", "AD", "-S", "-S"),  # negative neutral
    c("+S", "-A", "AD", "-S", "-S"),  # negative neutral
    c("+S", "+S", "AD", "+A", "-S"),  # positive neutral
    c("+S", "+S", "AD", "+A", "-S"),  # positive neutral
    c("+S", "+S", "AD", "-S", "-S")   # double neutral
  )
  codes <- c("++", "+", "0", "-", "--")
  for (k in seq_along(types)) {
    got <- vapply(codes, function(i) piggott_class(types[[k]], i), character(1))
    expect_equal(unname(got), classes[[k]], label = paste(types[[k]], collapse = ""))
  }
})

test_that("strong interactions follow the legend of Table 1", {
  # Mixture positive although both stressors are negative
  expect_equal(strong_interaction_code("+", singles = c(-1, -2), combined = 0.5,
                                       interaction = 3.5), "++")
  # Interaction larger than both single effects in absolute value
  expect_equal(strong_interaction_code("+", singles = c(-1, -2), combined = -0.5,
                                       interaction = 2.5), "++")
  expect_equal(strong_interaction_code("+", singles = c(-1, -2), combined = -2.5,
                                       interaction = 0.5), "+")
  expect_equal(strong_interaction_code("-", singles = c(1, 2), combined = -0.5,
                                       interaction = -3.5), "--")
  expect_equal(strong_interaction_code("0", singles = c(1, 2), combined = 9,
                                       interaction = 6), "0")
  # An infinite interaction (MU with a combination of zeros) is strong
  expect_equal(strong_interaction_code("-", singles = c(-0.1, 0.2), combined = -Inf,
                                       interaction = -Inf), "--")
})

test_that("the rules extend to any number of single effects", {
  expect_equal(piggott_class(c("+", "0", "-"), "+"), "-A")
  expect_equal(piggott_class(c("+", "0", "0"), "+"), "+S")
  expect_equal(piggott_class(c("+", "0", "-"), "-"), "+A")
  expect_equal(piggott_class(c("-", "-", "0"), "-"), "-S")
  expect_equal(piggott_class(c("-", "-", "0"), "0"), "AD")
  expect_equal(strong_interaction_code("+", singles = c(1, 2, 3), combined = 3.5,
                                       interaction = 1), "++")
  expect_equal(strong_interaction_code("+", singles = c(1, 2, 3), combined = 2.5,
                                       interaction = 1), "+")
  expect_true(is.na(piggott_class(c("+", NA), "+")))
})

test_that("a strong negative deviation is classified as negative synergism", {
  d <- two_by_two_gaussian(means = c(20, 15, 15, 2), dev = c(-0.2, -0.1, 0, 0.1, 0.2))
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU", "DO"), n_sim = 4000, seed = 3)
  cls <- classify_interactions(est)
  ad <- cls[cls$null_model == "AD", ]
  expect_equal(ad$code_a, "-")
  expect_equal(ad$code_b, "-")
  expect_equal(ad$code_interaction, "--")
  expect_equal(ad$class, "-S")
  expect_match(ad$meaning, "more negative")
  expect_equal(cls$status[cls$null_model == "DO"], "not_applicable")
})

test_that("sets of three stressors are classified from their net deviation", {
  d <- three_way_gaussian()
  des <- describe_design(d, c("n", "s", "f"), control = c(n = "0", s = "0", f = "0"),
                         unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = "AD", inference = "delta")
  cls <- classify_interactions(est)
  expect_equal(nrow(cls), 4L)
  expect_true(all(cls$status == "ok"))
  three <- cls[cls$order == 3L, ]
  expect_equal(three$estimand, "net")
  expect_true(is.na(three$code_a))
  expect_equal(lengths(strsplit(three$single_codes, "; ", fixed = TRUE)), 3L)
  expect_match(three$pattern, "^n . \\| s . \\| f . \\| i ")
  e <- est$estimates
  piece <- e[e$order == 3L & e$component == "interaction" & e$estimand == "net", ]
  single <- e[e$order == 3L & e$component == "single", ]
  codes <- vapply(seq_len(nrow(single)), function(i) {
    effect_code(single$estimate[[i]], single$p_adjusted[[i]], 0.05)
  }, character(1))
  code_i <- strong_interaction_code(
    effect_code(piece$estimate, piece$p_adjusted, 0.05), single$estimate,
    e$estimate[e$order == 3L & e$component == "combined"], piece$estimate
  )
  expect_equal(three$class, piggott_class(codes, code_i))
})

test_that("borderline classes are flagged from the Monte Carlo error", {
  near <- data.frame(estimate = 1, p_value = 0.049, p_adjusted = 0.049, mc_se = 0.002)
  far <- data.frame(estimate = 1, p_value = 0.01, p_adjusted = 0.01, mc_se = 0.001)
  expect_true(is_borderline(near, alpha = 0.05))
  expect_false(is_borderline(far, alpha = 0.05))
  expect_false(is_borderline(transform(near, mc_se = NA_real_), alpha = 0.05))
})

test_that("combinations with only zeros are classified, and not_applicable rows are kept", {
  d <- zero_combination_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU", "DO"), n_sim = 2000, seed = 1,
                               sensitivity = "y")
  cls <- classify_interactions(est)
  ad <- cls[cls$null_model == "AD", ]
  expect_equal(ad$status, "ok")
  expect_equal(ad$class, "-S")
  expect_equal(cls$status[cls$null_model == "MU"], "not_applicable")
  est2 <- estimate_interactions(fit, null_models = c("AD", "MU", "DO"), n_sim = 2000, seed = 1)
  mu <- classify_interactions(est2)
  mu <- mu[mu$null_model == "MU", ]
  expect_equal(mu$code_interaction, "--")
  expect_equal(mu$class, "-S")
})

test_that("Bliss interactions are classified against the product of relative effects", {
  d <- two_by_two_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "count", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("MU", "BL"), n_sim = 2000, seed = 1)
  cls <- classify_interactions(est)
  bl <- cls[cls$null_model == "BL", ]
  mu <- cls[cls$null_model == "MU", ]
  expect_equal(bl$status, "ok")
  expect_equal(bl$scale, "response / control")
  # Same tests as MU, so the same codes and class
  expect_equal(bl[c("code_a", "code_b", "code_interaction", "class")],
               mu[c("code_a", "code_b", "code_interaction", "class")], ignore_attr = TRUE)
  expect_match(bl$meaning, "Bliss independence expectation")
  sam <- classify_interactions(estimate_interactions(fit, null_models = "SAM", n_sim = 2000,
                                                     seed = 1))
  expect_equal(sam$status, "ok")
  expect_match(sam$meaning, "stress addition expectation")
})

test_that("classify_interactions() checks its input", {
  expect_error(classify_interactions(list()), class = "must_error_input")
})

test_that("the support of a class is the share of draws that give the same class", {
  # Draws coded as in draw_patterns(): signs of the two single effects and of
  # the interaction, then whether the combined effect lies above (P) or below
  # (N) every single effect or the interaction exceeds them in absolute value.
  patterns <- data.frame(pattern = c("--+pN", "---pN", "--+PN", "-++pn"),
                         n = c(90L, 4L, 5L, 1L), stringsAsFactors = FALSE)
  # Both single effects significant: "--+" is -A unless strong (P): +S; a
  # positive interaction with one negative effect ("-++") is -A too.
  expect_equal(class_support(patterns, c(TRUE, TRUE), "-A"), 91 / 100)
  expect_equal(class_support(patterns, c(TRUE, TRUE), "+S"), 5 / 100)
  # Second effect not significant: it stays "0" whatever its sign.
  expect_equal(class_support(patterns, c(TRUE, FALSE), "-A"), 91 / 100)
  # Neither significant: a positive interaction is +S, a strong negative -S.
  expect_equal(class_support(patterns, c(FALSE, FALSE), "+S"), 96 / 100)
  expect_true(is.na(class_support(patterns, c(TRUE, TRUE), "AD")))
  expect_true(is.na(class_support(NULL, c(TRUE, TRUE), "-A")))
  # The patterns of a set from its draws.
  comp <- list(singles = list(c(-1, -1, -1, 1), c(-2, -2, -2, -2)),
               combined = c(-1.5, -3.5, -4, 1),
               interaction = c(1.5, -0.5, -1, 2))
  p <- draw_patterns(comp)
  expect_setequal(p$pattern, c("--+pn", "---pN", "+-+pn"))
  expect_equal(p$n[match(c("--+pn", "---pN", "+-+pn"), p$pattern)], c(1L, 2L, 1L))
  comp$interaction[1:2] <- NaN
  expect_null(draw_patterns(comp))
})

test_that("classes come with their support, magnitude and conclusion", {
  d <- two_by_two_gaussian(means = c(20, 15, 15, 2), dev = c(-0.2, -0.1, 0, 0.1, 0.2))
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU", "DO"), n_sim = 2000, seed = 3)
  expect_true(all(c("pattern", "n") %in% names(est$diagnostics$class_draws)))
  expect_true(all(tapply(est$diagnostics$class_draws$n, est$diagnostics$class_draws$null_model,
                         sum) == 2000))
  cls <- classify_interactions(est)
  ad <- cls[cls$null_model == "AD", ]
  expect_equal(ad$class, "-S")
  expect_gt(ad$class_support, 0.9)
  expect_lte(ad$class_support, 1)
  net <- est$estimates[est$estimates$component == "interaction", ]
  expect_equal(cls$relative, net$relative[match(cls$null_model, net$null_model)])
  expect_equal(cls$relative_lower, net$relative_lower[match(cls$null_model, net$null_model)])
  expect_identical(ad$conclusion, "deviation (relevance not assessed)")
  # Dominance has no class, but its deviation has a magnitude and a conclusion.
  do <- cls[cls$null_model == "DO", ]
  expect_true(is.na(do$class) && is.na(do$class_support))
  expect_false(is.na(do$conclusion))
  # No draws with the delta method.
  delta <- classify_interactions(estimate_interactions(fit, null_models = "AD",
                                                       inference = "delta"))
  expect_true(is.na(delta$class_support))
  expect_identical(delta$class, "-S")
  # Objects made before the draws were kept are still classified.
  old <- est
  old$diagnostics$class_draws <- NULL
  expect_true(all(is.na(classify_interactions(old)$class_support)))
})

test_that("without a margin, interactions without a detected deviation are inconclusive", {
  expect_identical(interaction_conclusion(0.01, NA, 0.05, FALSE),
                   "deviation (relevance not assessed)")
  expect_identical(interaction_conclusion(0.4, NA, 0.05, FALSE), "inconclusive")
  expect_identical(interaction_conclusion(0.4, "equivalent", 0.05, TRUE), "equivalent")
  expect_identical(interaction_conclusion(0.01, "negligible", 0.05, TRUE),
                   "negligible deviation")
  expect_identical(interaction_conclusion(NA, NA, 0.05, FALSE), NA_character_)
  d <- two_by_two_gaussian()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU"), n_sim = 2000, seed = 1,
                               margin = 0.25)
  cls <- classify_interactions(est)
  expect_identical(cls$conclusion,
                   ifelse(cls$verdict == "negligible", "negligible deviation", cls$verdict))
})

test_that("print() and summary() show the class with its magnitude and conclusion", {
  d <- two_by_two_gaussian(means = c(20, 15, 15, 2), dev = c(-0.2, -0.1, 0, 0.1, 0.2))
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU"), n_sim = 2000, seed = 3)
  expect_output(print(est), "Net deviations \\(2 rows\\)")
  expect_output(print(est), "deviation \\(relevance not assessed\\)")
  sm <- summary(est)
  expect_true(all(c("class", "class_support", "relative", "conclusion") %in%
                    names(sm$deviations)))
  expect_output(print(sm), "Net interactions, in the order of the design")
  expect_output(print(sm), "Resolution: the intervals spanned")
  expect_true(all(c("resolution", "min_margin") %in% names(sm$deviations)))
  expect_output(print(sm), "No equivalence margin")
  expect_equal(format_with_interval(-0.3214, -0.4801, NA), "-0.32")
  expect_equal(format_with_interval(c(-0.3214, NA), c(-0.4801, NA), c(-0.1512, NA)),
               c("-0.32 [-0.48, -0.15]", ""))
})

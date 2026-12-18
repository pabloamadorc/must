plan_template_2x2 <- function(units = 3L) {
  d <- expand.grid(a = c("0", "1"), b = c("0", "1"), rep = seq_len(units),
                   stringsAsFactors = FALSE)
  d$id <- paste(d$a, d$b, d$rep)
  d
}

test_that("plan_template() copies one unit of each combination, with all its times", {
  d <- repeated_counts()
  design <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "tank",
                            time = "day")
  t5 <- plan_template(d, design, 5L)
  expect_equal(nrow(t5), 4L * 5L * 3L)
  expect_equal(as.vector(table(paste(t5$a, t5$b))), rep(15L, 4))
  expect_equal(length(unique(t5$tank)), 20L)
  expect_true(all(table(t5$tank) == 3L))
  redescribed <- plan_design(t5, design$spec)
  expect_equal(redescribed$spec$time, "day")
  expect_equal(range(redescribed$cells$n_units), c(5L, 5L))
})

test_that("plan_units() simulates each number of units and finds the one that reaches a target", {
  d <- plan_template_2x2()
  design <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  plan <- plan_units(d, design, units = c(6, 3), control_mean = 50,
                     effects = list(a = c("1" = 0.6), b = c("1" = 0.7)),
                     family = "gaussian", parameters = list(sd = 10), deviation = c(0, 0.3),
                     families = list(gaussian = stats::gaussian()), n_experiments = 8,
                     estimate_args = list(n_sim = 300), target = 0.4, seed = 1, quiet = TRUE)
  expect_s3_class(plan, "must_plan")
  expect_equal(plan$settings$units, c(3L, 6L))
  expect_named(plan$simulations, c("3", "6"))
  expect_equal(names(plan$results)[[1L]], "units")
  expect_true(all(c("resolution", "exaggeration", "wrong_sign") %in% names(plan$results)))
  res <- plan$results
  # More units, finer resolution.
  r3 <- stats::median(res$resolution[res$units == 3])
  r6 <- stats::median(res$resolution[res$units == 6])
  expect_lt(r6, r3)
  # The number of units of each simulated design.
  expect_equal(plan$simulations[["6"]]$design$cells$n_units, rep(6L, 4))
  tg <- plan$target
  expect_equal(nrow(tg), 1L)
  expect_true(all(c("resolution_3", "resolution_6", "units_needed") %in% names(tg)))
  expected_needed <- c(3L, 6L)[c(tg$resolution_3, tg$resolution_6) <= 0.4][1L]
  expect_identical(tg$units_needed, expected_needed)
  expect_output(print(plan), "units per treatment combination")
  expect_output(print(plan), "Fewest units for a resolution of at most 0.4")
  local_null_device()
  drawn <- plot(plan)
  expect_true(all(drawn$units %in% c(3L, 6L)))
  expect_true(all(drawn$set_id == "S01"))
})

test_that("plan_units() refuses what it cannot plan", {
  d <- plan_template_2x2()
  design <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  args <- list(control_mean = 50, effects = list(a = c("1" = 0.6), b = c("1" = 0.7)),
               family = "gaussian", parameters = list(sd = 10), deviation = 0)
  expect_error(do.call(plan_units, c(list(d, design, units = 1), args)),
               "at least 2", class = "must_error_input")
  expect_error(do.call(plan_units, c(list(d, design, units = 2.5), args)),
               "whole numbers", class = "must_error_input")
  expect_error(plan_units(d, design, units = 3, 50), "named arguments",
               class = "must_error_input")
  blocks <- d
  blocks$block <- rep(c("B1", "B2", "B3"), each = 4)
  grouped <- describe_design(blocks, c("a", "b"), control = c(a = "0", b = "0"), unit = "id",
                             groups = "block")
  expect_error(do.call(plan_units, c(list(blocks, grouped, units = 3), args)),
               "groups", class = "must_error_input")
})

# plot() of must_interactions: what each type draws (returned invisibly),
# the labels and classes, the restored settings and the errors; and their
# ggplot2 versions (autoplot()). Figures go to a null device.

counts_estimates <- function(null_models = c("AD", "MU", "DO")) {
  d <- two_by_two_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "count", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  estimate_interactions(fit, null_models = null_models, n_sim = 500, seed = 1)
}

repeated_estimates <- function() {
  d <- repeated_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"),
                         unit = "tank", time = "day")
  fit <- fit_responses(d, "count", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  estimate_interactions(fit, null_models = c("AD", "MU"), inference = "delta")
}

three_way_estimates <- function() {
  d <- three_way_gaussian()
  des <- describe_design(d, c("n", "s", "f"), control = c(n = "0", s = "0", f = "0"),
                         unit = "id")
  fit <- fit_responses(d, "y", des, families = list(gaussian = stats::gaussian()),
                       residual_checks = FALSE, quiet = TRUE)
  estimate_interactions(fit, null_models = c("AD", "DO"), n_sim = 500, seed = 1)
}

test_that("the default plot shows how each interaction arises from the single effects", {
  est <- counts_estimates()
  local_null_device()
  out <- expect_invisible(plot(est))
  expect_identical(out$component, c("single", "single", "expected", "combined", "interaction"))
  expect_identical(out$stressor, c("a", "b", NA, NA, NA))
  # The first null model estimated that gives single effects
  expect_true(all(out$null_model == "AD"))
  e <- est$estimates[est$estimates$null_model == "AD", ]
  expect_equal(out$estimate[out$component == "single"], e$estimate[e$component == "single"])
  component <- function(x) out$estimate[out$component == x]
  expected <- component("combined") - component("interaction")
  expect_equal(out$estimate[out$component == "expected"], expected)
  # The expected combined effect is drawn with its interval from the estimates
  ex <- e[e$component == "expected", ]
  expect_equal(out$lower[out$component == "expected"], ex$lower)
  expect_equal(out$upper[out$component == "expected"], ex$upper)
  expect_true(is.na(out$p_adjusted[out$component == "expected"]))
  # Estimates made before the expected combined effect had rows: the point only
  old <- est
  old$estimates <- old$estimates[old$estimates$component != "expected", ]
  out_old <- plot(old)
  expect_equal(out_old$estimate[out_old$component == "expected"], expected)
  expect_true(is.na(out_old$lower[out_old$component == "expected"]))
  cls <- classify_interactions(est)
  code <- unname(plot_codes[cls$class[cls$null_model == "AD"]])
  expect_identical(out$class_code, c("", "", "", "", code))
  expect_true(all(out$page == 1L))
  # MU on its own scale
  mu <- plot(est, null_model = "MU")
  expect_equal(mu$estimate[mu$component == "interaction"],
               est$estimates$estimate[est$estimates$null_model == "MU" &
                                         est$estimates$component == "interaction"])
})

test_that("pure interactions are drawn without an expected combined effect and without class", {
  est <- three_way_estimates()
  local_null_device()
  out <- plot(est, estimand = "pure")
  expect_identical(out$component, c("single", "single", "single", "combined", "interaction"))
  expect_identical(out$class_code[out$component == "interaction"], "n/a")
  # Net interactions of the four sets, three per page
  net <- plot(est, per_page = 3)
  expect_equal(sum(net$component == "interaction"), 4L)
  expect_identical(sort(unique(net$page)), 1:2)
  # Without `per_page`, as many as fit in the height of the device
  grDevices::pdf(NULL, width = 7, height = 4)
  small <- plot(est)
  grDevices::dev.off()
  expect_gt(max(small$page), 1L)
  expect_error(plot(counts_estimates("AD"), estimand = "pure"), "three or more stressors",
               class = "must_error_input")
})

test_that("type = \"interactions\" draws one row per interaction, on either scale", {
  est <- repeated_estimates()
  local_null_device()
  out <- plot(est, type = "interactions")
  e <- est$estimates
  int <- e[e$null_model == "AD" & e$component == "interaction", ]
  expect_equal(nrow(out), nrow(int))
  # Sampling times in numeric order, then their average
  expect_identical(out$time, c("7", "14", "21", "overall"))
  rel <- plot(est, type = "interactions", null_model = "MU", scale = "relative")
  mu <- e[e$null_model == "MU" & e$component == "interaction", ]
  expect_equal(rel$estimate, mu$relative[match(rel$time, mu$time)])
  expect_equal(rel$lower, mu$relative_lower[match(rel$time, mu$time)])
  grouped <- plot(est, type = "interactions", group_by = "set", time = c("21", "7"))
  expect_identical(grouped$time, c("7", "21"))
  # The dominance model draws interactions, which have no class
  do <- plot(counts_estimates(), type = "interactions", null_model = "DO")
  expect_identical(do$class_code, "n/a")
})

test_that("with a margin, the interactions show their verdict and the relative plots a band", {
  d <- two_by_two_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "count", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU", "DO"), n_sim = 500, seed = 1,
                               margin = 0.3)
  local_null_device()
  int <- est$estimates[est$estimates$component == "interaction", ]
  expected <- interaction_verdict(int$p_adjusted, int$p_equivalence_adjusted, int$status,
                                  0.05, has_margin = TRUE)
  models <- plot(est, type = "models")
  expect_identical(models$verdict, expected[match(models$null_model, int$null_model)])
  rel <- plot(est, type = "interactions", null_model = "MU", scale = "relative")
  expect_identical(rel$verdict, expected[int$null_model == "MU"])
  # The effects plot keeps the points of the tests.
  expect_true(all(is.na(plot(est)$verdict)))
  # Without a margin, no verdicts.
  expect_true(all(is.na(plot(counts_estimates(), type = "models")$verdict)))
  expect_identical(verdict_symbol("negligible"), list(pch = 22, filled = TRUE))
  expect_identical(verdict_symbol("inconclusive"), list(pch = 21, filled = FALSE))
  skip_if_not_installed("ggplot2", "3.5.0")
  g <- ggplot2::autoplot(est, type = "models")
  expect_s3_class(g$layers[[1L]]$geom, "GeomRect")
  expect_true(all(as.character(g$data$test) %in% c(verdict_labels, "p not available")))
  plain <- ggplot2::autoplot(est, type = "interactions", null_model = "MU")
  expect_false(inherits(plain$layers[[1L]]$geom, "GeomRect"))
  banded <- ggplot2::autoplot(est, type = "interactions", null_model = "MU", scale = "relative")
  expect_s3_class(banded$layers[[1L]]$geom, "GeomRect")
})

test_that("type = \"models\" draws the relative deviation under each null model", {
  est <- counts_estimates()
  local_null_device()
  out <- plot(est, type = "models")
  expect_identical(out$null_model, c("AD", "MU", "DO"))
  int <- est$estimates[est$estimates$component == "interaction", ]
  expect_equal(out$estimate, int$relative[match(out$null_model, int$null_model)])
  expect_identical(out$class_code[out$null_model == "DO"], "n/a")
  cls <- classify_interactions(est)
  expect_identical(out$class_code[out$null_model == "MU"],
                   unname(plot_codes[cls$class[cls$null_model == "MU"]]))
  two <- plot(est, type = "models", null_model = c("MU", "AD"), classes = "none")
  expect_identical(two$null_model, c("MU", "AD"))
  # One block per set and time; four per page by default
  rep_est <- repeated_estimates()
  expect_true(all(plot(rep_est, type = "models")$page == 1L))
  pages <- plot(rep_est, type = "models", per_page = 3)
  expect_identical(pages$page, rep(1:2, c(6L, 2L)))
})

test_that("type = \"time\" draws each set over the sampling times, without the average", {
  est <- repeated_estimates()
  local_null_device()
  out <- plot(est, type = "time", null_model = "MU")
  expect_false("overall" %in% out$time)
  expect_identical(unique(out$component), c("single", "expected", "combined", "interaction"))
  expect_equal(sum(out$component == "interaction"), 3L)
  e <- est$estimates
  ex <- e[e$component == "expected" & e$null_model == "MU" & e$time != "overall", ]
  expect_equal(out$lower[out$component == "expected"], ex$lower)
  expect_true(all(is.finite(out$upper[out$component == "expected"])))
  int <- out[out$component == "interaction", ]
  expect_true(all(int$class_code %in% c(plot_codes, "NC")))
  expect_true(all(out$page == 1L))
  expect_error(plot(est, type = "time", time = "overall"), "other than \"overall\"",
               class = "must_error_input")
  expect_error(plot(counts_estimates(), type = "time"), "sampling times",
               class = "must_error_input")
})

test_that("series at the same time are drawn apart, within the gap between times", {
  shift <- series_shift(4L, c(10, 24, 38), c(8, 40))
  expect_equal(shift, -rev(shift))
  expect_equal(diff(shift), rep(0.012 * 32, 3))
  # Close times: all series within half of the shortest gap
  close <- series_shift(7L, c(0, 1, 30), c(-2, 32))
  expect_lte(diff(range(close)), 0.5 * 1)
  expect_equal(series_shift(3L, 7, c(6.5, 7.5)), c(-0.012, 0, 0.012))
})

test_that("combinations with only zeros and infinite estimates are drawn", {
  d <- zero_combination_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU"), n_sim = 500, seed = 1)
  local_null_device()
  out <- plot(est, null_model = "MU")
  expect_true(any(out$status == "boundary"))
  expect_true(any(is.infinite(out$estimate)))
  expect_silent(plot(est, type = "interactions", null_model = "MU"))
  expect_silent(plot(est, type = "models"))
})

test_that("sets are labelled by the levels of their stressors, or as given", {
  est <- three_way_estimates()
  d <- est$estimates[est$estimates$component == "interaction" &
                       est$estimates$estimand == "net" & est$estimates$null_model == "AD", ]
  opts <- list(label_style = "full", stressor_labels = NULL, labels = NULL)
  full <- plot_set_labels(d, opts)
  expect_identical(full[d$order == 3L], "n: 1 + s: 1 + f: 1")
  levels_only <- plot_set_labels(d, modifyList(opts, list(label_style = "levels")))
  expect_identical(levels_only[d$order == 3L], "1 + 1 + 1")
  named <- modifyList(opts, list(stressor_labels = c(n = "Nitrate"),
                                 labels = stats::setNames("All three", d$set_id[d$order == 3L])))
  out <- plot_set_labels(d, named)
  expect_identical(out[d$order == 3L], "All three")
  expect_match(out[d$order == 2L & grepl("n=1", d$levels) & grepl("s=1", d$levels)],
               "^Nitrate: 1 \\+ s: 1$")
  short <- list(label_style = "short", stressor_labels = c(n = "nitrate"), labels = NULL)
  expect_match(plot_set_labels(d, short)[d$order == 3L], "^nitr: 1 \\+ s: 1 \\+ f: 1$")
  # The background, in brackets
  bg <- d[1L, ]
  bg$stressors <- "s x f"
  bg$background <- "n=1"
  expect_identical(plot_set_labels(bg, opts), "s: 1 + f: 1 [n: 1]")
})

test_that("the rows, wrapped labels and headers of a page do not overlap", {
  line <- 0.16
  n_text <- c(1, 2, 2, 1, 1)
  n_head <- c(2, 0, 0, 1, 0)
  pos <- forest_layout(n_text, n_head, height = 3, line = line)
  half <- function(n) n * line / 2 / (3 / pos$top)
  top <- pos$y + half(n_text)
  bottom <- pos$y - half(n_text)
  expect_true(all(bottom[-5] >= top[-1]))
  heads <- which(n_head > 0)
  expect_true(all(pos$y_head[heads] - half(n_head[heads]) >= top[heads]))
  expect_true(pos$y_head[[4]] + half(n_head[[4]]) <= bottom[[3]])
  expect_true(pos$y_head[[1]] + half(n_head[[1]]) <= pos$top)
  # Too many rows for the device: the regular spacing
  crowded <- forest_layout(rep(1, 40), c(1, rep(0, 39)), height = 2, line = line)
  expect_equal(-diff(crowded$y), rep(1, 39))
})

test_that("labels are wrapped between stressors rather than inside them", {
  expect_identical(
    plot_wrap("insecticide: chlorpyrifos + herbicide: diuron + nutrients: added", 42),
    "insecticide: chlorpyrifos +\nherbicide: diuron + nutrients: added"
  )
  # A separator that ends a line may overhang it
  expect_identical(plot_wrap("species: T. gravida \u00b7 temperature: 9", 20),
                   "species: T. gravida \u00b7\ntemperature: 9")
  # A part longer than a line is wrapped at its spaces
  expect_identical(plot_wrap("a very long level name: indeed", 12),
                   "a very long\nlevel name:\nindeed")
  expect_identical(plot_wrap(c("", NA), 10), c("", ""))
})

test_that("plot() rejects arguments it does not use, naming plot() in the error", {
  est <- counts_estimates()
  local_null_device()
  err <- expect_error(plot(est, col = "red"), "Unknown argument\\(s\\): 'col'",
                      class = "must_error_input")
  expect_identical(conditionCall(err)[[1L]], as.name("plot"))
  expect_error(plot(est, type = "forest"), class = "must_error_input")
  expect_error(plot(est, null_model = "DO"), "dominance model", class = "must_error_input")
  expect_error(plot(est, type = "time", null_model = "DO"), "dominance model",
               class = "must_error_input")
  expect_error(plot(est, null_model = "BL"), class = "must_error_input")
  expect_error(plot(est, type = "models", null_model = c("AD", "BL")), "estimated",
               class = "must_error_input")
  expect_error(plot(est, response = "other"), class = "must_error_input")
  expect_error(plot(est, scale = "relative"), "applies to type = \"interactions\"",
               class = "must_error_input")
  expect_error(plot(est, group_by = "set"), "applies to type = \"interactions\"",
               class = "must_error_input")
  expect_error(plot(est, type = "models", classes = "names"), "as codes",
               class = "must_error_input")
  expect_error(plot(est, ylim = c(0, 1)), "applies to type = \"time\"",
               class = "must_error_input")
  expect_error(plot(est, xlim = c(1, 0)), "increasing order", class = "must_error_input")
  expect_error(plot(est, per_page = 1.5), "whole number", class = "must_error_input")
  expect_error(plot(est, alpha = 1), class = "must_error_input")
  expect_error(plot(est, set_id = "S09"), "Available: 'S01'", class = "must_error_input")
  expect_error(plot(est, context = "site=A"), "have no `context`", class = "must_error_input")
  expect_error(plot(est, labels = c(S09 = "x")), "set identifiers", class = "must_error_input")
  expect_error(plot(est, labels = "x"), "unique names", class = "must_error_input")
  expect_error(plot(est, stressor_labels = c(z = "Z")), "must be stressors",
               class = "must_error_input")
  rep_est <- repeated_estimates()
  expect_error(plot(rep_est, type = "time", estimand = "pure"), "net interactions",
               class = "must_error_input")
  expect_error(plot(rep_est, type = "time", per_page = 2), "one set per page",
               class = "must_error_input")
  expect_error(plot(rep_est, type = "time", xlim = c(0, 1)), "ylim",
               class = "must_error_input")
  expect_error(plot(rep_est, time = "99"), "Available: '7', '14', '21', 'overall'",
               class = "must_error_input")
})

test_that("plot() restores the graphical parameters and the prompt between pages", {
  est <- repeated_estimates()
  local_null_device()
  old <- graphics::par(c("mar", "mai", "mfrow", "cex", "las", "oma", "mgp"))
  ask <- grDevices::devAskNewPage()
  for (type in c("effects", "interactions", "models", "time")) {
    plot(est, type = type, main = type)
    expect_equal(graphics::par(names(old)), old)
    expect_identical(grDevices::devAskNewPage(), ask)
  }
})

test_that("the plots take another palette", {
  est <- counts_estimates()
  local_null_device()
  expect_silent(plot(est, palette = "viridis"))
  expect_silent(plot(est, type = "models", palette = c("black", "grey50")))
  expect_error(plot(est, palette = "nope"), "hcl.colors", class = "must_error_input")
  skip_if_not_installed("ggplot2", "3.5.0")
  p <- ggplot2::autoplot(est, type = "models", palette = "viridis")
  points <- ggplot2::ggplot_build(p)$data[[3L]]
  expect_setequal(unique(points$colour),
                  unname(plot_palette("viridis")$models[c("AD", "MU", "DO")]))
})

# ggplot2 versions ---------------------------------------------------------------

test_that("autoplot() draws the effects of each set in its panel, legends at the bottom", {
  skip_if_not_installed("ggplot2", "3.5.0")
  est <- three_way_estimates()
  local_null_device()
  p <- ggplot2::autoplot(est)
  expect_s3_class(p, "ggplot")
  # The rows that plot() draws
  base <- plot(est)
  d <- p$data
  expect_identical(d$component, base$component)
  expect_equal(d$estimate, base$estimate)
  expect_equal(d$lower, base$lower)
  # One panel per set; in each, the rows in their order from the top
  expect_true(inherits(p$facet, "FacetWrap"))
  expect_identical(nlevels(d$panel), 4L)
  expect_identical(rev(levels(d$row)), as.character(d$row))
  labels <- p$scales$get_scales("y")$labels(as.character(d$row))
  expect_identical(labels, d$label)
  three <- d[grepl("n: 1 + s: 1 + f: 1", d$panel, fixed = TRUE), ]
  expect_identical(three$label[1:3], c("n alone", "s alone", "f alone"))
  # The class of each interaction in the strip of its panel
  cls <- classify_interactions(est)
  named <- plot_class_names(plot_codes[cls$class[cls$null_model == "AD" &
                                                   cls$estimand == "net"]])
  expect_true(all(vapply(gsub("\n", " ", named), function(n) {
    any(grepl(n, levels(d$panel), fixed = TRUE))
  }, logical(1))))
  expect_identical(p$theme$legend.position, "bottom")
  expect_silent(ggplot2::ggplotGrob(p))
  pure <- ggplot2::autoplot(est, estimand = "pure")
  expect_false(any(grepl("applicable", levels(pure$data$panel))))
  expect_silent(ggplot2::ggplotGrob(pure))
})

test_that("autoplot() draws interactions, null models and times with ggplot2", {
  skip_if_not_installed("ggplot2", "3.5.0")
  est <- repeated_estimates()
  local_null_device()
  int <- ggplot2::autoplot(est, type = "interactions")
  expect_equal(int$data$estimate, plot(est, type = "interactions")$estimate)
  expect_true(inherits(int$facet, "FacetNull"))
  # The code of the class after the label, and its colour
  expect_true(all(grepl("\\[(S[+-]|A[+-]|n\\.d\\.|NC)\\]$", int$data$label)))
  expect_true(all(int$data$class %in% c("No deviation detected", "Not classified") |
                    grepl("synergism|antagonism", int$data$class)))
  rel <- ggplot2::autoplot(est, type = "interactions", null_model = "MU", scale = "relative")
  expect_equal(rel$data$estimate,
               plot(est, type = "interactions", null_model = "MU", scale = "relative")$estimate)
  none <- ggplot2::autoplot(est, type = "interactions", classes = "none")
  expect_identical(levels(none$data$class), "Interaction")
  expect_false(any(grepl("\\[", none$data$label)))
  models <- ggplot2::autoplot(est, type = "models")
  expect_equal(sort(models$data$relative), sort(plot(est, type = "models")$estimate))
  # One panel per sampling time and their average
  expect_identical(nlevels(models$data$panel), 4L)
  time <- ggplot2::autoplot(est, type = "time", null_model = "MU")
  expect_true(inherits(time$facet, "FacetGrid"))
  expect_false("overall" %in% time$data$time)
  expect_identical(sort(unique(time$data$time_value)), c(7, 14, 21))
  expect_setequal(unique(as.character(time$data$part)),
                  c("Effects relative to the reference", "Net interaction"))
  # The name of the upper panels is drawn on two lines, so that it fits in
  # short figures
  grob_labels <- function(g) {
    if (inherits(g, "text") || inherits(g, "titleGrob")) {
      return(c(if (!is.null(g$label)) as.character(g$label),
               unlist(lapply(g$children, grob_labels))))
    }
    kids <- c(if (!is.null(g$grobs)) g$grobs, if (!is.null(g$children)) g$children)
    unlist(lapply(kids, grob_labels))
  }
  strips <- grob_labels(ggplot2::ggplotGrob(time))
  expect_true("Effects relative\nto the reference" %in% strips)
  expect_true("Net interaction" %in% strips)
  # With a vector of colours, the interaction keeps a colour of its own
  okabe <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00")
  coloured <- ggplot2::ggplot_build(ggplot2::autoplot(est, type = "time", null_model = "MU",
                                                      palette = okabe))
  series <- coloured$plot$scales$get_scales("colour")
  colours <- series$palette(nlevels(coloured$plot$data$series))
  names(colours) <- levels(coloured$plot$data$series)
  expect_identical(unname(colours[["Interaction"]]), okabe[[6L]])
  expect_false(colours[["Interaction"]] %in% colours[grepl("alone$", names(colours))])
  for (p in list(int, rel, none, models, time)) {
    expect_identical(p$theme$legend.position, "bottom")
    expect_silent(ggplot2::ggplotGrob(p))
  }
  # The labels are ASCII, which the pdf() device draws without substitutes
  expect_true("adjusted p >= 0.05" %in% levels(int$data$test))
  pdf_file <- withr::local_tempfile(fileext = ".pdf")
  expect_silent(ggplot2::ggsave(pdf_file, int, width = 6, height = 4, device = grDevices::pdf))
  expect_error(ggplot2::autoplot(est, type = "time", time = "overall"), "other than",
               class = "must_error_input")
  expect_error(ggplot2::autoplot(est, type = "map"), class = "must_error_input")
})

test_that("autoplot() draws several responses in panels with their own axes", {
  skip_if_not_installed("ggplot2", "3.5.0")
  d <- two_by_two_counts()
  d$twice <- 2L * d$count
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, c("count", "twice"), des,
                       families = list(poisson = stats::poisson()), residual_checks = FALSE,
                       quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU"), n_sim = 500, seed = 1)
  local_null_device()
  p <- ggplot2::autoplot(est, response = c("twice", "count"))
  expect_identical(levels(p$data$panel_response), c("twice", "count"))
  expect_true(all(startsWith(levels(p$data$panel), c("twice", "count"))))
  # Responses have their own units: free horizontal axes
  expect_true(p$facet$params$free$x)
  int <- ggplot2::autoplot(est, type = "interactions", response = c("count", "twice"))
  expect_true(int$facet$params$free$x)
  rel <- ggplot2::autoplot(est, type = "interactions", response = c("count", "twice"),
                           null_model = "MU", scale = "relative")
  expect_false(rel$facet$params$free$x)
  models <- ggplot2::autoplot(est, type = "models", response = c("count", "twice"), ncol = 2)
  expect_identical(nlevels(models$data$panel), 2L)
  for (q in list(p, int, rel, models)) expect_silent(ggplot2::ggplotGrob(q))
  expect_error(ggplot2::autoplot(est, response = "nope"), "among the responses",
               class = "must_error_input")
  err <- expect_error(ggplot2::autoplot(est, per_page = 2), "Unknown argument",
                      class = "must_error_input")
  expect_identical(conditionCall(err)[[1L]], as.name("autoplot"))
  expect_error(ggplot2::autoplot(est, classes = "names"), class = "must_error_input")
  expect_error(ggplot2::autoplot(est, type = "time"), "sampling times",
               class = "must_error_input")
  expect_error(ggplot2::autoplot(est, palette = "nope"), class = "must_error_input")
})

test_that("autoplot() marks combinations with only zeros and estimates that are missing", {
  skip_if_not_installed("ggplot2", "3.5.0")
  d <- zero_combination_counts()
  des <- describe_design(d, c("a", "b"), control = c(a = "0", b = "0"), unit = "id")
  fit <- fit_responses(d, "y", des, families = list(poisson = stats::poisson()),
                       residual_checks = FALSE, quiet = TRUE)
  est <- estimate_interactions(fit, null_models = c("AD", "MU"), n_sim = 500, seed = 1)
  local_null_device()
  p <- ggplot2::autoplot(est, null_model = "MU")
  expect_true(any(p$data$test == "only zeros: no interval"))
  expect_silent(ggplot2::ggplotGrob(p))
  # An estimate that could not be computed is marked NE
  gone <- est
  hit <- which(gone$estimates$component == "single" & gone$estimates$null_model == "MU")
  gone$estimates[hit[[1L]], c("estimate", "lower", "upper", "p_adjusted")] <- NA_real_
  gone$estimates$status[hit[[1L]]] <- "not_estimable"
  q <- ggplot2::autoplot(gone, null_model = "MU")
  geoms <- vapply(q$layers, function(l) class(l$geom)[[1L]], character(1))
  expect_true("GeomText" %in% geoms)
  expect_silent(ggplot2::ggplotGrob(q))
})

test_that("autoplot() says how to install ggplot2", {
  est <- counts_estimates("AD")
  local_mocked_bindings(is_installed = function(pkg, ...) FALSE)
  expect_error(autoplot.must_interactions(est), "install.packages\\(\"ggplot2\"\\)",
               class = "must_error_missing_package")
})

# The colours of the plots: must_palette(), the colour of each element of
# the plots for every palette, and the theme of their ggplot2 versions.

test_that("must_palette() gives the six tones of the package in each version", {
  tones <- must_palette()
  expect_named(tones, c("Blue", "Teal", "Mint", "Sand", "Orange", "Brick"))
  expect_identical(unname(tones), c("#1565C0", "#2CA6A4", "#7BC8B6", "#F5DEB3", "#E67E22",
                                    "#B22222"))
  # Lines and points on white: mint and sand darkened, the rest unchanged
  metric <- must_palette("metric")
  expect_identical(unname(metric[c("Mint", "Sand")]), c("#4FA58F", "#9C6B12"))
  keep <- c("Blue", "Teal", "Orange", "Brick")
  expect_identical(metric[keep], tones[keep])
  # Diverging from brick red (negative) to blue (positive) through white
  div <- must_palette("diverging")
  expect_length(div, 7L)
  expect_identical(unname(div[c(1L, 4L, 7L)]), c("#B22222", "#FFFFFF", "#1565C0"))
  ramp <- must_palette("sequential")
  expect_identical(unname(ramp[c(1L, 6L)]), c("#B22222", "#1565C0"))
  # n tones, or n colours interpolated along a ramp
  expect_identical(must_palette(n = 2), tones[1:2])
  eleven <- toupper(must_palette("diverging", n = 11))
  expect_length(eleven, 11L)
  expect_identical(eleven[c(1L, 6L, 11L)], c("#B22222", "#FFFFFF", "#1565C0"))
  expect_error(must_palette(n = 7), "6 tones", class = "must_error_input")
  expect_error(must_palette(n = 2.5), class = "must_error_input")
  expect_error(must_palette("rainbow"), class = "must_error_input")
})

test_that("other palettes come from hcl.colors(), vectors of colours or functions", {
  # For groups, a sequential palette leaves out its lightest end
  expect_identical(must_palette(n = 3, palette = "viridis"),
                   grDevices::hcl.colors(4, "viridis")[1:3])
  expect_identical(must_palette("sequential", n = 5, palette = "viridis"),
                   grDevices::hcl.colors(5, "viridis"))
  expect_identical(must_palette("diverging", n = 5, palette = "Blue-Red 3"),
                   grDevices::hcl.colors(5, "Blue-Red 3"))
  # Names match as in hcl.colors(), whatever the case, spaces and hyphens
  expect_identical(must_palette(n = 3, palette = "Viridis"),
                   must_palette(n = 3, palette = "viridis"))
  expect_identical(must_palette(n = 3, palette = c("red", "blue")), c("red", "blue", "red"))
  expect_length(must_palette("sequential", n = 4, palette = c("white", "black")), 4L)
  expect_identical(must_palette(n = 2, palette = function(n) rep("grey50", n)),
                   rep("grey50", 2))
  expect_error(must_palette(palette = "not a palette"), "hcl.colors",
               class = "must_error_input")
  expect_error(must_palette(palette = 1:3), class = "must_error_input")
  expect_error(must_palette(n = 3, palette = function(n) "red"), "`n` colours",
               class = "must_error_input")
  # The option sets the palette of every plot of the session
  withr::local_options(must.palette = "viridis")
  expect_identical(must_palette(n = 3), must_palette(n = 3, palette = "viridis"))
})

test_that("each element of the plots keeps its colour", {
  pal <- plot_palette("must")
  expect_identical(unname(pal$models[c("AD", "MU", "BL", "DO", "SAM", "CA")]),
                   c("#1565C0", "#2CA6A4", "#6A51A3", "#9C6B12", "#E67E22", "#B22222"))
  expect_identical(pal$models[["MU_taxa"]], pal$models[["MU"]])
  expect_identical(c(pal$single, pal$interaction, pal$reference),
                   c("#1565C0", "#E67E22", "#B22222"))
  # Classes from negative synergism (brick red) to positive synergism (blue)
  expect_identical(unname(pal$classes[c("-S", "+A", "AD", "-A", "+S")]),
                   c("#B22222", "#E67E22", "#FFFFFF", "#2CA6A4", "#1565C0"))
  # On points and lines, no deviation detected is grey rather than white
  expect_identical(pal$class_points[["AD"]], pal$soft)
  # The stressors alone over time: no two of the first three alike
  expect_identical(pal$singles[1:3], c("#1565C0", "#2CA6A4", "#9C6B12"))
  expect_length(pal$diverging(101), 101L)
  expect_identical(toupper(pal$sequential(2)), c("#B22222", "#1565C0"))
  # Another palette replaces every tone
  vir <- plot_palette("viridis")
  expect_identical(unname(vir$models[1:6]), must_palette(n = 6, palette = "viridis"))
  expect_length(unique(vir$classes), 5L)
  expect_identical(vir$reference, vir$ink)
  expect_identical(vir$diverging(4), grDevices::hcl.colors(4, "viridis"))
  withr::local_options(must.palette = c("black", "grey60"))
  expect_identical(plot_palette()$single, "black")
})

test_that("the interaction never takes the colour of a stressor alone", {
  okabe <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00",
             "#CC79A7", "#999999")
  # A vector of colours: the stressors take the first five, the interaction the sixth
  pal <- plot_palette(okabe)
  expect_identical(pal$singles, okabe[1:5])
  expect_identical(pal$interaction, okabe[[6L]])
  expect_identical(pal$single, okabe[[1L]])
  # The same colours from a function
  fun <- plot_palette(function(n) rep_len(okabe, n))
  expect_identical(fun[c("single", "interaction", "singles")],
                   pal[c("single", "interaction", "singles")])
  # Fewer colours: the interaction takes the last one, the stressors the rest
  three <- plot_palette(c("red", "blue", "green"))
  expect_identical(three$interaction, "green")
  expect_identical(three$singles, c("red", "blue", "red", "blue", "red"))
  two <- plot_palette(c("red", "blue"))
  expect_false(two$interaction %in% two$singles)
  for (palette in list(okabe, c("red", "blue", "green"), "Dark 3", "viridis", "Set 2")) {
    roles <- plot_palette(palette)
    expect_false(roles$interaction %in% roles$singles[1:3])
  }
  # Palettes of hcl.colors() keep their colours
  dark <- plot_palette("Dark 3")
  expect_identical(c(dark$single, dark$interaction),
                   grDevices::hcl.colors(2, "Dark 3"))
  expect_identical(dark$singles, grDevices::hcl.colors(5, "Dark 3"))
})

test_that("theme_must() boxes the panel and puts the legend at the bottom", {
  skip_if_not_installed("ggplot2", "3.5.0")
  parts <- theme_must()
  expect_length(parts, 2L)
  theme <- parts[[1L]]
  expect_identical(theme$legend.position, "bottom")
  expect_identical(theme$strip.placement, "outside")
  expect_true(inherits(theme$axis.text.x.top, "element_blank"))
  expect_length(theme_must(box = FALSE), 1L)
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = c(2, 1, 3)), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    theme_must()
  local_null_device()
  expect_silent(ggplot2::ggplotGrob(p))
  expect_error(theme_must(base_size = 0), class = "must_error_input")
  expect_error(theme_must(base_family = NA), class = "must_error_input")
  expect_error(theme_must(box = "yes"), class = "must_error_input")
})

test_that("theme_must() says how to install ggplot2", {
  local_mocked_bindings(is_installed = function(pkg, ...) FALSE)
  expect_error(theme_must(), "install.packages\\(\"ggplot2\"\\)",
               class = "must_error_missing_package")
})

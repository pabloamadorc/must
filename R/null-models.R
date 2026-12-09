# Numerical core of the null models (internal) --------------------------------
#
# A contrast set with m stressors uses the cells indexed by the subsets T of
# its stressors, in the order of all_subsets(m): control first, then the m
# single-stressor cells, then pairs, ..., and the combination of all m last.
# `M` is a matrix of means on the response scale with one column per subset
# and one row per evaluation (one row for the point estimate, one per
# simulation draw).

# Weight vectors of the linear contrasts. Applied to f(M) with f = identity
# they give the simple-addition (AD) quantities; with f = log, the
# multiplicative (MU) ones. `expected` is the combined effect that the null
# model expects, the sum of the single effects: the combined effect minus the
# net deviation.
contrast_weights <- function(m) {
  subsets <- all_subsets(m)
  size <- lengths(subsets)
  n <- length(subsets)
  single <- lapply(seq_len(m), function(i) {
    w <- numeric(n)
    w[size == 0L] <- -1
    w[vapply(subsets, function(t) identical(t, i), logical(1))] <- 1
    w
  })
  combined <- numeric(n)
  combined[size == 0L] <- -1
  combined[size == m] <- 1
  # Net deviation: y_K - sum(y_i) + (m - 1) y_0, i.e. the combined effect
  # minus the sum of the single effects.
  net <- numeric(n)
  net[size == m] <- 1
  net[size == 1L] <- -1
  net[size == 0L] <- m - 1
  expected <- numeric(n)
  expected[size == 1L] <- 1
  expected[size == 0L] <- -m
  # Pure m-th order interaction (inclusion-exclusion).
  pure <- (-1)^(m - size)
  list(single = single, combined = combined, expected = expected, net = net, pure = pure,
       size = size)
}

null_model_scale <- function(null_model) {
  switch(null_model, AD = "response", MU = "log(response)", DO = "response",
         BL = , SAM = , CA = , AD_taxa = , MU_taxa = "response / control")
}

# Null models whose effects are responses relative to the reference cell
# (w = y / y0): single and combined effects w - 1 and interactions on that
# scale.
relative_null_models <- function() {
  c("BL", "SAM", "CA")
}

# Stress addition model (Liess et al. 2016) -----------------------------------
#
# Each individual tolerates a general stress drawn from a beta(p, p)
# distribution. A stressor that leaves a relative response (survival) w
# exerts the general stress whose beta quantile is the mortality 1 - w; the
# general stresses of independent stressors add up, and the predicted
# survival is the share of individuals that tolerate their sum (zero when
# it reaches 1). Responses at or above the reference (w >= 1) exert no
# stress.
sam_stress <- function(w, shape) {
  stats::qbeta(pmin(pmax(1 - w, 0), 1), shape, shape)
}

sam_survival <- function(stress, shape) {
  1 - stats::pbeta(pmin(stress, 1), shape, shape)
}

# Expected relative response of the combination from the relative responses
# of the single stressors (matrix: one row per evaluation, one column per
# stressor).
sam_expected <- function(W, shape) {
  W <- as.matrix(W)
  stress <- matrix(sam_stress(W, shape), nrow = nrow(W))
  sam_survival(rowSums(stress), shape)
}

# Dose-response curves of the stressors alone -----------------------------------
#
# The relative response of a stressor alone at dose x (its mean divided by
# that of the reference cell) follows
#   w(x) = c + (1 - c) F(alpha + beta * log(x)),
# with F the logistic distribution function ("log-logistic"; LL.2 and LL.3u
# in drc) or the Gumbel one, exp(-exp(-eta)) ("weibull", the Weibull curve of
# type 1; W1.2 and W1.3u in drc), beta < 0 for a curve that decreases with
# dose and c its lower limit: 0, or fitted in [0, 1) for the curves with a
# lower limit ("-lower"), whose response levels off above zero. A curve is a
# matrix with columns alpha, beta and lower, one row per evaluation (the
# point estimate or a simulation draw).

curve_families <- function() {
  c("log-logistic", "log-logistic-lower", "weibull", "weibull-lower")
}

curve_has_lower <- function(family) {
  endsWith(family, "-lower")
}

# Fewest doses alone that a curve of each family needs: one per parameter.
curve_min_doses <- function(family) {
  if (curve_has_lower(family)) 3L else 2L
}

curve_link <- function(family) {
  if (startsWith(family, "weibull")) "gumbel" else "logistic"
}

curve_label <- function(family) {
  switch(family,
         "log-logistic" = "two-parameter log-logistic",
         "log-logistic-lower" = "three-parameter log-logistic (with a lower limit)",
         "weibull" = "two-parameter Weibull",
         "weibull-lower" = "three-parameter Weibull (with a lower limit)")
}

curve_cdf <- function(eta, link) {
  if (identical(link, "logistic")) stats::plogis(eta) else exp(-exp(-eta))
}

# Derivative of curve_cdf() with respect to eta.
curve_pdf <- function(eta, link) {
  if (identical(link, "logistic")) {
    p <- stats::plogis(eta)
    p * (1 - p)
  } else {
    exp(-eta - exp(-eta))
  }
}

curve_quantile <- function(p, link) {
  if (identical(link, "logistic")) stats::qlogis(p) else -log(-log(p))
}

# Least-squares fit of a curve to the rows of W (one row per evaluation, one
# column per dose; u = log(dose)): Gauss-Newton with Levenberg damping,
# vectorised over rows. A row stops once its step is negligible (below 1e-10)
# or its damping has grown past 1e10 (no step improves it); the others go on.
# Returns the matrix (alpha, beta, lower).
fit_curve <- function(W, u, family = "log-logistic") {
  W <- as.matrix(W)
  link <- curve_link(family)
  n <- nrow(W)
  U <- matrix(u, nrow = n, ncol = length(u), byrow = TRUE)
  ok <- is.finite(W)
  wt <- ok * 1
  W0 <- W
  W0[!ok] <- 0
  # Start: least squares of the linearised responses on log dose, for a
  # lower limit (0, or the best of three guesses below the smallest response).
  linearised <- function(lower) {
    Z <- (W - lower) / (1 - lower)
    z <- curve_quantile(pmin(pmax(Z, 0.02), 0.98), link)
    z[!ok] <- 0
    sw <- rowSums(wt)
    ub <- rowSums(wt * U) / sw
    zb <- rowSums(wt * z) / sw
    sxx <- rowSums(wt * (U - ub)^2)
    beta <- rowSums(wt * (U - ub) * (z - zb)) / sxx
    beta[!is.finite(beta)] <- 0
    cbind(alpha = zb - beta * ub, beta = beta, lower = lower)
  }
  sse <- function(a, b, lower, Ws = W0, Us = U, ws = wt) {
    p <- lower + (1 - lower) * curve_cdf(a + b * Us, link)
    rowSums(ws * (Ws - p)^2)
  }
  start <- linearised(numeric(n))
  if (curve_has_lower(family)) {
    smallest <- apply(ifelse(ok, W, Inf), 1L, min)
    smallest <- pmin(pmax(smallest, 0), 0.9)
    best <- sse(start[, 1L], start[, 2L], start[, 3L])
    for (share in c(0.5, 0.9)) {
      guess <- linearised(share * smallest)
      value <- sse(guess[, 1L], guess[, 2L], guess[, 3L])
      better <- is.finite(value) & value < best
      start[better, ] <- guess[better, ]
      best[better] <- value[better]
    }
  }
  alpha <- start[, 1L]
  beta <- start[, 2L]
  lower <- start[, 3L]
  current <- sse(alpha, beta, lower)
  lambda <- rep(1e-3, n)
  free_lower <- curve_has_lower(family)
  # Rows still iterating, and their data.
  rows <- seq_len(n)
  Ws <- W0
  Us <- U
  ws <- wt
  for (iter in seq_len(if (free_lower) 200L else 100L)) {
    a <- alpha[rows]
    b <- beta[rows]
    c0 <- lower[rows]
    lam <- lambda[rows]
    eta <- a + b * Us
    g <- curve_pdf(eta, link) * (1 - c0) * ws
    r <- Ws - c0 - (1 - c0) * curve_cdf(eta, link)
    if (!free_lower) {
      a11 <- rowSums(g^2)
      a12 <- rowSums(g^2 * Us)
      a22 <- rowSums(g^2 * Us^2)
      b1 <- rowSums(g * r)
      b2 <- rowSums(g * r * Us)
      d11 <- a11 * (1 + lam) + 1e-12
      d22 <- a22 * (1 + lam) + 1e-12
      det <- d11 * d22 - a12^2
      step_a <- (d22 * b1 - a12 * b2) / det
      step_b <- (d11 * b2 - a12 * b1) / det
      step_c <- numeric(length(rows))
    } else {
      h <- (1 - curve_cdf(eta, link)) * ws
      gu <- g * Us
      a11 <- rowSums(g^2) * (1 + lam) + 1e-12
      a22 <- rowSums(gu^2) * (1 + lam) + 1e-12
      a33 <- rowSums(h^2) * (1 + lam) + 1e-12
      a12 <- rowSums(g * gu)
      a13 <- rowSums(g * h)
      a23 <- rowSums(gu * h)
      b1 <- rowSums(g * r)
      b2 <- rowSums(gu * r)
      b3 <- rowSums(h * r)
      # Cramer's rule for the 3 x 3 damped normal equations.
      det <- a11 * (a22 * a33 - a23^2) - a12 * (a12 * a33 - a23 * a13) +
        a13 * (a12 * a23 - a22 * a13)
      step_a <- (b1 * (a22 * a33 - a23^2) - a12 * (b2 * a33 - a23 * b3) +
                   a13 * (b2 * a23 - a22 * b3)) / det
      step_b <- (a11 * (b2 * a33 - a23 * b3) - b1 * (a12 * a33 - a23 * a13) +
                   a13 * (a12 * b3 - b2 * a13)) / det
      step_c <- (a11 * (a22 * b3 - b2 * a23) - a12 * (a12 * b3 - b2 * a13) +
                   b1 * (a12 * a23 - a22 * a13)) / det
    }
    step_a[!is.finite(step_a)] <- 0
    step_b[!is.finite(step_b)] <- 0
    step_c[!is.finite(step_c)] <- 0
    new_lower <- if (free_lower) pmin(pmax(c0 + step_c, 0), 0.99) else c0
    trial <- sse(a + step_a, b + step_b, new_lower, Ws, Us, ws)
    better <- is.finite(trial) & trial <= current[rows]
    moved <- rows[better]
    alpha[moved] <- a[better] + step_a[better]
    beta[moved] <- b[better] + step_b[better]
    lower[moved] <- new_lower[better]
    current[moved] <- trial[better]
    lam <- ifelse(better, lam / 10, lam * 10)
    lambda[rows] <- lam
    done <- abs(step_a) + abs(step_b) + abs(step_c) < 1e-10 | lam > 1e10
    if (all(done)) {
      break
    }
    if (any(done)) {
      rows <- rows[!done]
      Ws <- Ws[!done, , drop = FALSE]
      Us <- Us[!done, , drop = FALSE]
      ws <- ws[!done, , drop = FALSE]
    }
  }
  cbind(alpha = alpha, beta = beta, lower = lower)
}

# The two-parameter log-logistic curve, as (alpha, beta).
fit_loglogistic <- function(W, u) {
  fit_curve(W, u, "log-logistic")[, c("alpha", "beta"), drop = FALSE]
}

curve_lower <- function(cv) {
  if (ncol(cv) >= 3L) unname(cv[, 3L]) else numeric(nrow(cv))
}

# Relative response of a curve at dose x (> 0), for each row.
curve_response <- function(cv, x, family = "log-logistic") {
  lower <- curve_lower(cv)
  unname(lower + (1 - lower) * curve_cdf(cv[, 1L] + cv[, 2L] * log(x), curve_link(family)))
}

# Dose at which a curve gives the relative response w (one per row): Inf
# where the curve does not decrease or never falls to w (w at or below its
# lower limit), 0 where w is at or above 1.
curve_dose <- function(cv, w, family = "log-logistic") {
  lower <- curve_lower(cv)
  z <- (w - lower) / (1 - lower)
  out <- rep(Inf, length(z))
  inside <- is.finite(z) & z > 0 & z < 1 & is.finite(cv[, 2L]) & cv[, 2L] < 0
  out[inside] <- exp((curve_quantile(z[inside], curve_link(family)) - cv[inside, 1L]) /
                       cv[inside, 2L])
  out[is.finite(z) & z >= 1] <- 0
  out
}

# Concentration addition (Loewe additivity) -------------------------------------
#
# Under concentration addition, the combination of doses x_i has the relative
# response w at which sum_i x_i / EC_i(w) = 1, with EC_i(w) the dose of
# stressor i alone that gives w (Loewe 1953; Tang et al. 2015, eq. 2).
# Stressors whose curve does not decrease, or never falls to w (w at or below
# its lower limit), contribute no dose equivalent at w. The sum increases with
# t = logit(w), and the root is bracketed: the mixture responds at least as
# much as each stressor alone at its dose (the smallest of those responses
# is an upper end, where the sum is at least 1), and at most as much as each
# stressor alone at 2k times its dose, with k stressors (the sum is at most
# 1/2 below the smallest of those). The bracket is narrowed by the ITP method
# (interpolate, truncate and project; Oliveira & Takahashi 2020), which takes
# regula falsi steps but never more steps than bisection, vectorised over
# rows, until it is at most 1e-12 wide in t.
ca_expected <- function(curves, x, family = "log-logistic") {
  n <- nrow(curves[[1L]])
  gumbel <- !identical(curve_link(family), "logistic")
  parts <- lapply(seq_along(curves), function(i) {
    cv <- curves[[i]]
    lower <- curve_lower(cv)
    list(a = unname(cv[, 1L]), b = unname(cv[, 2L]), lower = lower, x = x[[i]],
         ok = is.finite(cv[, 1L]) & is.finite(cv[, 2L]) & cv[, 2L] < 0 & x[[i]] > 0,
         no_lower = all(lower == 0))
  })
  # w is needed only for curves with a lower limit (w is above 0 in [-60, 60]).
  need_w <- !all(vapply(parts, `[[`, logical(1), "no_lower"))
  # sum_i x_i / EC_i(w) - 1 at t, for the rows `r`: with q the linear
  # predictor at which a curve gives w, EC_i(w) = exp((q - a) / b).
  excess <- function(t, r) {
    if (need_w) {
      w <- stats::plogis(t)
      wc <- stats::plogis(-t)
    }
    total <- numeric(length(r))
    for (p in parts) {
      if (p$no_lower) {
        on <- p$ok[r]
        if (!any(on)) next
        # logit(w) = t; -log(-log(w)) = -log(log(1 + exp(-t))).
        q <- if (!gumbel) t[on] else -log(log1p(exp(-t[on])))
      } else {
        lower <- p$lower[r]
        on <- p$ok[r] & w > lower
        if (!any(on)) next
        lo <- lower[on]
        free <- lo == 0
        q <- numeric(sum(on))
        if (!gumbel) {
          # logit((w - c) / (1 - c)) = log(w - c) - log(1 - w)
          q[free] <- t[on][free]
          q[!free] <- log(w[on][!free] - lo[!free]) - log(wc[on][!free])
        } else {
          # -log(-log((w - c) / (1 - c)))
          q[free] <- -log(log1p(exp(-t[on][free])))
          q[!free] <- -log(log(1 - lo[!free]) - log(w[on][!free] - lo[!free]))
        }
      }
      total[on] <- total[on] + p$x * exp((q - p$a[r][on]) / -p$b[r][on])
    }
    total - 1
  }
  usable <- Reduce(`|`, lapply(parts, `[[`, "ok"))
  k <- sum(vapply(parts, function(p) p$x > 0, logical(1)))
  high <- rep(Inf, n)
  low <- rep(Inf, n)
  for (i in seq_along(curves)) {
    p <- parts[[i]]
    if (!any(p$ok)) next
    alone <- stats::qlogis(curve_response(curves[[i]], p$x, family))
    far <- stats::qlogis(curve_response(curves[[i]], 2 * k * p$x, family))
    high[p$ok] <- pmin(high[p$ok], alone[p$ok], na.rm = TRUE)
    low[p$ok] <- pmin(low[p$ok], far[p$ok], na.rm = TRUE)
  }
  high <- pmin(pmax(high, -60), 60)
  low <- pmin(pmax(low, -60), high)
  t <- high
  todo <- which(usable)
  f_high <- f_low <- numeric(n)
  if (length(todo) > 0L) {
    f_high[todo] <- excess(high[todo], todo)
    f_low[todo] <- excess(low[todo], todo)
    # A lower end that rounding left at or above the root: from -60.
    redo <- todo[f_low[todo] >= 0 & low[todo] > -60]
    if (length(redo) > 0L) {
      low[redo] <- -60
      f_low[redo] <- excess(low[redo], redo)
    }
    # Ends at the root, or a root outside [-60, 60] (as at those ends).
    at_high <- f_high[todo] <= 0
    at_low <- !at_high & f_low[todo] >= 0
    t[todo[at_low]] <- low[todo[at_low]]
    todo <- todo[!at_high & !at_low]
  }
  # ITP with kappa1 = 0.2 / (initial width), kappa2 = 2 and n0 = 1.
  eps <- 5e-13
  n_max <- ceiling(log2(pmax((high - low) / (2 * eps), 1))) + 1
  kappa <- 0.2 / pmax(high - low, eps)
  for (j in 0:200) {
    if (length(todo) == 0L) {
      break
    }
    a <- low[todo]
    b <- high[todo]
    fa <- f_low[todo]
    fb <- f_high[todo]
    half <- (a + b) / 2
    radius <- pmax(eps * 2^(n_max[todo] - j) - (b - a) / 2, 0)
    delta <- kappa[todo] * (b - a)^2
    interp <- (fb * a - fa * b) / (fb - fa)
    interp[!is.finite(interp)] <- half[!is.finite(interp)]
    toward <- sign(half - interp)
    truncated <- ifelse(delta <= abs(half - interp), interp + toward * delta, half)
    point <- ifelse(abs(truncated - half) <= radius, truncated, half - toward * radius)
    value <- excess(point, todo)
    up <- value > 0
    down <- value < 0
    high[todo[up]] <- point[up]
    f_high[todo[up]] <- value[up]
    low[todo[down]] <- point[down]
    f_low[todo[down]] <- value[down]
    root <- !up & !down
    t[todo] <- ifelse(root, point, (low[todo] + high[todo]) / 2)
    done <- root | high[todo] - low[todo] <= 2 * eps
    todo <- todo[!done]
  }
  w <- stats::plogis(t)
  w[!usable] <- 1
  w
}

# Bliss independence from the curves: the product of the relative responses
# of the stressors alone at their doses in the combination.
bl_expected <- function(curves, x, family = "log-logistic") {
  out <- rep(1, nrow(curves[[1L]]))
  for (i in seq_along(curves)) {
    out <- out * curve_response(curves[[i]], x[[i]], family)
  }
  out
}

# Bliss independence (Bliss 1939), with the measures of Beppler et al. (2016)
# and Tekin et al. (2018). Each mean is taken relative to the reference cell,
# w_T = y_T / y_0. Single and combined effects are w - 1, the expected
# combined effect prod(w_i) - 1; the net interaction
# (deviation from additivity, DA) is w_K - prod(w_i); the emergent interaction
# of three stressors (E3, Beppler et al. 2016, eq. 2.4) is
#   w_XYZ - w_X w_YZ - w_Y w_XZ - w_Z w_XY + 2 w_X w_Y w_Z,
# the part of the three-way interaction that the pairs do not explain. `M` has
# one column per subset in all_subsets(m) order (columns not needed may be
# NA) and `sp` is a component specification of component_specs().
bliss_contrast <- function(M, m, sp) {
  W <- M / M[, 1L]
  size <- lengths(all_subsets(m))
  full <- length(size)
  if (identical(sp$component, "expected")) {
    return(apply(W[, size == 1L, drop = FALSE], 1L, prod) - 1)
  }
  if (!identical(sp$component, "interaction")) {
    return(W[, which(sp$weights == 1)] - 1)
  }
  if (identical(sp$estimand, "pure")) {
    if (m != 3L) {
      abort_internal("the emergent Bliss interaction is defined for three stressors only.")
    }
    # Columns: 1 control; 2-4 X, Y, Z; 5 XY; 6 XZ; 7 YZ; 8 XYZ.
    return(W[, 8L] - W[, 2L] * W[, 7L] - W[, 3L] * W[, 6L] - W[, 4L] * W[, 5L] +
             2 * W[, 2L] * W[, 3L] * W[, 4L])
  }
  W[, full] - apply(W[, size == 1L, drop = FALSE], 1L, prod)
}

# Stress addition contrasts: relative single and combined effects as under
# Bliss independence; the expected combined effect is the survival that the
# stress addition model predicts from the single stressors, minus 1, and the
# net interaction w_K minus that survival.
sam_contrast <- function(M, m, sp) {
  if (!sp$component %in% c("expected", "interaction")) {
    return(bliss_contrast(M, m, sp))
  }
  W <- M / M[, 1L]
  size <- lengths(all_subsets(m))
  predicted <- sam_expected(W[, size == 1L, drop = FALSE], sp$shape)
  if (identical(sp$component, "expected")) predicted - 1 else W[, length(size)] - predicted
}

# Curves of the stressors of a curve-based contrast, from the relative means
# `W` of the cells of sp$cols (one row per evaluation).
contrast_curves <- function(W, sp) {
  cache <- sp$curve$cache
  k <- length(sp$curve$curve_cols)
  curves <- vector("list", k)
  keys <- character(k)
  for (i in seq_len(k)) {
    Wi <- W[, sp$curve$curve_cols[[i]], drop = FALSE]
    if (is.null(cache)) {
      curves[[i]] <- fit_curve(Wi, sp$curve$u[[i]], sp$curve$family)
      next
    }
    # The same relative means (the same draws of the same cells) give the same
    # curve: the key is the family, the doses and a fingerprint of the means.
    keys[[i]] <- paste(sp$curve$family, paste(signif(sp$curve$u[[i]], 12), collapse = ","),
                       nrow(Wi), paste(sprintf("%.17g", Wi[1L, ]), collapse = ","),
                       sprintf("%.17g", sum(Wi * seq_along(Wi), na.rm = TRUE)), sep = "|")
    hit <- cache[[keys[[i]]]]
    if (is.null(hit)) {
      hit <- fit_curve(Wi, sp$curve$u[[i]], sp$curve$family)
      assign(keys[[i]], hit, envir = cache)
    }
    curves[[i]] <- hit
  }
  if (!is.null(cache)) {
    attr(curves, "keys") <- keys
  }
  curves
}

# Relative response that the null model of a curve-based contrast expects for
# the combination: concentration addition or Bliss independence. The
# concentration addition of the same curves (by their keys in the cache) at
# the same doses is kept: the expected combined effect, the interaction and
# its relative deviation all need it.
curve_expected <- function(curves, sp) {
  if (!identical(sp$curve$model, "CA")) {
    return(bl_expected(curves, sp$curve$x, sp$curve$family))
  }
  cache <- sp$curve$cache
  keys <- attr(curves, "keys")
  if (is.null(cache) || is.null(keys)) {
    return(ca_expected(curves, sp$curve$x, sp$curve$family))
  }
  key <- paste("CA", paste(keys, collapse = "||"),
               paste(sprintf("%.17g", unlist(sp$curve$x)), collapse = ","), sep = "##")
  hit <- cache[[key]]
  if (is.null(hit)) {
    hit <- ca_expected(curves, sp$curve$x, sp$curve$family)
    assign(key, hit, envir = cache)
  }
  hit
}

# A contrast from dose-response curves (sp$curve, see curve_layout()), from the
# means of the cells of sp$cols: the reference first, then the doses of each
# stressor tested alone and, for the interaction, the combination last. Single
# effects are the responses of the curves at the doses of the combination,
# minus 1; the expected combined effect, the response the null model predicts
# for the combination, minus 1; the net interaction, the observed relative
# response of the combination minus that prediction.
curve_contrast <- function(D, sp) {
  D <- as.matrix(D)
  W <- D / D[, 1L]
  curves <- contrast_curves(W, sp)
  if (identical(sp$component, "single")) {
    return(curve_response(curves[[1L]], sp$curve$x[[1L]], sp$curve$family) - 1)
  }
  predicted <- curve_expected(curves, sp)
  if (identical(sp$component, "expected")) predicted - 1 else W[, ncol(W)] - predicted
}

# Rescaled Bliss interaction (Segre et al. 2005; Beppler et al. 2016): the
# interaction divided by the absolute value of the same expression with the
# combined response replaced by 0 when it is negative (lethal synergy) and by
# the smallest single-stressor response when it is positive (complete
# buffering), so that -1 and 1 mark those two extremes.
bliss_rescaled <- function(value, M, m) {
  W <- M / M[, 1L]
  size <- lengths(all_subsets(m))
  wk <- W[, length(size)]
  smallest <- apply(W[, size == 1L, drop = FALSE], 1L, min)
  out <- ifelse(value < 0, value / abs(value - wk),
                ifelse(value > 0, value / abs(value - wk + smallest), 0))
  out[!is.finite(out)] <- NA_real_
  out
}

# Descriptive classes of Beppler et al. (2016, section 2.2.4) from the
# rescaled interaction, with their conservative cut-offs of -0.5 and 0.5. They
# ignore the uncertainty of the estimate and are reported only as a description.
bliss_class <- function(rescaled) {
  ifelse(is.na(rescaled), NA_character_,
         ifelse(rescaled < -0.5, "synergy", ifelse(rescaled > 0.5, "antagonism", "additive")))
}

# Transformation of the means for each null model.
# Means on the scale of a null model. Under MU, simulated means that are not
# positive (possible with an identity link) are taken as zero, whose
# logarithm is -Inf: the response eliminated in that draw.
transform_means <- function(M, null_model) {
  if (identical(null_model, "MU")) log(pmax(M, 0)) else M
}

# Dominance interaction for two stressors (Madge Pimentel et al. 2025, eq. 9
# with factorial stressors): min(y_AB, y_0) - min(y_A, y_B).
dominance_interaction <- function(M) {
  pmin(M[, 4L], M[, 1L]) - pmin(M[, 2L], M[, 3L])
}

# Expected combined response (response scale) under each null model, from the
# point estimates of the means `mu` (vector in subset order).
expected_combined <- function(mu, m, null_model) {
  y0 <- mu[[1L]]
  singles <- mu[1L + seq_len(m)]
  switch(
    null_model,
    AD = y0 + sum(singles - y0),
    MU = if (all(mu > 0)) y0 * prod(singles / y0) else NA_real_,
    DO = if (min(singles) < y0) min(singles) else NA_real_,
    BL = if (y0 > 0) y0 * prod(singles / y0) else NA_real_,
    abort_internal(sprintf("no expected combination for null model '%s' here.", null_model))
  )
}

# Summaries of a simulated distribution: standard error, percentile interval
# and two-sided p-value 2 * min(P(x <= 0), P(x >= 0)), bounded below by
# 1 / n_sim. Draws where the contrast is undefined (NaN: under MU, -Inf + Inf
# when several means of a draw are not positive) are left out; the callers
# make the contrast not estimable when they are more than 5% of the draws.
summarise_draws <- function(draws, level) {
  draws <- draws[!is.nan(draws)]
  alpha <- (1 - level) / 2
  q <- stats::quantile(draws, probs = c(alpha, 1 - alpha), names = FALSE, type = 7)
  n <- length(draws)
  p <- 2 * min(mean(draws <= 0), mean(draws >= 0))
  list(
    se = draw_sd(draws),
    lower = q[[1L]],
    upper = q[[2L]],
    p_value = min(1, max(p, 1 / n))
  )
}

# Standard deviation of draws, NA when some are infinite.
draw_sd <- function(draws) {
  draws <- draws[!is.nan(draws)]
  if (all(is.finite(draws))) stats::sd(draws) else NA_real_
}

# Share of draws where a contrast is undefined, and the reason it is then not
# estimable.
undefined_share <- function(draws) {
  mean(is.nan(draws))
}

undefined_reason <- function() {
  paste(
    "The multiplicative interaction is undefined in more than 5% of the simulation",
    "draws, where the combination (or the reference) and a stressor alone both have",
    "means that are not positive."
  )
}

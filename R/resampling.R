# Resampling tests of the null models AD and MU (internal) ---------------------
#
# A test compares, for one response or for each taxon of a community, a null
# model with the full model (one mean per treatment combination, and time)
# and resamples whole experimental units under the null model with the
# PIT-trap (Warton et al. 2017): the probability integral transform
# residuals of all the responses of a unit, at all its times, are resampled
# together and turned back into values with the quantile function of the
# null model at the samples that receive them.
#
# The null models constrain the means of the cells of a contrast set at
# each time: the reference (role 0), each stressor alone (roles 1..m) and
# their full combination (role m + 1).
# * "MU": log mu = b0 + sum(bj sj), a GLM with a log link (stats::glm.fit()).
# * "AD": mu_c = mu_0 + sum(mu_j - mu_0), an identity link. For responses
#   that cannot be negative the means are kept non-negative: when AD expects
#   a negative mean for the combination, the null model is fitted at the
#   boundary, and an absent combination deviates from it (Madge Pimentel et
#   al. 2025, Fig. 1: flooring).
# * "AD_taxa": AD truncated at zero (Thompson et al. 2018, eq. 3): when the
#   means of the reference and the stressors alone add up to zero or less and
#   the combination has nothing, the null model fits it.
# The means of each time are fitted by maximum quasi-likelihood with the
# variance function of the family, with its shape parameters fixed (the
# power of a Tweedie, the size of a negative binomial); the dispersion of
# the null model (Pearson) gives the distribution of the PIT-trap.

# Families ---------------------------------------------------------------------

rs_family_names <- function() {
  c("poisson", "nbinom2", "nbinom1", "gaussian", "gamma", "lognormal", "tweedie")
}

# Variance mu^p (p = 0 Gaussian, 1 Poisson and NB1, 2 gamma and lognormal,
# the Tweedie power) or mu + mu^2 / theta (NB2). `continuous`: a dispersion
# parameter of a continuous distribution (its quantiles are the means when
# it is zero). The statistic of every family is the drop in deviance scaled
# by the deviance of the null model (see rs_statistic()).
rs_family <- function(name, power = NA_real_, theta = NA_real_) {
  list(
    name = name,
    var_power = switch(name, gaussian = 0, poisson = , nbinom1 = 1, gamma = , lognormal = 2,
                       tweedie = power, nbinom2 = NA_real_),
    theta = theta,
    support = switch(name, gaussian = "real", gamma = , lognormal = "positive", "nonnegative"),
    discrete = name %in% c("poisson", "nbinom1", "nbinom2"),
    continuous = name %in% c("gaussian", "gamma", "lognormal", "tweedie")
  )
}

rs_variance <- function(mu, fam) {
  if (identical(fam$name, "nbinom2")) mu + mu^2 / fam$theta else mu^fam$var_power
}

rs_unit_deviance <- function(y, mu, fam) {
  mu <- rep_len(mu, length(y))
  if (identical(fam$name, "nbinom2")) {
    th <- fam$theta
    d <- 2 * (y + th) * log((mu + th) / (y + th))
    pos <- y > 0
    d[pos] <- d[pos] + 2 * y[pos] * log(y[pos] / mu[pos])
    return(pmax(d, 0))
  }
  p <- fam$var_power
  if (p == 0) {
    return((y - mu)^2)
  }
  if (p == 1) {
    d <- 2 * mu
    pos <- y > 0
    d[pos] <- 2 * (y[pos] * log(y[pos] / mu[pos]) - (y[pos] - mu[pos]))
    return(pmax(d, 0))
  }
  if (p == 2) {
    return(pmax(2 * (log(mu / y) + (y - mu) / mu), 0))
  }
  tweedie_unit_deviance(y, mu, p)
}

# Family object of stats::glm.fit() with a log link and the variance and
# deviance of `fam`.
rs_glm_family <- function(fam) {
  force(fam)
  structure(list(
    family = paste0("must_", fam$name),
    link = "log",
    linkfun = function(mu) log(mu),
    linkinv = function(eta) pmax(exp(eta), .Machine$double.eps),
    mu.eta = function(eta) pmax(exp(eta), .Machine$double.eps),
    valideta = function(eta) TRUE,
    variance = function(mu) rs_variance(mu, fam),
    validmu = function(mu) all(is.finite(mu)) && all(mu > 0),
    dev.resids = function(y, mu, wt) wt * rs_unit_deviance(y, mu, fam),
    aic = function(y, n, mu, wt, dev) NA_real_,
    initialize = expression({
      n <- rep(1, nobs)
      mustart <- pmax(y, 0) + 0.1 * (y <= 0)
    }),
    power = fam$var_power
  ), class = "family")
}

# Dispersion of the null model for the PIT-trap: the variance (Gaussian),
# Pearson's estimate (gamma, lognormal as its coefficient of variation
# squared, Tweedie), the excess over Poisson (NB1); NB2 keeps its size.
rs_dispersion <- function(y, mu, fam, df) {
  if (identical(fam$name, "poisson")) {
    return(NA_real_)
  }
  if (identical(fam$name, "nbinom2")) {
    return(fam$theta)
  }
  if (identical(fam$name, "gaussian")) {
    return(sum((y - mu)^2) / df)
  }
  ok <- mu > 0
  x2 <- sum((y[ok] - mu[ok])^2 / rs_variance(mu[ok], fam)) / df
  if (identical(fam$name, "nbinom1")) max(x2 - 1, 0) else x2
}

rs_cdf_discrete <- function(q, mu, disp, fam) {
  out <- switch(
    fam$name,
    poisson = stats::ppois(q, mu),
    nbinom2 = stats::pnbinom(q, size = fam$theta, mu = mu),
    nbinom1 = if (disp > 0) {
      stats::pnbinom(q, size = pmax(mu, 1e-300) / disp, mu = mu)
    } else {
      stats::ppois(q, mu)
    }
  )
  out[mu <= 0] <- as.numeric(q[mu <= 0] >= 0)
  out
}

# Probability integral transform residuals (randomised for counts and for
# the zeros of a Tweedie), kept inside (0, 1).
rs_pit <- function(y, mu, disp, fam) {
  n <- length(y)
  u <- switch(
    fam$name,
    gaussian = stats::pnorm(y, mu, sqrt(disp)),
    gamma = stats::pgamma(y, shape = 1 / disp, scale = mu * disp),
    lognormal = {
      s2 <- log1p(disp)
      stats::plnorm(y, log(mu) - s2 / 2, sqrt(s2))
    },
    tweedie = tweedie_pit(y, mu, disp, fam$var_power),
    {
      hi <- rs_cdf_discrete(y, mu, disp, fam)
      lo <- numeric(n)
      pos <- y > 0
      lo[pos] <- rs_cdf_discrete(y[pos] - 1, mu[pos], disp, fam)
      lo + stats::runif(n) * (hi - lo)
    }
  )
  pmin(pmax(u, 1e-10), 1 - 1e-10)
}

rs_quantile <- function(u, mu, disp, fam) {
  if (fam$continuous && !(disp > 0)) {
    return(mu)
  }
  switch(
    fam$name,
    gaussian = stats::qnorm(u, mu, sqrt(disp)),
    gamma = stats::qgamma(u, shape = 1 / disp, scale = mu * disp),
    lognormal = {
      s2 <- log1p(disp)
      stats::qlnorm(u, log(mu) - s2 / 2, sqrt(s2))
    },
    tweedie = qtweedie_series(u, mu, disp, fam$var_power),
    poisson = stats::qpois(u, mu),
    nbinom2 = stats::qnbinom(u, size = fam$theta, mu = mu),
    nbinom1 = {
      out <- if (disp > 0) {
        stats::qnbinom(u, size = pmax(mu, 1e-300) / disp, mu = mu)
      } else {
        stats::qpois(u, mu)
      }
      out[mu <= 0] <- 0
      out
    }
  )
}

# Fits ---------------------------------------------------------------------------

# Layout of the samples of a test: the role of each sample, its time (1
# without times), the cells of the full model (time and role) and the
# design of the multiplicative model. `env` holds the indicators `away`
# (factors with levels FALSE and TRUE) and, with all times, `.time`.
rs_layout <- function(env, away, all_times) {
  S <- vapply(away, function(nm) as.character(env[[nm]]) == "TRUE", logical(nrow(env)))
  S <- matrix(S, nrow = nrow(env))
  m <- ncol(S)
  n_away <- rowSums(S)
  role <- ifelse(n_away == 0L, 0L, ifelse(n_away == m, m + 1L, max.col(S, ties.method = "first")))
  time <- if (all_times) as.integer(droplevels(factor(env$.time))) else rep(1L, nrow(env))
  main <- paste(away, collapse = " + ")
  x0 <- stats::model.matrix(stats::as.formula(
    if (all_times) paste("~ .time * (", main, ")") else paste("~", main)
  ), env)
  key <- (time - 1L) * (m + 2L) + role
  list(m = m, role = as.integer(role), time = time, n_times = max(time), x0 = x0,
       group = factor(key, levels = sort(unique(key))), s = S)
}

# Samples of a test: `d` holds the samples of the cells of a set at one time
# (or at all its times), with `.context`, `.cell`, `.time`, `.unit` and the
# stressor columns. Returns the indicators of the stressors of the set
# (`env`), the layout, the units, and why the units cannot be resampled
# whole ("" when they can).
# Why the units of a set are not independent replicates to resample: some
# stressor of the set is applied to whole groups of units (whole plots, or
# groups confounded with it), so that the groups are the replicates.
whole_group_problem <- function(design, in_set) {
  g <- design$groups
  if (is.null(g) || nrow(g) == 0L) {
    return("")
  }
  for (k in which(g$structure %in% c("whole_units", "confounded"))) {
    hit <- intersect(strsplit(g$between[[k]], ", ", fixed = TRUE)[[1L]], in_set)
    if (length(hit) > 0L) {
      return(sprintf(
        paste("%s %s applied to whole groups of %s, so the groups, not the units, are",
              "the replicates."),
        format_items(quote_items(hit), max = Inf), if (length(hit) == 1L) "is" else "are",
        g$group[[k]]
      ))
    }
  }
  ""
}

rs_samples <- function(d, in_set, control, all_times) {
  cell <- paste_key(d$.context, d$.cell)
  time <- if (all_times) droplevels(factor(d$.time)) else NULL
  unit <- droplevels(factor(as.character(d$.unit)))
  out <- list(problem = "", unit = unit)
  units_per_cell <- tapply(as.character(unit), if (all_times) paste(cell, time) else cell,
                           function(u) length(unique(u)))
  if (any(units_per_cell < 2L)) {
    out$problem <- "Some combination of the set has fewer than two units at this time."
    return(out)
  }
  samples <- if (all_times) table(unit, time) else table(unit)
  if (length(unique(as.integer(samples))) > 1L) {
    out$problem <- if (all_times) {
      paste(
        "Units sampled a different number of times: resampling whole units over",
        "all times needs every unit sampled at every time."
      )
    } else {
      "Units with a different number of samples at this time cannot be resampled whole."
    }
    return(out)
  }
  env <- data.frame(cell = factor(cell, levels = unique(cell)), stringsAsFactors = FALSE)
  away <- character()
  for (j in seq_along(in_set)) {
    nm <- paste0(".s", j)
    env[[nm]] <- factor(as.character(d[[in_set[[j]]]]) != control[[in_set[[j]]]],
                        levels = c(FALSE, TRUE))
    away <- c(away, nm)
  }
  if (all_times) {
    env$.time <- time
  }
  out$env <- env
  out$away <- away
  out$layout <- rs_layout(env, away, all_times)
  out
}

# Maximum likelihood rate (mean per unit of effort) of each group.
rs_rates <- function(y, e, group, fam) {
  g <- as.integer(group)
  k <- nlevels(group)
  if (identical(fam$name, "nbinom2")) {
    n <- tabulate(g, k)
    e_mean <- as.vector(rowsum(e, g, reorder = TRUE)) / n
    out <- as.vector(rowsum(y, g, reorder = TRUE)) / (n * e_mean)
    varying <- which(as.vector(rowsum(abs(e - e_mean[g]), g, reorder = TRUE)) >
                       1e-12 * e_mean)
    for (j in varying) {
      out[[j]] <- nb2_rate(y[g == j], e[g == j], fam$theta)
    }
    return(out)
  }
  p <- fam$var_power
  as.vector(rowsum(y * e^(1 - p), g, reorder = TRUE)) /
    as.vector(rowsum(e^(2 - p), g, reorder = TRUE))
}

nb2_rate <- function(y, e, theta) {
  if (all(y == 0)) {
    return(0)
  }
  score <- function(r) sum((y - e * r) / (e * r + theta))
  stats::uniroot(score, c(0, max(y / e) + 1), tol = 1e-12)$root
}

# Full model: one rate per group; rates per sample and the deviance.
rs_full <- function(y, e, group, fam) {
  rate <- rs_rates(y, e, group, fam)[as.integer(group)]
  list(rate = rate, deviance = sum(rs_unit_deviance(y, e * rate, fam)))
}

# Null model. Returns the means, the deviance and where its fit starts in a
# resample (`start`).
rs_null <- function(y, e, layout, fam, null_model, start = NULL) {
  if (identical(null_model, "MU")) {
    fit <- stats::glm.fit(layout$x0, y, offset = log(e), family = rs_glm_family(fam),
                          etastart = start, control = stats::glm.control(maxit = 100L))
    mu <- fit$fitted.values
    mu[y == 0 & mu <= 1e-10 * max(mu)] <- 0
    return(list(mu = mu, deviance = sum(rs_unit_deviance(y, mu, fam)),
                start = fit$linear.predictors, converged = fit$converged))
  }
  mu <- numeric(length(y))
  for (t in seq_len(layout$n_times)) {
    i <- layout$time == t
    mu[i] <- rs_ad_time(y[i], e[i], layout$role[i], layout$m, fam,
                        truncate = identical(null_model, "AD_taxa"))$mu
  }
  list(mu = mu, deviance = sum(rs_unit_deviance(y, mu, fam)), start = NULL, converged = TRUE)
}

# Additive null model at one time. Gaussian means are unconstrained (least
# squares). Otherwise the rates of the cells are non-negative: the reference
# r0, the stressors alone rj and the combination sum(rj) - (m - 1) r0. They
# are fitted by maximum likelihood with Fisher scoring (iteratively
# reweighted least squares with the identity link), once with the cells
# that have individuals free and once for each set of cells without
# individuals whose rates are fixed at zero; the fit with the smallest
# deviance is kept. When the effort is the same within each cell, the
# deviance is minimised from the cell means (for these families,
# sum(d(y, mu)) = n d(mean(y), mu) + constant).
rs_ad_time <- function(y, e, role, m, fam, truncate) {
  idx <- role + 1L
  if (identical(fam$support, "real")) {
    applied <- outer(role, seq_len(m), function(r, j) r == j | r == m + 1L)
    x <- e * cbind(1, applied * 1)
    coef <- stats::lm.fit(x, y)$coefficients
    return(list(mu = drop(x %*% coef)))
  }
  free <- rs_rates(y, e, factor(role, levels = 0:(m + 1L)), fam)
  n <- tabulate(idx, m + 2L)
  empty <- as.vector(rowsum(as.numeric(y != 0), idx, reorder = TRUE)) == 0
  if (truncate && empty[[m + 2L]] && sum(free[2:(m + 1L)]) - (m - 1) * free[[1L]] <= 0) {
    return(list(mu = e * free[idx]))
  }
  e_cell <- as.vector(rowsum(e, idx, reorder = TRUE)) / n
  if (all(abs(e - e_cell[idx]) <= 1e-12 * e_cell[idx])) {
    yy <- as.vector(rowsum(y, idx, reorder = TRUE)) / n
    ee <- e_cell
    ww <- n
    ii <- seq_len(m + 2L)
  } else {
    yy <- y
    ee <- e
    ww <- rep(1, length(y))
    ii <- idx
  }
  rates <- ad_fit(yy, ee, ww, ii, m, fam, free, empty)
  rates[rates <= 1e-10 * max(rates) & empty] <- 0
  list(mu = e * rates[idx])
}

# Rates of the cells (reference, stressors alone, combination) from the
# reference and the stressors alone.
ad_matrix <- function(m) {
  rbind(c(1, numeric(m)), cbind(0, diag(m)), c(-(m - 1), rep(1, m)))
}

ad_fit <- function(yy, ee, ww, ii, m, fam, free, empty) {
  a <- ad_matrix(m)
  x <- ee * a[ii, , drop = FALSE]
  zeros <- which(empty)
  sets <- c(list(integer()), unlist(lapply(seq_along(zeros), function(k) {
    utils::combn(zeros, k, simplify = FALSE)
  }), recursive = FALSE))
  best <- NULL
  for (fixed in sets) {
    fit <- ad_scoring(a, x, yy, ee, ww, ii, m, fam, free, fixed)
    if (!is.null(fit) && (is.null(best) || fit$value < best$value)) {
      best <- fit
    }
  }
  if (is.null(best)) numeric(m + 2L) else best$rates
}

# Fisher scoring with the rates of the cells `fixed` at zero. The parameters
# live in the null space of those constraints; steps are halved until the
# rates are feasible and the deviance does not increase. NULL when no
# feasible start exists.
ad_scoring <- function(a, x, yy, ee, ww, ii, m, fam, free, fixed) {
  k <- m + 2L
  if (all(c(1L, k) %in% fixed)) {
    return(NULL)
  }
  singles <- pmax(free[2:(m + 1L)], 1e-8 * max(free, 1e-300))
  singles[fixed[fixed %in% 2:(m + 1L)] - 1L] <- 0
  total <- sum(singles)
  if (!(total > 0)) {
    return(NULL)
  }
  ends <- (m - 1) * free[[1L]] + free[[k]]
  share <- if (1L %in% fixed) {
    0
  } else if (k %in% fixed) {
    1
  } else if (ends > 0) {
    min(max((m - 1) * free[[1L]] / ends, 0.001), 0.999)
  } else {
    0.5
  }
  theta <- c(share * total / (m - 1), singles)
  basis <- if (length(fixed) > 0L) {
    q <- qr(t(a[fixed, , drop = FALSE]))
    if (q$rank >= m + 1L) {
      return(NULL)
    }
    qr.Q(q, complete = TRUE)[, (q$rank + 1L):(m + 1L), drop = FALSE]
  } else {
    diag(m + 1L)
  }
  theta <- drop(basis %*% crossprod(basis, theta))
  open <- !(ii %in% fixed)
  z <- x[open, , drop = FALSE] %*% basis
  y_open <- yy[open]
  w_open <- ww[open]
  deviance_at <- function(th) {
    rates <- drop(a %*% th)
    rates[fixed] <- 0
    if (any(rates < -1e-12 * max(abs(rates)))) {
      return(Inf)
    }
    mu <- ee * pmax(rates, 0)[ii]
    if (any(mu <= 0 & yy > 0)) {
      return(Inf)
    }
    sum(ww * rs_unit_deviance(yy, mu, fam))
  }
  value <- deviance_at(theta)
  if (!is.finite(value)) {
    return(NULL)
  }
  for (iteration in seq_len(100L)) {
    mu <- drop(z %*% crossprod(basis, theta))
    w <- w_open / rs_variance(pmax(mu, 1e-12 * max(mu)), fam)
    phi <- tryCatch(qr.solve(crossprod(z, w * z), crossprod(z, w * y_open), tol = 1e-12),
                    error = function(e) NULL)
    if (is.null(phi)) {
      break
    }
    target <- drop(basis %*% phi)
    step <- 1
    repeat {
      candidate <- theta + step * (target - theta)
      new_value <- deviance_at(candidate)
      if (new_value <= value || step < 1e-8) {
        break
      }
      step <- step / 2
    }
    if (!(new_value <= value)) {
      break
    }
    done <- value - new_value <= 1e-11 * (abs(new_value) + 1e-8)
    theta <- candidate
    value <- new_value
    if (done) {
      break
    }
  }
  rates <- pmax(drop(a %*% theta), 0)
  rates[fixed] <- 0
  list(rates = rates, value = value)
}

# The drop in deviance scaled by the deviance of the null model, df0 (D0 -
# D1) / D0, for every family: a likelihood ratio divided by the dispersion
# estimated from the null model, which does not depend on the dispersion
# assumed (the size of a negative binomial, fixed in the resamples, or the
# absence of overdispersion of a Poisson) nor on the unit of the response.
# The resamples of residuals of fitted models are less variable than the
# data, and in simulations a likelihood ratio with a fixed dispersion
# rejected true null models too often.
rs_statistic <- function(d0, d1, df0, fam) {
  scaled_drop(d0, d1, df0)
}

scaled_drop <- function(d0, d1, df0) {
  if (!is.finite(d0) || d0 <= 0) {
    return(0)
  }
  max(0, df0 * (d0 - d1) / d0)
}

# Test -----------------------------------------------------------------------------

# Resampling test of one null model on the columns of Y (one response, or the
# taxa of a community) with families `fams`, efforts `effort` (NULL or a
# matrix like Y), the layout of the samples and their units (a factor).
# Returns the statistic (sum over columns), its degrees of freedom and
# p-value, the statistics and step-down p-values of the columns, the rates
# of the full model (per sample, in the units of Y) and warnings.
rs_test <- function(Y, effort, layout, unit, fams, null_model, n_boot) {
  n <- nrow(Y)
  k <- ncol(Y)
  E <- if (is.null(effort)) matrix(1, n, k) else effort
  # Continuous non-negative responses are divided by their mean positive
  # value: these families are closed under scaling, which leaves the
  # statistics and residuals unchanged and keeps the means away from the
  # lower bound of glm.fit() whatever the unit of the response.
  scale <- vapply(seq_len(k), function(j) {
    if (fams[[j]]$discrete || identical(fams[[j]]$support, "real")) 1 else mean(Y[Y[, j] > 0, j])
  }, numeric(1))
  Y <- sweep(Y, 2L, scale, `/`)
  # Positions within units: the samples of a unit in time order.
  ord <- order(as.integer(unit), layout$time)
  position <- integer(n)
  position[ord] <- stats::ave(seq_len(n), unit[ord], FUN = seq_along)
  n_units <- nlevels(unit)
  sample_at <- matrix(NA_integer_, n_units, max(position))
  sample_at[cbind(as.integer(unit), position)] <- seq_len(n)
  from <- as.vector(t(sample_at[, position, drop = FALSE]))
  target <- rep(seq_len(n), times = n_units)
  n_par0 <- layout$n_times * (layout$m + 1L)
  df0 <- n - n_par0
  warnings <- character()
  keep_warning <- function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
  statistic <- numeric(k)
  rate <- matrix(NA_real_, n, k, dimnames = list(NULL, colnames(Y)))
  null <- vector("list", k)
  boot_y <- vector("list", k)
  for (j in seq_len(k)) {
    fam <- fams[[j]]
    fit0 <- withCallingHandlers(rs_null(Y[, j], E[, j], layout, fam, null_model),
                                warning = keep_warning)
    full <- rs_full(Y[, j], E[, j], layout$group, fam)
    statistic[[j]] <- rs_statistic(fit0$deviance, full$deviance, df0, fam)
    rate[, j] <- full$rate * scale[[j]]
    disp <- rs_dispersion(Y[, j], fit0$mu, fam, df0)
    u <- rs_pit(Y[, j], fit0$mu, disp, fam)
    # Element [r, k]: the residual of unit k at the position of sample r,
    # given the null mean of sample r (computed once for each mean).
    key <- (match(fit0$mu, unique(fit0$mu))[target] - 1) * n + from
    first <- which(!duplicated(key))
    q <- rs_quantile(u[from[first]], fit0$mu[target[first]], disp, fam)
    boot_y[[j]] <- matrix(q[match(key, key[first])], nrow = n, ncol = n_units)
    null[[j]] <- fit0
  }
  # A resample counts only if every column was fitted: its statistic is then
  # finite. Failed fits are not statistics of zero, which would count as
  # resamples that did not reach the observed statistic.
  boot <- matrix(NA_real_, n_boot, k)
  failures <- character()
  for (b in seq_len(n_boot)) {
    drawn <- sample.int(n_units, n_units, replace = TRUE)[as.integer(unit)]
    for (j in seq_len(k)) {
      y <- boot_y[[j]][cbind(seq_len(n), drawn)]
      if (!any(y != 0)) {
        # Only zeros: both models fit them exactly.
        boot[b, j] <- 0
        next
      }
      fam <- fams[[j]]
      value <- tryCatch({
        fit0 <- suppressWarnings(rs_null(y, E[, j], layout, fam, null_model,
                                         start = null[[j]]$start))
        if (isFALSE(fit0$converged)) stop("the null model did not converge", call. = FALSE)
        full <- rs_full(y, E[, j], layout$group, fam)
        rs_statistic(fit0$deviance, full$deviance, df0, fam)
      }, error = function(e) structure(NA_real_, reason = conditionMessage(e)))
      if (!is.finite(value)) {
        failures <- c(failures, if (is.null(attr(value, "reason"))) {
          "the statistic is not finite"
        } else {
          attr(value, "reason")
        })
        next
      }
      boot[b, j] <- value
    }
  }
  valid <- stats::complete.cases(boot)
  n_valid <- sum(valid)
  problem <- ""
  if (n_valid < n_boot) {
    warnings <- c(warnings, sprintf(
      "%d of %d resamples could not be fitted (%s) and were left out.", n_boot - n_valid,
      n_boot, format_items(unique(failures), max = 2L)
    ))
    if (n_boot - n_valid > rs_max_lost * n_boot) {
      problem <- sprintf(
        paste("only %d of %d resamples could be fitted (%s); at most %s%% may be lost for",
              "the test to describe the resampling distribution."),
        n_valid, n_boot, format_items(unique(failures), max = 2L), format(100 * rs_max_lost)
      )
    }
  }
  total <- sum(statistic)
  observed <- stats::setNames(statistic, colnames(Y))
  kept <- boot[valid, , drop = FALSE]
  enough <- !nzchar(problem)
  list(statistic = total, df = layout$n_times,
       p_value = if (enough) (1 + sum(rowSums(kept) >= total - 1e-8)) / (n_valid + 1) else NA_real_,
       taxa_statistic = observed,
       taxa_p = if (enough) step_down_p(observed, kept) else observed * NA_real_,
       rate = rate, n_boot_valid = n_valid, n_boot_failed = n_boot - n_valid,
       problem = problem, warnings = unique(warnings))
}

# Share of resamples (or simulation draws) that may be lost before a test or
# an interval no longer describes the distribution it was asked for.
rs_max_lost <- 0.05

# Step-down adjusted p-values of the columns (free step-down resampling, as
# mvabund's p.uni = "adjusted"): successive maxima of the resampled
# statistics, from the smallest observed one up, and monotone p-values.
step_down_p <- function(observed, boot) {
  k <- length(observed)
  ord <- order(observed, decreasing = TRUE)
  q <- boot[, ord, drop = FALSE]
  if (k > 1L) {
    for (j in (k - 1L):1L) {
      q[, j] <- pmax(q[, j], q[, j + 1L])
    }
  }
  exceed <- colSums(q >= matrix(observed[ord] - 1e-8, nrow(q), k, byrow = TRUE))
  p <- cummax((exceed + 1) / (nrow(boot) + 1))
  out <- numeric(k)
  out[ord] <- p
  stats::setNames(out, names(observed))
}

# Net interaction of each column under AD or AD_taxa on the response scale,
# from the rates of the full model: mu_c - (mu_0 + sum(mu_j - mu_0)), with the
# expectation truncated at zero for AD_taxa; the average over times.
ad_net_deviation <- function(rate, layout, truncate) {
  m <- layout$m
  per_time <- vapply(seq_len(layout$n_times), function(t) {
    first <- vapply(0:(m + 1L), function(r) which(layout$time == t & layout$role == r)[[1L]],
                    integer(1))
    x <- rate[first, , drop = FALSE]
    expected <- x[1L, ] + colSums(x[2:(m + 1L), , drop = FALSE] -
                                    matrix(x[1L, ], m, ncol(x), byrow = TRUE))
    if (truncate) {
      expected <- pmax(expected, 0)
    }
    x[m + 2L, ] - expected
  }, numeric(ncol(rate)))
  rowMeans(matrix(per_time, nrow = ncol(rate)))
}

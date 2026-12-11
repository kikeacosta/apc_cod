# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# APC model functions (sourced by 05-08)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# For one country, sex and cause, deaths in age a (single years) and year p,
# cohort c = p - a:
#
#   D[a,p] ~ Poisson(E[a,p] * lambda[a,p])      (variance scaled by phi)
#   log lambda[a,p] = A(a) + delta * (p - pbar) + P~(p) + C~(c)
#
#   A(a)   age profile: natural spline (intercept included) + a separate
#          level for age 0 (infant mortality is not on the spline)
#   delta  the drift: the one linear trend that the data identify (the
#          linear trends of age, period and cohort are not separable,
#          a + c = p)
#   P~, C~ period and cohort CURVATURE: natural splines from which the
#          constant and linear trend have been projected out over the grid
#          of observed years / cohorts (Holford's detrending). they are
#          identified and invariant to how the drift is shared
#
# Holford's convention puts all the drift in the period (A(a) is then the
# cross-sectional age pattern at pbar). put it in the cohort instead and
# the age curve becomes the longitudinal one, A(a) + delta * a, and the
# cohort trend delta * (c - cbar): same fitted rates (apc_components()).
#
# phi = Pearson X2 / residual df (quasi-Poisson): national counts are
# overdispersed relative to Poisson; standard errors are scaled by sqrt(phi).
#
# submodels for the deviance table (Carstensen's sequence):
#   "A" age, "Ad" age + drift, "AP"  age + drift + P~, "AC" age + drift + C~,
#   "APC" all
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# detrended spline basis on an integer grid: columns orthonormal and
# orthogonal to 1 and x. rank = (number of ns columns) - 1
detrended_basis <- function(grid, knots, boundary = range(grid)) {
  B <- ns(grid, knots = knots, Boundary.knots = boundary)
  L <- cbind(1, grid - mean(grid))
  R <- B - L %*% solve(crossprod(L), crossprod(L, B))
  s <- svd(R)
  keep <- s$d > 1e-8 * s$d[1]
  U <- s$u[, keep, drop = FALSE]
  rownames(U) <- grid
  U
}

# knots at weighted quantiles (cohorts are weighted by deaths so that knots
# sit where the information is)
wquantile_knots <- function(x, w, n) {
  o <- order(x); cw <- cumsum(w[o]) / sum(w)
  k <- sapply(seq_len(n) / (n + 1), function(q) x[o][which(cw >= q)[1]])
  unique(round(k))
}

# default specification of the knots for a data set dt (age, year, deaths)
# age_basis "ns": natural spline (single years); "factor": one level per age
# (grouped ages, e.g. 5-year groups placed at low + 2; see 10)
apc_spec <- function(dt, age_knots = c(2, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90),
                     period_every = 5, cohort_every = 6, age0 = TRUE, age_basis = c("ns", "factor")) {
  age_basis <- match.arg(age_basis)
  pg <- sort(unique(dt$year)); ag <- sort(unique(dt$age))
  cg <- seq(min(pg) - max(ag), max(pg) - min(ag))
  coh <- dt$year - dt$age
  np <- max(1, floor((length(pg) - 1) / period_every))
  pk <- if (np >= 2) seq(min(pg), max(pg), length.out = np + 1)[-c(1, np + 1)] else mean(pg)
  nc <- max(2, min(25, round(length(unique(coh[dt$deaths > 0])) / cohort_every)))
  ck <- wquantile_knots(coh, dt$deaths + 1e-9, nc)
  list(age_grid = ag, period_grid = pg, cohort_grid = cg,
       age_knots = age_knots[age_knots > min(ag) & age_knots < max(ag)],
       period_knots = pk, cohort_knots = ck, age0 = age_basis == "ns" && age0 && min(ag) == 0, pbar = mean(pg),
       age_basis = age_basis)
}

# model matrix, with the column blocks recorded
apc_matrix <- function(age, year, spec, model = "APC") {
  Ba <- if (identical(spec$age_basis, "factor")) {
    diag(length(spec$age_grid))
  } else ns(spec$age_grid, knots = spec$age_knots, intercept = TRUE)
  if (spec$age0) Ba <- cbind(Ba, age0 = as.numeric(spec$age_grid == 0))
  Tp <- detrended_basis(spec$period_grid, spec$period_knots)
  Tc <- detrended_basis(spec$cohort_grid, spec$cohort_knots)
  ia <- match(age, spec$age_grid); ip <- match(year, spec$period_grid); ic <- match(year - age, spec$cohort_grid)
  stopifnot(!anyNA(ia), !anyNA(ip), !anyNA(ic))
  blocks <- list(A = Ba[ia, , drop = FALSE])
  if (model != "A") blocks$d <- matrix(year - spec$pbar, ncol = 1)
  if (model %in% c("AP", "APC")) blocks$P <- Tp[ip, , drop = FALSE]
  if (model %in% c("AC", "APC")) blocks$C <- Tc[ic, , drop = FALSE]
  X <- do.call(cbind, blocks)
  attr(X, "block") <- rep(names(blocks), sapply(blocks, ncol))
  attr(X, "bases") <- list(A = Ba, P = Tp, C = Tc)
  X
}

# fit one model. dt: age, year, deaths, pop (one country-sex-cause)
apc_fit <- function(dt, spec = apc_spec(dt), model = "APC") {
  dt <- dt[pop > 0]
  X <- apc_matrix(dt$age, dt$year, spec, model)
  off <- log(dt$pop)
  # counts are non-integer after the redistribution of unknown age / sex:
  # the likelihood is fine, only dpois() in the AIC complains
  f <- withCallingHandlers(glm.fit(X, dt$deaths, offset = off, family = poisson(), control = glm.control(maxit = 100)),
                           warning = function(w) if (grepl("non-integer", conditionMessage(w))) invokeRestart("muffleWarning"))
  if (!f$converged) warning("glm did not converge")
  mu <- f$fitted.values
  k <- f$rank; n <- nrow(dt)
  pearson <- sum((dt$deaths - mu)^2 / mu)
  phi <- max(1, pearson / (n - k))
  Q <- qr.R(f$qr)[seq_len(k), seq_len(k)]
  piv <- f$qr$pivot[seq_len(k)]
  V <- matrix(NA_real_, ncol(X), ncol(X))
  V[piv, piv] <- phi * chol2inv(Q)
  b <- f$coefficients; b[is.na(b)] <- 0
  structure(list(coef = b, vcov = V, block = attr(X, "block"), bases = attr(X, "bases"), spec = spec, model = model,
                 deviance = f$deviance, df_resid = n - k, rank = k, phi = phi, aic = f$aic, n = n,
                 converged = f$converged, data = dt[, .(age, year, deaths, pop, fitted = mu)]),
            class = "apcfit")
}

# deviance table of the nested sequence, with F tests (quasi-Poisson)
apc_anova <- function(dt, spec = apc_spec(dt)) {
  fits <- lapply(c(A = "A", Ad = "Ad", AP = "AP", AC = "AC", APC = "APC"), function(m) apc_fit(dt, spec, m))
  phi <- fits$APC$phi
  tab <- data.table(model = names(fits), deviance = sapply(fits, `[[`, "deviance"), df = sapply(fits, `[[`, "df_resid"),
                    aic = sapply(fits, `[[`, "aic"))
  ftest <- function(m0, m1) {
    dd <- fits[[m0]]$deviance - fits[[m1]]$deviance; ddf <- fits[[m0]]$df_resid - fits[[m1]]$df_resid
    c(dd, ddf, pf(dd / ddf / phi, ddf, fits$APC$df_resid, lower.tail = FALSE))
  }
  tests <- rbind(drift = ftest("A", "Ad"), period_given_Ad = ftest("Ad", "AP"), cohort_given_Ad = ftest("Ad", "AC"),
                 cohort_given_AP = ftest("AP", "APC"), period_given_AC = ftest("AC", "APC"))
  tests <- data.table(test = rownames(tests), dev_change = tests[, 1], df = tests[, 2], p_value = tests[, 3])
  list(table = tab, tests = tests, phi = phi)
}

# components on their grids, with standard errors.
#   age_cs   cross-sectional age profile at pbar (drift in period)
#   age_long longitudinal age profile (drift in cohort)
#   period   delta * (p - pbar) + P~(p)    period_curv  P~(p)
#   cohort   C~(c)  (+ delta * (c - cbar) in the "cohort_drift" version)
apc_components <- function(fit, z = qnorm(0.975)) {
  b <- fit$coef; V <- fit$vcov; blk <- fit$block; s <- fit$spec
  comp <- function(G, idx) {
    e <- as.vector(G %*% b[idx]); se <- sqrt(pmax(0, rowSums((G %*% V[idx, idx, drop = FALSE]) * G)))
    data.table(est = e, se = se, lo = e - z * se, hi = e + z * se)
  }
  ia <- which(blk == "A"); id <- which(blk == "d"); ip <- which(blk == "P"); ic <- which(blk == "C")
  out <- list()
  out$age_cs <- cbind(x = s$age_grid, comp(fit$bases$A, ia))
  if (length(id)) {
    out$drift <- comp(matrix(1), id)
    out$age_long <- cbind(x = s$age_grid, comp(cbind(fit$bases$A, s$age_grid - 0), c(ia, id)))
    Gp <- cbind(s$period_grid - s$pbar, if (length(ip)) fit$bases$P)
    out$period <- cbind(x = s$period_grid, comp(Gp, c(id, ip)))
  }
  if (length(ip)) out$period_curv <- cbind(x = s$period_grid, comp(fit$bases$P, ip))
  if (length(ic)) out$cohort_curv <- cbind(x = s$cohort_grid, comp(fit$bases$C, ic))
  out
}

# log-rates for any (age, year), with period / cohort curvature held at the
# last estimated value outside the fitted range (used for forecasting)
apc_predict <- function(fit, age, year) {
  s <- fit$spec; b <- fit$coef; blk <- fit$block
  clamp <- function(x, g) pmin(pmax(x, min(g)), max(g))
  eta <- as.vector(fit$bases$A[match(age, s$age_grid), , drop = FALSE] %*% b[blk == "A"])
  if (any(blk == "d")) eta <- eta + b[blk == "d"] * (year - s$pbar)
  if (any(blk == "P")) eta <- eta + as.vector(fit$bases$P[match(clamp(year, s$period_grid), s$period_grid), , drop = FALSE] %*% b[blk == "P"])
  if (any(blk == "C")) {
    coh <- year - age
    eta <- eta + as.vector(fit$bases$C[match(clamp(coh, s$cohort_grid), s$cohort_grid), , drop = FALSE] %*% b[blk == "C"])
  }
  eta
}

print.apcfit <- function(x, ...) {
  cat(sprintf("APC fit (%s): n = %d, rank = %d, deviance = %.1f on %d df, phi = %.2f, drift = %.4f/yr\n",
              x$model, x$n, x$rank, x$deviance, x$df_resid, x$phi,
              if (any(x$block == "d")) x$coef[x$block == "d"] else NA))
}

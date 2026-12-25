# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# H, the main cohort measure (sourced by 33, after refine_functions.R and
# joint_functions.R)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#   H(c) = sum_k w_k C_k(c), w_k the same for every cohort, sum_k w_k = 1
# C_k, the cohort curvature of cause k, is known up to a line a_k + b_k c. with
# fixed weights those lines add up to one line, so any linear function of H
# that ignores lines (detrending, the contrast below) is identified. causes
# add up exactly. exp(H) is a weighted geometric mean of the cause-specific
# cohort ratios, not the ratio of all-cause deaths (that is G)
# contrast  cohorts 1946-1964 minus the mean of 19 cohorts on each side,
#   1925-1943 and 1967-1985 (centres 1934, 1955, 1976: lines cancel). fixed in
#   advance and the same everywhere, so no search over runs
# ICD-10 step  each cause may jump in the year its country starts to use
#   ICD-10, by an amount that is quadratic in age (coding differs by age)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
index_xs <- 1915:1995
index_contrast <- function(xs, lo = 1925:1943, mid = 1946:1964, hi = 1967:1985) {
  v <- (xs %in% mid) / length(mid) - ((xs %in% lo) / length(lo) + (xs %in% hi) / length(hi)) / 2
  stopifnot(abs(sum(v)) < 1e-12, abs(sum(v * xs)) < 1e-9); v
}
# strict contrast: the same after taking the constant, linear and quadratic trend in
#   cohort out of H. a * p = (a^2 + p^2 - c^2) / 2: mortality improvement that
#   changes steadily with age is a quadratic trend in cohort, and only lines
#   cancel in H. also linear in C_k, so it splits exactly with the same weights.
#   conservative: part of a real bump looks quadratic and goes too (45)
index_strict <- function(con, xs) { L <- cbind(1, xs - 1955, (xs - 1955)^2); as.vector(con %*% (diag(length(xs)) - L %*% solve(crossprod(L), t(L)))) }
# cause models of H: evenly spaced knots (3 years, 4 cohorts) with a
# second-difference penalty, joint_design() of 27. the knots of 14 sit where the
# deaths are: for lung cancer the last one is at cohort 1955-58, and a bump at
# 1956 comes out 22-28 % too large even without noise. smoothing by REML, one
# cause at a time, causes not tied to the all-cause total
step_cols <- function(age, year, y0) { a <- (age - 50) / 30; (year >= y0) * cbind(1, a, a^2) }
index_design <- function(d, grid, y0 = NULL) {
  ds <- joint_design(d, grid); if (!is.null(y0)) ds$X$step <- step_cols(d$age, d$year, y0)
  ds$Xm <- unname(do.call(cbind, ds$X)); ds$blk <- rep(names(ds$X), vapply(ds$X, ncol, 1)); ds$grid <- grid; ds
}
# penalised IRLS with the smoothing parameters sp held fixed. returns what
# joint_cohort_vcov needs: vcov / phi = (X'WX + P)^-1 maps errors to coefficients
index_fit <- function(y, d, ds, sp, b0, light = FALSE) {
  X <- ds$Xm; P <- matrix(0, ncol(X), ncol(X)); for (n in names(ds$pen)) P[ds$blk == n, ds$blk == n] <- sp[[n]] * ds$pen[[n]]
  rid <- 1e-8; b <- b0; eta <- as.vector(X %*% b); conv <- FALSE
  pdev <- function(b, eta) -2 * sum(ifelse(y > 0, y * eta, 0) - d$pop * exp(eta)) + sum(b * (P %*% b)); f0 <- pdev(b, eta)
  for (it in 1:100) {
    mu <- d$pop * exp(eta); H <- crossprod(X, mu * X) + P; H <- H + diag(rid * diag(H) + 1e-10, ncol(X)); R <- chol(H)
    st <- backsolve(R, forwardsolve(t(R), crossprod(X, y - mu) - P %*% b)); a <- 1
    repeat { b1 <- b + a * as.vector(st); eta1 <- pmin(as.vector(X %*% b1), 5); f1 <- pdev(b1, eta1); if (is.finite(f1) && f1 <= f0 + 1e-9 * abs(f0)) break; a <- a / 2; if (a < 1e-8) break }
    if (a < 1e-8) { conv <- max(abs(st)) < 1e-4; break }
    done <- abs(f1 - f0) < 1e-10 * (abs(f0) + 1); b <- b1; eta <- eta1; f0 <- f1; if (done) { conv <- TRUE; break }
  }
  mu <- d$pop * exp(eta); o <- list(coef = b, block = ds$blk, bases = list(C = ds$UC), spec = list(cohort_grid = ds$grid), converged = conv, X = X)
  o$data <- data.table(age = d$age, year = d$year, deaths = y, pop = d$pop, fitted = mu); if (light) return(o)
  H <- crossprod(X, mu * X); A <- chol2inv(chol(H + P + diag(rid * diag(H + P) + 1e-10, ncol(X)))); o$edf <- sum(A * H); o$phi <- max(1, sum((y - mu)^2 / mu) / (length(y) - o$edf)); o$vcov <- o$phi * A; o
}
curv <- function(f, xs = index_xs) as.vector(f$bases$C[match(xs, f$spec$cohort_grid), ] %*% f$coef[f$block == "C"])
# deaths by cause of the cells sel (cells x causes), as shares
index_weights <- function(Y, sel) { w <- colSums(Y[sel, , drop = FALSE]); w / sum(w) }
# linear functions of H and of its causes. A: functions x cohorts; V: joint
# covariance (joint_cohort_vcov). total and se by row, part and part_se causes
index_est <- function(fk, w, A, V = NULL, xs = index_xs) {
  if (!is.matrix(A)) A <- t(A)
  part <- sapply(seq_along(fk), function(j) w[j] * as.vector(A %*% curv(fk[[j]], xs))); part <- matrix(part, nrow(A))
  o <- list(total = rowSums(part), part = part); if (is.null(V)) return(o)
  L <- do.call(cbind, lapply(seq_along(fk), function(j) w[j] * A %*% fk[[j]]$bases$C[match(xs, fk[[j]]$spec$cohort_grid), ]))
  q <- function(i) sqrt(pmax(0, rowSums((L[, i, drop = FALSE] %*% V$V[i, i]) * L[, i, drop = FALSE])))
  o$se <- q(seq_along(V$idx)); o$part_se <- matrix(sapply(seq_along(fk), function(j) q(which(V$idx == j))), nrow(A)); o$L <- L; o
}

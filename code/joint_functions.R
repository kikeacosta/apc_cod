# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Joint estimation of the cause models (sourced by 27, 27b, after
# refine_functions.R). After Camarda, Eilers & Gampe (2016): all-cause deaths
# are a sum of smooth exponential components, one per cause
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#   log mu_k = log E + A_k(a) + d_k p + P_k(p) + C_k(c) [+ S_k(a, p)]
#   P, C   detrended splines as in apc_functions.R but with more knots and a
#          second-difference penalty in place of chosen knots
#   S      Lexis (age x period) smooth, ridge penalty: departures from
#          the additive model, so the cohort effect may vary with age. its
#          basis is orthogonal, over the cells (unweighted), to the whole APC
#          space: C_k is then the cohort curvature averaged over ages, each
#          age counting the same (in the additive fits, ages count by deaths)
#   smoothing parameters: REML, one cause at a time (mgcv), then held fixed
# objective, all causes together (quasi-likelihoods)
#     sum_k [ l(y_k; mu_k) - pen_k / 2 ] / phi_k
#       + kappa * l(sum_k y_k; sum_k mu_k) / phi_all
#   kappa = 0 separate penalised fits; 1 the all-cause data count as one more
#   series; large: the causes are bent to fit the all-cause deaths. causes
#   already add up in the data, so the all-cause term brings no new
#   deaths: it changes how the misfit is shared among causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
joint_design <- function(d, xs_grid, lexis = FALSE) {
  yr <- sort(unique(d$year)); ag <- sort(unique(d$age)); co <- d$year - d$age
  inner <- function(g, by) { k <- seq(min(g), max(g), by = by); k[k > min(g) & k < max(g)] }
  UP <- detrended_basis(yr, inner(yr, 3)); UC <- detrended_basis(xs_grid, inner(xs_grid, 4))
  X <- list(A = diag(length(ag))[match(d$age, ag), ], d = matrix(d$year - mean(yr)), P = UP[match(d$year, yr), ], C = UC[match(co, xs_grid), ])
  pen <- list(P = crossprod(diff(UP, differences = 2)), C = crossprod(diff(UC, differences = 2)))
  if (lexis) {
    Ba <- ns(d$age, df = 5); Bp <- ns(d$year, df = 7)
    Q <- do.call(cbind, lapply(seq_len(ncol(Ba)), function(j) Ba[, j] * Bp))
    s <- svd(qr.resid(qr(do.call(cbind, X)), Q)); k <- s$d > 1e-6 * s$d[1]
    X$S <- s$u[, k] ; pen$S <- diag(sum(k))
  }
  pen <- lapply(pen, function(p) p / mean(diag(p)))
  list(X = X, pen = pen, UC = UC, xs_grid = xs_grid)
}

# REML smoothing parameters of one cause (quasi-Poisson)
reml_fit <- function(y, pop, ds) {
  dat <- c(list(y = y, off = log(pop)), ds$X); nm <- names(ds$pen)
  m <- suppressWarnings(mgcv::gam(as.formula(paste("y ~ -1 + offset(off) +", paste(names(ds$X), collapse = " + "))), data = dat, family = quasipoisson(),
                                  method = "REML", paraPen = setNames(lapply(ds$pen, list), nm)))
  b <- coef(m); b[is.na(b)] <- 0
  edf <- tapply(m$edf, rep(names(ds$X), vapply(ds$X, ncol, 1)), sum)
  list(b = unname(b), sp = setNames(m$sp, nm), phi = max(1, m$scale), edf = edf[names(ds$X)], conv = m$converged)
}

# penalised scoring for all the causes at once. Y cells x causes; B0 start
# (parameters x causes); sp list of smoothing parameters per cause
joint_fit <- function(Y, pop, ds, sp, phi, phi_a, kappa, B0, maxit = 60, tol = 1e-8) {
  X <- do.call(cbind, ds$X); blk <- rep(names(ds$X), vapply(ds$X, ncol, 1)); K <- ncol(Y); ya <- rowSums(Y)
  Pk <- lapply(sp, function(s) { P <- matrix(0, ncol(X), ncol(X)); for (n in names(ds$pen)) P[blk == n, blk == n] <- s[n] * ds$pen[[n]]; P })
  ql <- function(y, m) sum(ifelse(y > 0, y * log(m), 0) - m)
  obj <- function(B, M) sum(vapply(seq_len(K), function(k) (ql(Y[, k], M[, k]) - sum(B[, k] * (Pk[[k]] %*% B[, k])) / 2) / phi[k], 1)) + kappa * ql(ya, rowSums(M)) / phi_a
  mu <- function(B) pop * exp(pmin(X %*% B, 5))
  B <- B0; M <- mu(B); f <- obj(B, M); conv <- FALSE
  # H^-1 by blocks (Woodbury): H = diag(H_k) + kappa / phi_a * J' diag(1 / mu_a) J, J = [mu_k X]
  prep <- function(M) {
    Hi <- lapply(seq_len(K), function(k) { H <- (crossprod(X, M[, k] * X) + Pk[[k]]) / phi[k]; chol2inv(chol(H + diag(1e-9 * mean(diag(H)), ncol(X)))) })
    if (kappa == 0) return(list(Hi = Hi))
    JH <- lapply(seq_len(K), function(k) (M[, k] * X) %*% Hi[[k]])
    Mid <- Reduce(`+`, lapply(seq_len(K), function(k) tcrossprod(JH[[k]], M[, k] * X)))
    list(Hi = Hi, JH = JH, Ci = chol2inv(chol(Mid + diag(rowSums(M) * phi_a / kappa))))
  }
  step <- function(h, S) {                                  # S: list of score blocks (parameters x columns)
    Z <- Map(`%*%`, h$Hi, S)
    if (is.null(h$Ci)) return(Z)
    q <- h$Ci %*% Reduce(`+`, Map(`%*%`, h$JH, S)); Map(function(z, J) z - crossprod(J, q), Z, h$JH)
  }
  for (it in seq_len(maxit)) {
    ra <- (ya - rowSums(M)) / rowSums(M)
    S <- lapply(seq_len(K), function(k) (crossprod(X, Y[, k] - M[, k]) - Pk[[k]] %*% B[, k]) / phi[k] + kappa / phi_a * crossprod(X, M[, k] * ra))
    D <- do.call(cbind, step(prep(M), S)); a <- 1
    repeat { B1 <- B + a * D; M1 <- mu(B1); f1 <- obj(B1, M1); if (is.finite(f1) && f1 >= f - 1e-9 * abs(f)) break; a <- a / 2; if (a < 1e-6) break }
    if (a < 1e-6) { conv <- max(abs(D)) < 1e-4; break }
    done <- abs(f1 - f) < tol * (abs(f) + 1); B <- B1; M <- M1; f <- f1
    if (done) { conv <- TRUE; break }
  }
  h <- prep(M); jc <- which(blk == "C")
  # maps Pearson errors to the cohort coefficients: E is cells x causes x draws
  draw_C <- function(E, blocks = "C") {
    jc <- which(blk %in% blocks)
    nd <- dim(E)[3]; ra <- 0; R <- lapply(seq_len(K), function(k) sqrt(M[, k]) * E[, k, ]); if (kappa > 0) ra <- Reduce(`+`, R) / rowSums(M)
    lapply(step(h, lapply(seq_len(K), function(k) crossprod(X, R[[k]]) / phi[k] + if (kappa > 0) kappa / phi_a * crossprod(X, M[, k] * ra) else 0)), function(z) z[jc, , drop = FALSE])
  }
  list(B = B, M = M, blk = blk, conv = conv, it = it, draw_C = draw_C, X = X)
}

# G and kappa over cohorts xs from fitted deaths M and curvature matrix C (xs x causes)
kappa_of <- function(Dk, C) {
  D0 <- Dk * exp(-C); s1 <- rowSums(Dk); s0 <- rowSums(D0); G <- log(s1 / s0)
  (Dk - D0) / ifelse(abs(G) > 1e-12, (s1 - s0) / G, s1)
}
cohort_sums <- function(M, co, xs) rowsum(M, co)[as.character(xs), , drop = FALSE]

# draws of the Pearson errors (cells x causes x nd) from the variance
# components W of 24 (joint_cohort_vcov)
draw_errors <- function(W, year, age, nd) {
  Ts <- error_components(year, age); n <- length(year); K <- dim(W)[1]; E <- array(0, c(n, K, nd))
  for (c in seq_along(Ts)) {
    Lt <- if (c == 1) diag(n) else psd_root(Ts[[c]]); Lw <- psd_root(W[, , c]); Z <- Lt %*% matrix(rnorm(n * K * nd), n)
    E <- E + aperm(array(Lw %*% matrix(aperm(array(Z, c(n, K, nd)), c(2, 1, 3)), K), c(K, n, nd)), c(2, 1, 3))
  }
  E
}

# the same map for a separate fit of 14: Pearson errors -> cohort coefficients
sep_map <- function(f) {
  ic <- which(f$block == "C"); A <- f$vcov / f$phi; A[is.na(A)] <- 0
  A[ic, , drop = FALSE] %*% t(sqrt(f$data$fitted) * apc_matrix(f$data$age, f$data$year, f$spec, "APC"))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Every method of 35b as one function of the deaths, without standard errors
# (sourced by 35c, after refine_, joint_ and index_functions.R)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# same estimators as 35b: Rscript code/35c_method_scores.R check compares them
# with its tables on the real data. smoothing is chosen once (method_setup) and
# then held fixed, as in the simulations of 33
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# split of improvement rates (30), with the ICD-10 step as a jump in one year
improvement_split <- function(Y, d, B, grid, xs, y0) {
  D <- rowSums(Y); j <- match(paste(d$age, d$year - 1), paste(d$age, d$year)); i <- which(!is.na(j)); j <- j[i]
  s <- D[i] + D[j]; e <- (d$pop[i] - d$pop[j]) / (d$pop[i] + d$pop[j]); im <- 2 * ((Y[j, , drop = FALSE] - Y[i, , drop = FALSE]) / s + (Y[j, , drop = FALSE] + Y[i, , drop = FALSE]) / s * e)
  co <- d$year[i] - d$age[i]; dB <- -(B[match(co, grid), ] - B[match(co - 1, grid), ])
  X <- cbind(model.matrix(~ factor(d$age[i]) + factor(d$year[i])), step_cols(d$age[i], d$year[i], y0) - step_cols(d$age[i], d$year[i] - 1, y0), dB); b <- as.matrix(lm.wfit(X, im, s)$coefficients); b[is.na(b)] <- 0
  B[match(xs, grid), ] %*% b[ncol(X) - ncol(B):1 + 1, , drop = FALSE]
}
split_methods <- c("H", "G", "fixed_age", "joint", "joint_ap", "age_cohort", "improvement"); total_methods <- c(split_methods, "allcause", "apci"); share_methods <- c("coda", "coda_clr")
# designs and smoothing from the deaths Y (cells x causes). Bi, gi: cohort
# basis and grid of the improvement split (all-cause fit of 14)
method_setup <- function(Y, d, grid, y0, Bi, gi, xs = index_xs) {
  ds <- index_design(d, grid, y0); co <- d$year - d$age; K <- ncol(Y); reml <- function(z) lapply(seq_len(K), function(j) reml_fit(Y[, j], d$pop, z))
  surf <- function(v) { Ba <- ns(d$age, df = if (v == "ap") 5 else 4); Bp <- if (v == "ap") ns(d$year, df = 7) else ns(co, df = 8); s <- svd(qr.resid(qr(ds$Xm), do.call(cbind, lapply(seq_len(ncol(Ba)), function(j) Ba[, j] * Bp)))); k <- s$d > 1e-6 * s$d[1]; z <- ds; z$X$S <- s$u[, k]; z$pen$S <- diag(sum(k)); z }
  z <- list(joint = ds, joint_ap = surf("ap"), age_cohort = surf("ac")); r <- list(joint = reml(ds)); r$joint_ap <- reml(z$joint_ap); r$age_cohort <- reml(z$age_cohort)
  con <- index_contrast(xs); L <- cbind(1, xs - 1955, (xs - 1955)^2); Q2 <- diag(length(xs)) - L %*% solve(crossprod(L), t(L))
  ag <- match(d$age, sort(unique(d$age))); yr <- match(d$year, sort(unique(d$year))); ctr <- function(v) v - ave(v, ag) - ave(v, yr) + mean(v); l <- con[match(co, xs)] / ave(co, co, FUN = length); l[is.na(l)] <- 0
  ra <- reml_fit(rowSums(Y), d$pop, ds); phi_a <- index_fit(rowSums(Y), d, ds, ra$sp, ra$b)$phi
  list(d = d, co = co, xs = xs, K = K, ds = ds, z = z, r = r, ra = ra, phi_a = phi_a, con = con, conq = as.vector(con %*% Q2), Dt = detrend_matrix(xs), ix = match(xs, grid), la = ctr(l), y0 = y0, Bi = Bi, gi = gi)
}
# contributions to a G from cohort deaths with (D1) and without (D0) the effect
log_mean_split <- function(D1, D0) { g <- log(rowSums(D1) / rowSums(D0)); (D1 - D0) / ifelse(abs(g) > 1e-12, (rowSums(D1) - rowSums(D0)) / g, rowSums(D1)) }
# s: method_setup(). start: result of an earlier call, as starting values.
# part: contributions (causes x split_methods); share: against the average
# cause, already times w (causes x share_methods); total: all but CoDA
all_methods <- function(Y, s, start = NULL, coda_tol = 1e-6) {
  d <- s$d; K <- s$K; ya <- rowSums(Y); con <- s$con; w <- index_weights(Y, s$co %in% 1946:1964); sums <- function(M) cohort_sums(M, s$co, s$xs)
  M <- lapply(seq_len(K), function(j) index_fit(Y[, j], d, s$ds, s$r$joint[[j]]$sp, if (is.null(start)) s$r$joint[[j]]$b else start$b[, j], light = TRUE)); ck <- sapply(M, curv, xs = s$xs); cc <- as.vector(con %*% ck)
  C <- s$Dt %*% ck; mu <- sapply(M, function(f) f$data$fitted); D <- sums(mu); part <- list(H = w * cc, G = as.vector(con %*% kappa_of(D, C)))
  S <- vapply(seq_len(K), function(j) { u <- d$age >= 30 & d$age < 60; m0 <- (mu[, j] / d$pop * exp(-ck[match(s$co, s$xs), j]))[u]; ok <- !is.na(m0); sum(tapply(m0[ok], d$age[u][ok], mean) * tapply(d$pop[u][ok], d$age[u][ok], sum)) }, 1)
  part$fixed_age <- as.vector(con %*% kappa_of(rep(1, length(s$xs)) %o% S * exp(C), C))
  fa <- index_fit(ya, d, s$ds, s$ra$sp, if (is.null(start)) s$ra$b else start$ba, light = TRUE); U <- s$Dt %*% s$ds$UC[s$ix, ]; B <- list(); conv <- all(vapply(M, `[[`, NA, "converged"), fa$converged)
  for (m in c("joint", "joint_ap", "age_cohort")) {
    r <- s$r[[m]]; f <- joint_fit(Y, d$pop, s$z[[m]], lapply(r, `[[`, "sp"), vapply(r, `[[`, 1, "phi"), s$phi_a, 1, if (is.null(start)) sapply(r, `[[`, "b") else start$B[[m]]); B[[m]] <- f$B; conv <- conv && f$conv; Dj <- sums(f$M)
    if (m != "age_cohort") part[[m]] <- as.vector(con %*% kappa_of(Dj, U %*% f$B[f$blk == "C", ]))
    else { Zc <- U[match(s$co, s$xs), ]; Zc[is.na(Zc)] <- 0; part[[m]] <- as.vector(con %*% log_mean_split(Dj, sums(f$M * exp(-cbind(Zc, s$z[[m]]$X$S) %*% f$B[f$blk %in% c("C", "S"), ])))) }
  }
  part$improvement <- as.vector(s$conq %*% improvement_split(Y, d, s$Bi, s$gi, s$xs, s$y0))
  e <- cc - sum(w * cc); Fc <- M; dd <- copy(d); it <- 0
  repeat { it <- it + 1; dd[, pop := ya / rowSums(sapply(Fc, function(f) f$data$fitted / f$data$pop))]; Fc <- lapply(seq_len(K), function(j) index_fit(Y[, j], dd, s$ds, s$r$joint[[j]]$sp, Fc[[j]]$coef, light = TRUE)); e1 <- as.vector(con %*% sapply(Fc, curv, xs = s$xs)); e1 <- e1 - sum(w * e1); gap <- max(abs(w * (e1 - e))); e <- e1; if (gap < coda_tol || it == 300) break }
  lr <- log(Y + .5); lr <- lr - as.vector(lr %*% w); b <- lm.wfit(s$ds$Xm, lr, ya)$coefficients; b[is.na(b)] <- 0; clr <- as.vector(con %*% s$ds$UC[s$ix, ] %*% b[s$ds$blk == "C", ])
  part <- do.call(cbind, part)[, split_methods]
  list(part = part, total = c(colSums(part), allcause = sum(con * curv(fa, s$xs)), apci = sum(s$la * log(pmax(ya, .5) / d$pop))), share = cbind(coda = w * e, coda_clr = w * clr), w = w, conv = conv, it = it, b = sapply(M, `[[`, "coef"), ba = fa$coef, B = B)
}

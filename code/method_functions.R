# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Every method of 35b as one function of the deaths, without standard errors
# (sourced by 35c and 35e, after refine_, joint_ and index_functions.R)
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
# ---- weights of H in the saved simulations (35d, 35f) ------------------------------------------
# 35c and 35e saved contributions, weight x effect, under the weights of cohorts 1946-1964.
# adds w_H, the weights of H, to the tables of truths and causes. with symmetric weights
# (h_sym, 00_setup.R) w_H comes from 47 (expected deaths of each situation), and the
# contributions of H, CoDA and the truth of H are taken again: effect = contribution / old
# weight. no other method uses the weights of H, so the rest stays as saved
sim_weights <- function(o, file = "output/tables/symmetric_weights.csv") {
  o <- lapply(o[c("truth", "total", "causes")], copy); own <- !"world" %in% names(o$truth); if (own) o <- lapply(o, function(z) z[, world := "additive"])
  if (!h_sym) { o$truth[, w_H := w]; o$causes[, w_H := w] } else {
    W <- fread(file)[, .(world, pop, scen, cause, w_H = w_new)]; by <- c("world", "pop", "scen"); u <- function(v, w) ifelse(w > 0, v / w, 0)
    o$truth <- W[o$truth, on = c(by, "cause")][, H := w_H * u(H, w)]; o$causes <- W[o$causes, on = c(by, "cause")]; stopifnot(!anyNA(o$truth$w_H), !anyNA(o$causes$w_H))
    o$causes[method == "H", part := w_H * u(part, w)]; o$causes[method %in% share_methods, part := { e <- u(part, w); w_H * (e - sum(w_H * e)) }, by = c(by, "sim", "method")]
    o$total[o$causes[method == "H", .(est = sum(part)), by = c(by, "sim", "method")], on = c(by, "sim", "method"), est := i.est]
  }
  if (own) o <- lapply(o, function(z) z[, world := NULL]); o
}
# ---- simulated deaths (35c, 35e); need fits, cs, icd10 -------------------------------------
# planted log effect by cell and cause; situations in the header of 35c
planted_effect <- function(d, grid, sc0) {
  co <- d$year - d$age
  flat <- function(v) { m <- lm(v ~ x, data.frame(v = v, x = grid), subset = grid %in% index_xs); (v - predict(m, data.frame(x = grid)))[match(co, grid)] }      # no line over 1915-1995
  b <- flat(exp(-(grid - 1956)^2 / 72)); Hc <- matrix(0, nrow(d), length(cs), dimnames = list(NULL, cs)); mix <- c(hiv = .6, overdose = .5, lung_cancer = .2, circulatory = -.1)
  if (sc0 == "shared") Hc[] <- .1 * b
  if (sc0 == "lung") Hc[, "lung_cancer"] <- .5 * b
  if (sc0 == "mixed") for (k in names(mix)) Hc[, k] <- mix[k] * b
  if (sc0 == "sharp") { b <- flat(1 * (grid %in% 1946:1964)); for (k in names(mix)) Hc[, k] <- mix[k] * b }
  if (sc0 == "ages") { for (k in c("hiv", "overdose", "other_external")) Hc[, k] <- .5 * b * (d$age < 50); Hc[, "lung_cancer"] <- .3 * b * (d$age >= 50) }
  if (sc0 == "buildup") { g <- pmin((d$age - 20) / 40, 1); Hc[, "lung_cancer"] <- .5 * b * g; Hc[, "liver"] <- .4 * b * g; Hc[, "circulatory"] <- .15 * b * g }
  Hc
}
# deaths of one situation: base without cohort effect, planted log effect Hc by
# cell and cause, and the linear drifts of the causes (for mixed_trend)
plant <- function(ct, sx, scen) {
  fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; y0 <- icd10[country == ct, y0]; sc0 <- sub("_icd", "", scen)
  base <- sapply(fk, function(f) f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)])); colnames(base) <- cs
  if (sc0 == "shock") for (k in c("overdose", "other_external")) base[, k] <- base[, k] * exp(.5 * plogis((d$year - 2000) / 2) * (d$age < 50))
  if (sc0 == "crisis") for (k in c("circulatory", "liver", "suicide", "other_external")) base[, k] <- base[, k] * exp(log(1.3) * exp(-(d$year - 1990)^2 / 32) * (d$age >= 40 & d$age < 65))
  if (scen != sc0) { ds <- index_design(d, grid, y0); for (j in seq_along(cs)) { r <- reml_fit(fk[[j]]$data$deaths, d$pop, ds); base[, j] <- base[, j] * exp(pmax(pmin(as.vector(ds$X$step %*% r$b[ds$blk == "step"]), 1.5), -1.5)) } }
  Hc <- planted_effect(d, grid, sc0)
  list(d = d, co = co, grid = grid, y0 = y0, base = base, Hc = Hc, M = base * exp(Hc), drift = { dr <- vapply(fk, function(f) f$coef[f$block == "d"], 1); ifelse(cs == "hiv" | abs(dr) > .2, 0, dr) })
}
# true contributions by cause, in the terms of each method. lines over cohorts
# are taken out by cause, as no method can see them; mixed_trend puts half of
# each drift back into the truth of G
truth_of <- function(p, trend = FALSE, xs = index_xs) {
  con <- index_contrast(xs); L <- cbind(1, xs - 1955, (xs - 1955)^2); conq <- as.vector(con %*% (diag(length(xs)) - L %*% solve(crossprod(L), t(L)))); D <- cohort_sums(p$M, p$co, xs); C <- detrend_matrix(xs) %*% log(D / cohort_sums(p$base, p$co, xs)); w <- index_weights(p$M, p$co %in% 1946:1964)
  if (trend) C <- C + .5 * (xs - 1955) %o% p$drift
  u <- p$d$age >= 30 & p$d$age < 60; S <- colSums(apply(p$base[u, ] / p$d$pop[u], 2, function(m) tapply(m, p$d$age[u], mean)) * as.vector(tapply(p$d$pop[u], p$d$age[u], sum))); k <- kappa_of(D, C)
  data.table(cause = cs, w = w, H = w * as.vector(con %*% C), G = as.vector(con %*% k), fixed_age = as.vector(con %*% kappa_of(rep(1, length(xs)) %o% S * exp(C), C)), improvement = as.vector(conq %*% k))
}

# ---- rival backgrounds: expected deaths (cells x causes) without a cohort term ----------
# Lee-Carter by Poisson likelihood; b drawn towards equal ages where deaths are few
lee_carter <- function(y, pop, age, year) {
  a <- factor(age); t <- factor(year); na <- nlevels(a); mt <- function(v) tapply(v, list(a, t), sum); Y <- mt(y) + .1; E <- mt(pop); al <- log(rowSums(Y) / rowSums(E)); b <- rep(1 / na, na); k <- na * log(colSums(Y) / colSums(E * exp(al))); cap <- function(v) pmax(pmin(v, 1), -1); dv <- Inf
  mu <- function() E * exp(al + b %o% k)
  for (it in 1:3000) {
    M <- mu(); al <- al + cap(rowSums(Y - M) / rowSums(M)); M <- mu(); k <- k + cap(colSums((Y - M) * b) / colSums(M * b^2)); al <- al + b * mean(k); k <- k - mean(k); M <- mu()
    b <- b + pmax(pmin((as.vector((Y - M) %*% k) - 400 * (b - 1 / na)) / (as.vector(M %*% k^2) + 400), .05), -.05); s <- sum(b); b <- b / s; k <- k * s; M <- mu(); d1 <- 2 * sum(Y * log(Y / M) - Y + M); if (abs(dv - d1) < 1e-7 * (abs(d1) + 1)) break; dv <- d1
  }
  list(mu = mu()[cbind(as.integer(a), as.integer(t))], it = it, dev = d1)
}
# all-cause deaths under three models without a cohort effect
total_model <- function(ya, d, type) {
  x <- list(a = factor(d$age), t = factor(d$year), s = d$year - 1999, co = factor(d$year - d$age)); f <- function(form) glm(form, family = quasipoisson(), offset = log(d$pop), data = x)$fitted.values
  if (type == "shares") return(f(ya ~ a + t)); if (type == "improve") return(f(ya ~ a + a:s + t))
  Ba <- ns(d$age, df = 5); Bp <- ns(d$year, df = 7); Q <- do.call(cbind, lapply(1:5, function(j) Ba[, j] * Bp)); s <- svd(qr.resid(qr(model.matrix(~ a + t + co, x)), Q)); x$Q <- s$u[, s$d > 1e-6 * s$d[1]]; f(ya ~ a + t + Q)
}
# cause shares: logit model, age + trend + smooth year; cell effects make the causes add up
share_model <- function(Y, d, grid) {
  z <- index_design(d, grid); z$X$C <- NULL; z$pen$C <- NULL; z$Xm <- unname(do.call(cbind, z$X)); z$blk <- rep(names(z$X), vapply(z$X, ncol, 1)); r <- lapply(seq_len(ncol(Y)), function(j) reml_fit(Y[, j], d$pop, z)); F <- lapply(seq_len(ncol(Y)), function(j) index_fit(Y[, j], d, z, r[[j]]$sp, r[[j]]$b, light = TRUE)); dd <- copy(d); ya <- rowSums(Y); s <- 0
  rate <- function() sapply(F, function(f) f$data$fitted / f$data$pop)
  for (it in 1:300) { R <- rate(); s1 <- R / rowSums(R); if (max(abs(s1 - s)) < 1e-6) break; s <- s1; dd[, pop := ya / rowSums(R)]; F <- lapply(seq_len(ncol(Y)), function(j) index_fit(Y[, j], dd, z, r[[j]]$sp, F[[j]]$coef, light = TRUE)) }
  s1
}
background <- function(ct, sx, world) {
  fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; Y <- sapply(fk, function(f) f$data$deaths); grid <- fk[[1]]$spec$cohort_grid
  base <- if (world == "leecarter") sapply(seq_along(cs), function(j) lee_carter(Y[, j], d$pop, d$age, d$year)$mu) else total_model(rowSums(Y), d, world) * share_model(Y, d, grid); colnames(base) <- cs
  list(d = d, co = d$year - d$age, grid = grid, y0 = icd10[country == ct, y0], base = base, Y = Y)
}
with_effect <- function(p, scen) { p$Hc <- if (scen == "none") 0 * p$base else planted_effect(p$d, p$grid, scen); p$M <- p$base * exp(p$Hc); p }

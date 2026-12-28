# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35g. How far do the false alarms of 35f matter for the real data?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# added AFTER seeing the scores of 35f (2026-12-25), so not part of the rules fixed
# in 35e: supporting evidence only. 16 causes
#
# copy    the 6 populations of 35e, expected deaths without noise. H, and H without
#         its quadratic trend over cohorts (H_quad), on: the real deaths; the four
#         rival backgrounds; deaths with a planted effect; and Lee-Carter fitted to
#         those. if Lee-Carter keeps part of an effect that we planted, its true
#         value of 0 in 35e is not safe
#         why H_quad: a trend that differs by age, a x t, is a quadratic of cohort
#         plus terms of age and of period, as t = c + a. so that part of H cannot
#         be told from risks that change at different speeds by age
# fit     24 populations, by cause: additive APC model against Lee-Carter. deviance
#         / dispersion + 2 x parameters, the smaller dispersion of the two for both.
#         a free effect per year and the ICD-10 step in both; Lee-Carter without
#         penalty (Gauss-Newton), its best chance
# refit   Lee-Carter of 35e had not converged for a few causes (deviance over 5%
#         above that of Gauss-Newton). does H on that background change?
# run     Rscript code/35g_neutral_checks.R <mode> [workers, 2] [trial]
#         env H_WEIGHTS=symmetric (copy): weights of the main version since 2026-12-26, suffix "_sym"
# output  output/tables/methods_neutral_copy.csv, methods_neutral_fit.csv; refit prints
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); options(width = 200)
args <- commandArgs(TRUE); mode <- args[1]; stopifnot(mode %in% c("copy", "fit", "refit")); nw <- if (length(args) > 1) as.integer(args[2]) else 2L; few <- length(args) > 2
cs <- setdiff(who_causes, "covid"); icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
pops6 <- data.table(country = c("usa", "usa", "spain", "spain", "hungary", "netherlands"), sex = c("m", "f", "m", "f", "m", "f")); pops24 <- CJ(country = who_index_ctrys, sex = c("m", "f"), sorted = FALSE); if (few) { pops6 <- pops6[1]; pops24 <- pops24[1] }
load_functions <- function() for (f in c("joint", "index", "method")) source(paste0("code/", f, "_functions.R"))
dev <- function(y, m) 2 * sum(ifelse(y > 0, y * log(y / m), 0) - y + m)
# Lee-Carter by Gauss-Newton: all parameters at once, from age + year. S: columns of the ICD-10 step or NULL
lee_carter_gn <- function(y, pop, age, year, S = NULL) {
  A <- model.matrix(~ 0 + factor(age)); Tt <- model.matrix(~ 0 + factor(year)); na <- ncol(A); nt <- ncol(Tt); sp <- function(m) Matrix::Matrix(m, sparse = TRUE); As <- sp(A); Ts <- sp(Tt); Ss <- if (is.null(S)) NULL else sp(S)
  g <- suppressWarnings(glm.fit(cbind(A, Tt[, -1], S), y, family = quasipoisson(), offset = log(pop)))$coefficients; g[is.na(g)] <- 0; a <- g[1:na]; k <- c(0, g[na + seq_len(nt - 1)]); a <- a + mean(k); k <- k - mean(k); b <- rep(1, na); s <- if (is.null(S)) NULL else g[-seq_len(na + nt - 1)]
  eta <- function(a, b, k, s) as.vector(A %*% a) + as.vector(A %*% b) * as.vector(Tt %*% k) + (if (is.null(S)) 0 else as.vector(S %*% s)) + log(pop); d0 <- dev(y, exp(eta(a, b, k, s))); lam <- 1e-3
  for (it in 1:200) {
    m <- exp(eta(a, b, k, s)); X <- cbind(As, As * as.vector(Tt %*% k), Ts * as.vector(A %*% b), Ss); H <- as.matrix(Matrix::crossprod(X * sqrt(m))); gr <- as.vector(Matrix::crossprod(X, y - m)); ok <- FALSE; D <- diag(H)
    for (h in 1:12) { st <- tryCatch(as.vector(solve(H + diag(lam * D + 1e-6 * mean(D)), gr)), error = function(e) NULL)
      if (!is.null(st)) { a1 <- a + st[1:na]; b1 <- b + st[na + 1:na]; k1 <- k + st[2 * na + 1:nt]; s1 <- if (is.null(S)) NULL else s + st[-seq_len(2 * na + nt)]; et <- eta(a1, b1, k1, s1); d1 <- if (max(abs(et)) < 50) dev(y, exp(et)) else Inf; if (is.finite(d1) && d1 <= d0) { ok <- TRUE; break } }; lam <- lam * 10 }
    if (!ok) break; a <- a1; b <- b1; k <- k1; s <- s1; a <- a + b * mean(k); k <- k - mean(k); q <- mean(b); if (abs(q) > .05) { b <- b / q; k <- k * q }; lam <- max(lam / 10, 1e-8); if (d0 - d1 < 1e-6 * (d0 + 1)) { d0 <- d1; break }; d0 <- d1
  }
  list(mu = exp(eta(a, b, k, s)), dev = d0)
}
ex <- c("cs", "icd10", "load_functions", "dev", "lee_carter_gn"); t0 <- Sys.time(); rd <- function(x, k = 1) x[, lapply(.SD, function(v) if (is.numeric(v)) round(v, k) else v)]

if (mode == "copy") {
  one <- function(ct, sx) {
    load_functions(); xs <- index_xs; con <- index_contrast(xs); L <- cbind(1, xs - 1955, (xs - 1955)^2); conq <- as.vector(con %*% (diag(length(xs)) - L %*% solve(crossprod(L), t(L)))); fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; grid <- fk[[1]]$spec$cohort_grid; ds <- index_design(d, grid, icd10[country == ct, y0])
    h <- function(Y) { w <- h_weights(Y, d$year - d$age); C <- sapply(seq_along(cs), function(j) { r <- reml_fit(Y[, j], d$pop, ds); curv(index_fit(Y[, j], d, ds, r$sp, r$b, light = TRUE)) }); 100 * c(H = sum(w * (con %*% C)), H_quad = sum(w * (conq %*% C))) }
    lc <- function(Y) sapply(seq_along(cs), function(j) lee_carter(Y[, j], d$pop, d$age, d$year)$mu); Y <- sapply(fk, function(f) f$data$deaths); s <- share_model(Y, d, grid); r <- list(); add <- function(group, n, truth, Y) { v <- h(Y); r[[length(r) + 1]] <<- data.table(country = ct, sex = sx, group = group, deaths = n, truth = truth, H = v[["H"]], H_quad = v[["H_quad"]]) }
    add("real", "real", NA, Y); add("background", "leecarter", 0, lc(Y)); for (v in c("inter", "improve", "shares")) add("background", v, 0, total_model(rowSums(Y), d, v) * s)
    for (e in c("none", "shared", "mixed", "buildup")) { p <- plant(ct, sx, e); tt <- truth_of(p); t <- 100 * sum(ifelse(tt$w > 0, tt$H / tt$w, 0) * h_weights(p$M, p$co)); add("planted", e, t, p$M); add("Lee-Carter of planted", e, t, lc(p$M)) }
    M <- sapply(fk, function(f) f$data$fitted); add("model of real", "model of real", NA, M); add("Lee-Carter of model of real", "model of real", NA, lc(M)); rbindlist(r)
  }
  z <- rbindlist(par_pops(pops6, one, nw = nw, export = ex)); if (!few) fwrite(z, paste0("output/tables/methods_neutral_copy", h_sfx, ".csv"))
  for (v in c("H", "H_quad")) { say(v); print(rd(dcast(z, factor(paste(group, deaths, sep = ": "), unique(paste(group, deaths, sep = ": "))) ~ paste(country, sex), value.var = v))) }
}
if (mode == "fit") {
  one <- function(ct, sx) {
    load_functions(); fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; z <- index_design(d, fk[[1]]$spec$cohort_grid, icd10[country == ct, y0]); S <- as.matrix(z$X$step)
    Tm <- model.matrix(~ factor(d$year))[, -1]; z$X$d <- NULL; z$X$P <- NULL; z$pen$P <- NULL; z$X$T <- Tm[, -ncol(Tm)]; z$Xm <- unname(do.call(cbind, z$X)); z$blk <- rep(names(z$X), vapply(z$X, ncol, 1)); p <- 2 * uniqueN(d$age) + uniqueN(d$year) - 2 + qr(S)$rank          # the last year is in the cohort curve
    rbindlist(lapply(seq_along(cs), function(j) { y <- fk[[j]]$data$deaths; if (sum(y) < 500) return(NULL); r <- reml_fit(y, d$pop, z); b <- index_fit(y, d, z, r$sp, r$b); l <- lee_carter_gn(y, d$pop, d$age, d$year, S); phi <- max(1, min(b$phi, sum((y - l$mu)^2 / l$mu) / (nrow(d) - p)))
      data.table(country = ct, sex = sx, cause = cs[j], deaths = sum(y), additive = dev(y, b$data$fitted) / phi + 2 * b$edf, lee_carter = l$dev / phi + 2 * p) }))
  }
  z <- rbindlist(par_pops(pops24, one, nw = nw, export = ex)); if (!few) fwrite(z, "output/tables/methods_neutral_fit.csv")
  q <- z[, .(additive = sum(additive), lee_carter = sum(lee_carter)), by = .(country, sex)]; print(rd(q, 0)); say("additive closer in", q[, sum(additive < lee_carter)], "of", nrow(q), "populations"); print(z[, .(additive_closer = sum(additive < lee_carter), n = .N), by = cause])
}
if (mode == "refit") {
  one <- function(ct, sx) {
    load_functions(); con <- index_contrast(index_xs); p <- background(ct, sx, "leecarter"); d <- p$d; ds <- index_design(d, p$grid, p$y0); b <- p$co %in% 1946:1964; N <- p$base; ks <- integer()
    for (j in which(colSums(p$Y) >= 500)) { l <- lee_carter_gn(p$Y[, j], d$pop, d$age, d$year); if (dev(p$Y[, j], p$base[, j]) > 1.05 * l$dev) { N[, j] <- l$mu; ks <- c(ks, j) } }; if (!length(ks)) return(NULL)
    part <- function(M, j) { r <- reml_fit(M[, j], d$pop, ds); 100 * index_weights(M, b)[j] * as.vector(con %*% curv(index_fit(M[, j], d, ds, r$sp, r$b, light = TRUE))) }; data.table(country = ct, sex = sx, cause = cs[ks], old = sapply(ks, part, M = p$base), new = sapply(ks, part, M = N))
  }
  z <- rbindlist(par_pops(pops6, one, nw = nw, export = ex)); print(rd(z, 3)); print(z[, .(change_in_H = round(sum(new - old), 2)), by = .(country, sex)])
}
say("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35h. How much of H is left if risks may change at different speeds by age?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35f: on deaths without a cohort effect whose risks change at different speeds
# by age, H reports a penalty that is not there. here the cause models get terms
# for exactly that, next to the cohort term, and the data decide between them
#
# models, each cause on its own, 16 causes
#   current  A(a) + d t + P(t) + C(c) + ICD-10 step, as 33
#   trend    + v(a) t             an own trend for each age group
#   full     + v(a) t + u(a) P(t) and an own response to the period curve.
#                                 contains Lee-Carter (P updated until stable)
#   v, u: deviations from the mean over ages, ridge penalty. all smoothing by REML
#   causes with fewer than 500 deaths keep the current model
# quantity Hq: H WITHOUT ITS QUADRATIC TREND over cohorts 1915-1995. a trend that is
#   linear in age, a x t = (a2 + t2 - c2) / 2, is a quadratic of cohort, so that part
#   of H can never be told from trends by age. Hq can, given the model
#
# RULES, written before the first run (2026-12-25)
# test    deaths with a known answer: 6 populations of 35e x 5 backgrounds (our own
#         model; the four rivals of 35e) x 3 effects (none, shared, buildup), noise as
#         35e, smoothing chosen again in every data set. error = Hq - planted Hq
# choice  of trend and full, the one with the smaller RMSE over all these data sets
#         is the flexible model. real data play no part in the choice
# real    24 populations, Hq under the flexible model with 95% interval (errors of 24)
#         a penalty HOLDS if the interval is above zero AND Hq is at least half of
#         Hq under the current model. it is WEAKER if only the first is true
#         what is left = sum of Hq flexible / sum of Hq current, over the
#         populations with a penalty in every version of H in 33 (16 causes)
#         to be read next to how much of a planted effect the model recovers,
#         as extra terms also take away part of a real effect
# run     Rscript code/35h_age_speed.R check | test [workers, 2] [sims, 4] | real [workers]
#         env H_WEIGHTS=symmetric: weights of the main version since 2026-12-26, suffix "_sym" (00_setup.R)
# output  output/tables/age_speed_{test,real,causes}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); options(width = 200)
args <- commandArgs(TRUE); mode <- args[1]; stopifnot(mode %in% c("check", "test", "real")); nw <- if (length(args) > 1) as.integer(args[2]) else 2L; nsim <- if (length(args) > 2) as.integer(args[3]) else 4L; few <- length(args) > 3
cs <- setdiff(who_causes, "covid"); icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; models <- c("current", "trend", "full")
pops6 <- data.table(country = c("usa", "usa", "spain", "spain", "hungary", "netherlands"), sex = c("m", "f", "m", "f", "m", "f")); pops24 <- CJ(country = who_index_ctrys, sex = c("m", "f"), sorted = FALSE)
load_functions <- function() for (f in c("joint", "index", "method")) source(paste0("code/", f, "_functions.R"))
rd <- function(x, k = 1) x[, lapply(.SD, function(v) if (is.numeric(v)) round(v, k) else v)]

# penalised fit and REML smoothing together: Newton steps for the coefficients,
# Fellner-Schall updates for the smoothing (Wood & Fasiolo 2017). one penalty per block
fs_fit <- function(y, pop, ds, b = NULL, lam = NULL, tol = 1e-3) {
  X <- ds$Xm; p <- ncol(X); nm <- names(ds$pen); ix <- lapply(setNames(nm = nm), function(n) which(ds$blk == n)); rk <- vapply(ds$pen, function(S) { e <- eigen(S, TRUE, TRUE)$values; sum(e > 1e-9 * e[1]) }, 1)
  if (is.null(b)) { b <- numeric(p); b[ds$blk == "A"] <- log((colSums(y * ds$X$A) + .1) / colSums(pop * ds$X$A)) }; l <- setNames(rep(1, length(nm)), nm) * vapply(ix, function(i) mean(colSums(max(sum(y) / length(y), 1) * X[, i, drop = FALSE]^2)), 1); if (!is.null(lam)) l[names(lam)] <- lam
  bound <- l * 1e8; pdev <- function(b, eta, l) -2 * sum(ifelse(y > 0, y * eta, 0) - pop * exp(eta)) + sum(vapply(nm, function(n) l[[n]] * sum(b[ix[[n]]] * (ds$pen[[n]] %*% b[ix[[n]]])), 1)); eta <- pmin(as.vector(X %*% b), 5); ed0 <- 0; conv <- FALSE
  for (it in 1:400) {
    P <- matrix(0, p, p); for (n in nm) P[ix[[n]], ix[[n]]] <- l[[n]] * ds$pen[[n]]; f0 <- pdev(b, eta, l)
    mu <- pop * exp(eta); H <- crossprod(X * sqrt(mu)); M <- H + P; V <- chol2inv(chol(M + diag(1e-8 * diag(M) + 1e-10, p))); st <- as.vector(V %*% (crossprod(X, y - mu) - P %*% b)); a <- 1
    repeat { b1 <- b + a * st; e1 <- pmin(as.vector(X %*% b1), 5); f1 <- pdev(b1, e1, l); if (is.finite(f1) && f1 <= f0 + 1e-8 * abs(f0)) break; a <- a / 2; if (a < 1e-6) { b1 <- b; e1 <- eta; f1 <- f0; break } }
    b <- b1; eta <- e1; still <- abs(f0 - f1) < 1e-6 * (abs(f0) + 1); mu <- pop * exp(eta); phi <- max(1e-6, sum((y - mu)^2 / mu) / (length(y) - sum(V * H))); ed <- vapply(nm, function(n) rk[[n]] - l[[n]] * sum(V[ix[[n]], ix[[n]]] * ds$pen[[n]]), 1)
    q <- vapply(nm, function(n) sum(b[ix[[n]]] * (ds$pen[[n]] %*% b[ix[[n]]])), 1); l <- pmin(phi * pmax(ed, 1e-8) / pmax(q, 1e-300), bound); if (still && max(abs(ed - ed0)) < tol) { conv <- TRUE; break }; ed0 <- ed
  }
  list(b = b, sp = l, phi = phi, edf = ed, conv = conv, it = it)
}
# design of index_design() with the extra blocks. pt: period curve by cell, for u(a) P(t)
flex_design <- function(ds, d, trend = FALSE, pt = NULL) {
  ag <- match(d$age, sort(unique(d$age))); K <- contr.helmert(max(ag)); K <- (K / rep(sqrt(colSums(K^2)), each = nrow(K)))[ag, ]; add <- function(n, v) { v <- v / sd(v); ds$X[[n]] <<- K * v; ds$pen[[n]] <<- diag(ncol(K)) }
  if (trend) add("V", d$year - mean(range(d$year))); if (!is.null(pt)) add("U", pt); ds$Xm <- unname(do.call(cbind, ds$X)); ds$blk <- rep(names(ds$X), vapply(ds$X, ncol, 1)); ds
}
# one cause under the three models. each: design, coefficients, smoothing
three_fits <- function(y, d, ds) {
  a <- fs_fit(y, d$pop, ds); o <- list(current = list(ds = ds, r = a)); if (sum(y) < 500) return(setNames(o[c(1, 1, 1)], models))
  put <- function(r, from, to) { b <- numeric(ncol(to$Xm)); for (n in intersect(names(from$X), names(to$X))) b[to$blk == n] <- r$b[from$blk == n]; b }; dt <- flex_design(ds, d, TRUE); t <- fs_fit(y, d$pop, dt, put(a, ds, dt), a$sp); o$trend <- list(ds = dt, r = t)
  pc <- function(r, z) as.vector(z$X$P %*% r$b[z$blk == "P"]); u <- pc(t, dt); r <- t; z <- dt; ok <- FALSE
  for (it in 1:15) { if (sd(u) < 1e-4) { ok <- TRUE; break }; z1 <- flex_design(ds, d, TRUE, u); r <- fs_fit(y, d$pop, z1, put(r, z, z1), r$sp, tol = .02); z <- z1; v <- pc(r, z); if (sd(v) < 1e-4 || abs(cor(u, v)) > .9995) { ok <- TRUE; break }; u <- v }
  if (sd(u) >= 1e-4) r <- fs_fit(y, d$pop, z, r$b, r$sp); r$conv <- r$conv && ok; o$full <- list(ds = z, r = r); o
}
# rows of the contrast without a quadratic, and with it
contrasts <- function(xs) { con <- index_contrast(xs); L <- cbind(1, xs - 1955, (xs - 1955)^2); rbind(Hq = as.vector(con %*% (diag(length(xs)) - L %*% solve(crossprod(L), t(L)))), H = con) }
est_of <- function(F, w, A, xs) sapply(models, function(m) rowSums(sapply(seq_along(F), function(j) { q <- F[[j]][[m]]; w[j] * as.vector(A %*% (q$ds$UC[match(xs, q$ds$grid), ] %*% q$r$b[q$ds$blk == "C"])) })))     # Hq, H x models
ex <- c("cs", "icd10", "models", "nsim", "load_functions", "fs_fit", "flex_design", "three_fits", "contrasts", "est_of"); t0 <- Sys.time()

# ---- check: the fast fit against the fits of 33 (mgcv REML) -------------------------------
if (mode == "check") {
  one <- function(ct, sx) {
    load_functions(); xs <- index_xs; A <- contrasts(xs); fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; ds <- index_design(d, fk[[1]]$spec$cohort_grid, icd10[country == ct, y0]); Y <- sapply(fk, function(f) f$data$deaths); w <- h_weights(Y, d$year - d$age); cv <- function(b) as.vector(A %*% (ds$UC[match(xs, ds$grid), ] %*% b[ds$blk == "C"]))
    rbindlist(lapply(seq_along(cs), function(j) { s1 <- system.time(r <- reml_fit(Y[, j], d$pop, ds))[[3]]; g <- index_fit(Y[, j], d, ds, r$sp, r$b, light = TRUE); s2 <- system.time(q <- fs_fit(Y[, j], d$pop, ds))[[3]]; data.table(country = ct, sex = sx, cause = cs[j], sec_mgcv = s1, sec_fast = s2, conv = q$conv, it = q$it, Hq_mgcv = 100 * w[j] * cv(g$coef)[1], Hq_fast = 100 * w[j] * cv(q$b)[1], H_mgcv = 100 * w[j] * cv(g$coef)[2], H_fast = 100 * w[j] * cv(q$b)[2], edf_mgcv = r$edf[["C"]], edf_fast = q$edf[["C"]]) }))
  }
  z <- rbindlist(par_pops(pops6[c(1, 5)], one, nw = nw, export = ex)); print(rd(z, 2)); print(rd(z[, .(Hq_mgcv = sum(Hq_mgcv), Hq_fast = sum(Hq_fast), H_mgcv = sum(H_mgcv), H_fast = sum(H_fast), sec_mgcv = sum(sec_mgcv), sec_fast = sum(sec_fast)), by = .(country, sex)], 2))
}

# ---- test: deaths with a known answer ------------------------------------------------------------
if (mode == "test") {
  one <- function(ct, job) {
    load_functions(); sx <- sub("_.*", "", job); world <- sub("^._", "", job); set.seed(3580 + match(paste(ct, job), paste(jobs$country, jobs$sex))); xs <- index_xs; A <- contrasts(xs); fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; grid <- fk[[1]]$spec$cohort_grid; ds <- index_design(d, grid, icd10[country == ct, y0]); co <- d$year - d$age; b <- co %in% 1946:1964
    base <- if (world == "own") plant(ct, sx, "none")$base else background(ct, sx, world)$base; W <- joint_cohort_vcov(fits, ct, sx, cs)$W
    rbindlist(lapply(c("none", "shared", "buildup"), function(s) {
      M <- base * exp(if (s == "none") 0 * base else planted_effect(d, grid, s)); C <- detrend_matrix(xs) %*% log(cohort_sums(M, co, xs) / cohort_sums(base, co, xs)); tr <- 100 * rowSums(A %*% C %*% diag(h_weights(M, co))); E <- draw_errors(W, d$year, d$age, nsim)
      rbindlist(lapply(seq_len(nsim), function(i) { Y <- pmax(round(M + sqrt(M) * E[, , i]), 0); F <- lapply(seq_along(cs), function(j) three_fits(Y[, j], d, ds)); e <- 100 * est_of(F, h_weights(Y, co), A, xs)
        data.table(country = ct, sex = sx, world = world, effect = s, sim = i, model = models, Hq = e[1, ], H = e[2, ], truth_Hq = tr[1], truth_H = tr[2], bad = vapply(models, function(m) sum(!vapply(F, function(f) f[[m]]$r$conv, TRUE)), 1)) }))
    }))
  }
  jobs <- pops6[, .(world = c("own", "leecarter", "inter", "improve", "shares")), by = .(country, sex)][, .(country, sex = paste(sex, world, sep = "_"))]; if (few) jobs <- jobs[c(21, 30)]
  z <- rbindlist(par_pops(jobs, one, nw = nw, export = c(ex, "jobs"))); if (!few) fwrite(z, paste0("output/tables/age_speed_test", h_sfx, ".csv")); say("data sets", nrow(z) / 3, "| fits not converged by model:", paste(z[, sum(bad), by = model]$V1, collapse = ", "))
  q <- z[, .(truth = mean(truth_Hq), est = mean(Hq), rmse = sqrt(mean((Hq - truth_Hq)^2))), by = .(world, effect, model)]; for (v in c("est", "rmse")) { say("Hq:", v); print(rd(dcast(q, world + effect + truth ~ factor(model, models), value.var = v))) }
  say("all data sets"); print(rd(z[, .(rmse_Hq = sqrt(mean((Hq - truth_Hq)^2)), false_mean = mean(Hq[effect == "none"]), false_rmse = sqrt(mean(Hq[effect == "none"]^2)), rmse_H = sqrt(mean((H - truth_H)^2))), by = model], 2))
}

# ---- real data ---------------------------------------------------------------------------------------
if (mode == "real") {
  one <- function(ct, sx) {
    load_functions(); xs <- index_xs; A <- contrasts(xs); fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; ds <- index_design(d, fk[[1]]$spec$cohort_grid, icd10[country == ct, y0]); Y <- sapply(fk, function(f) f$data$deaths); w <- h_weights(Y, d$year - d$age); key <- paste(ct, sx, cs, sep = "|"); F <- lapply(seq_along(cs), function(j) three_fits(Y[, j], d, ds))
    o <- lapply(models, function(m) { G <- setNames(lapply(seq_along(cs), function(j) index_fit(Y[, j], d, F[[j]][[m]]$ds, F[[j]][[m]]$r$sp, F[[j]][[m]]$r$b)), key); v <- index_est(G, w, A, joint_cohort_vcov(G, ct, sx, cs)); aic <- vapply(G, function(g) { y <- g$data$deaths; mu <- g$data$fitted; 2 * sum(ifelse(y > 0, y * log(y / mu), 0) - y + mu) }, 1)
      list(tot = data.table(country = ct, sex = sx, model = m, what = c("Hq", "H"), est = 100 * v$total, se = 100 * v$se, bad = sum(!vapply(F, function(f) f[[m]]$r$conv, TRUE), !vapply(G, `[[`, TRUE, "converged"))),
           cau = data.table(country = ct, sex = sx, model = m, cause = cs, deaths = colSums(Y), w = w, Hq = 100 * v$part[1, ], Hq_se = 100 * v$part_se[1, ], H = 100 * v$part[2, ], deviance = aic, edf = vapply(G, `[[`, 1, "edf"), phi = vapply(G, `[[`, 1, "phi"))) }); list(tot = rbindlist(lapply(o, `[[`, "tot")), cau = rbindlist(lapply(o, `[[`, "cau")))
  }
  if (few) pops24 <- pops24[country == "hungary"]; out <- par_pops(pops24, one, nw = nw, export = ex); z <- rbindlist(lapply(out, `[[`, "tot")); u <- rbindlist(lapply(out, `[[`, "cau")); if (!few) { fwrite(z, paste0("output/tables/age_speed_real", h_sfx, ".csv")); fwrite(u, paste0("output/tables/age_speed_causes", h_sfx, ".csv")) }; say("fits not converged:", z[what == "H", sum(bad)])
  print(dcast(z[, .(country, sex, k = factor(paste(what, model), as.vector(outer(c("Hq", "H"), models, paste))), l = sprintf("%.1f (%.1f)", est, se))], country + sex ~ k, value.var = "l")); print(rd(dcast(u[, .(v = mean(Hq)), by = .(cause, model)], cause ~ factor(model, models), value.var = "v"), 2))
}
say("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))

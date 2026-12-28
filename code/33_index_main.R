# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 33. MAIN MEASURE: H, the fixed-weight cohort index, with the ICD-10 step
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# definitions in index_functions.R. main version: penalised cause models with
# even knots, a step at the change to ICD-10, weights = deaths of cohorts
# 1946-1964 by cause, contrast 1946-1964 against 1925-1943 and 1967-1985
# real  one change at a time from the main version: no step; weights of all
#       deaths, or of ages 30-59; nearer neighbours (1930-1943, 1967-1980);
#       knots of 14 (with step). also G on the main fits, by where the cause
#       drifts go (31), and the all-cause model with the same design
# sim   four populations; cause cohort curvatures removed, then a bump at 1956:
#         null, shared, single, mixed, agevar, ageper  as in 28 and 29
#         null_icd, shared_icd  plus coding jumps of the size estimated in the
#         real data at the change to ICD-10
#       50 data sets each, errors of 24. smoothing by REML on the first data set
#       of a job, then fixed. truth: cause by cause the log ratio of a cohort's
#       deaths with and without the effect, weights as in H
#       coverage: error structure re-estimated in every data set
#       one seed per job, so the results do not depend on the number of workers
# run     Rscript code/33_index_main.R real [workers] [countries]
#         countries, e.g. japan,hungary: only those are run, the other rows of the
#         tables are kept; Holm p-values are always over all rows
#         Rscript code/33_index_main.R sim  [workers]      (after 14)
# output  output/tables/refine_H_{main,causes,curves,G,G_causes}.csv, refine_H_sim.csv
#         env WHO_CAUSES=fine (00_setup.R; after 37): finer causes, all countries but Colombia,
#         suffix "_fine". causes with no deaths in a sex (prostate...) are left out
#         env WHO_CAUSES=mech (after 43): the same with three more causes split, suffix "_mech"
#         env H_WEIGHTS=symmetric: the main version since 2026-12-26, suffix "_sym" after that of the causes (00_setup.R)
#         data_inter/H_cov{,_fine,_mech}.rds: covariance of the contributions between causes and
#         detrended cohort curve of each cause (main version), to group causes with their se (44)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R")
args <- commandArgs(TRUE); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 7L; stopifnot(mode %in% c("real", "sim")); options(width = 230)
cs <- setdiff(who_causes, "covid"); nsim <- 50; out_csv <- function(n) paste0("output/tables/refine_H_", n, who_cause_sfx, h_sfx, ".csv")
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
# knots of 14, unpenalised, with the step
old_fit <- function(y, d, y0, spec, eta0 = NULL) {
  X <- apc_matrix(d$age, d$year, spec); blk <- c(attr(X, "block"), rep("step", 3)); ba <- attr(X, "bases"); X <- cbind(unclass(X), step_cols(d$age, d$year, y0)); attributes(X) <- list(dim = dim(X))
  f <- suppressWarnings(glm.fit(X, y, offset = log(d$pop), family = poisson(), etastart = eta0, control = glm.control(maxit = 200))); b <- f$coefficients; b[is.na(b)] <- 0; k <- f$rank; pv <- f$qr$pivot[seq_len(k)]; mu <- f$fitted.values
  phi <- max(1, sum((y - mu)^2 / mu) / (length(y) - k)); V <- matrix(0, ncol(X), ncol(X)); V[pv, pv] <- phi * chol2inv(qr.R(f$qr)[seq_len(k), seq_len(k)])
  list(coef = b, block = blk, bases = ba, spec = spec, converged = f$converged, X = X, phi = phi, vcov = V, data = data.table(age = d$age, year = d$year, deaths = y, pop = d$pop, fitted = mu))
}

if (mode == "real") {
  one_pop <- function(ct, sx) {
    source("code/joint_functions.R"); source("code/index_functions.R"); xs <- index_xs; cs <- Filter(function(k) is_live(fits[[paste(ct, sx, k, sep = "|")]]), cs); key <- paste(ct, sx, cs, sep = "|"); fk <- fits[key]; d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; y0 <- icd10[country == ct, y0]
    Y <- sapply(fk, function(f) f$data$deaths); con <- index_contrast(xs); near <- index_contrast(xs, 1930:1943, 1946:1964, 1967:1980)
    fit_all <- function(y0) { ds <- index_design(d, grid, y0); lapply(seq_along(cs), function(j) { r <- reml_fit(Y[, j], d$pop, ds); index_fit(Y[, j], d, ds, r$sp, r$b) }) }
    M <- setNames(fit_all(y0), key); N <- setNames(fit_all(NULL), key); O <- setNames(lapply(seq_along(cs), function(j) old_fit(Y[, j], d, y0, fk[[j]]$spec, log(pmax(fk[[j]]$data$fitted, 1e-8)))), key)
    V <- lapply(list(M = M, N = N, O = O), joint_cohort_vcov, ctry = ct, sx = sx, cs = cs)
    w <- list(boom = h_weights(Y, co), all = index_weights(Y, rep(TRUE, nrow(d))), a30_59 = index_weights(Y, d$age >= 30 & d$age < 60))
    v <- list(main = index_est(M, w$boom, con, V$M), no_step = index_est(N, w$boom, con, V$N), w_all = index_est(M, w$all, con, V$M), w_30_59 = index_est(M, w$a30_59, con, V$M), near = index_est(M, h_weights(Y, co, list(lo = 1930:1943, mid = 1946:1964, hi = 1967:1980)), near, V$M), old_knots = index_est(O, w$boom, con, V$O))
    A <- detrend_matrix(xs); cu <- index_est(M, w$boom, A, V$M); id <- function(x) cbind(country = ct, sex = sx, x)
    # lines do not matter: add one to every cause and nothing changes
    L <- sapply(M, curv) + outer(xs - 1955, sapply(M, function(f) f$coef[f$block == "d"])) + rep(seq_along(cs), each = length(xs)); stopifnot(abs(sum(con * (L %*% w$boom)) - v$main$total) < 1e-8)
    # G on the same fits; drift of cause k moved to cohorts by a factor f (0 to 1)
    D <- cohort_sums(sapply(M, function(f) f$data$fitted), co, xs); C <- sapply(M, function(f) { z <- curv(f); as.vector(detrend_matrix(xs) %*% z) }); dr <- sapply(M, function(f) f$coef[f$block == "d"]); hold <- cs == "hiv" | abs(dr) > .2; dr[hold] <- 0
    ds <- index_design(d, grid, y0); ra <- reml_fit(rowSums(Y), d$pop, ds); fa <- index_fit(rowSums(Y), d, ds, ra$sp, ra$b); da <- fa$coef[fa$block == "d"]
    g <- function(sl) sum(con * rowSums(kappa_of(D, C + outer(xs - 1955, sl)))); dev <- ifelse(hold, 0, dr - da)
    best <- function(sg) max(vapply(c(0, 1), function(st) { f <- rep(st, length(cs)); v <- sg * g(f * dev); repeat { u <- vapply(seq_along(cs), function(j) { h <- f; h[j] <- 1 - h[j]; sg * g(h * dev) }, 1); if (max(u) <= v + 1e-10) break; j <- which.max(u); f[j] <- 1 - f[j]; v <- u[j] }; v }, 1)) * sg
    gk <- function(sl) colSums(con * kappa_of(D, C + outer(xs - 1955, sl)))
    Lk <- sapply(seq_along(cs), function(j) { l <- numeric(ncol(v$main$L)); i <- which(V$M$idx == j); l[i] <- v$main$L[1, i]; l }); K <- t(Lk) %*% V$M$V %*% Lk; stopifnot(abs(sum(K) - v$main$se^2) < 1e-10); dimnames(K) <- list(cs, cs); colnames(C) <- cs
    list(cov = list(country = ct, sex = sx, cause = cs, w = as.vector(w$boom), est = as.vector(v$main$part), V = K, curves = C), gca = id(data.table(cause = cs, period = gk(0 * dr), half = gk(dr / 2), cohort = gk(dr))), main = id(rbindlist(lapply(names(v), function(n) data.table(version = n, est = v[[n]]$total, se = v[[n]]$se)))),
      cau = id(data.table(cause = cs, w = w$boom, est = as.vector(v$main$part), se = as.vector(v$main$part_se), curvature = as.vector(v$main$part) / w$boom, no_step = as.vector(v$no_step$part))),
      cur = id(data.table(cohort = xs, H = cu$total, se = cu$se)),
      G = id(data.table(allcause = sum(con * curv(fa)), period = g(0 * dr), half = g(dr / 2), cohort = g(dr), overdose = g(ifelse(cs == "overdose", dev, 0)), dev_low = best(-1), dev_high = best(1), bad = sum(!vapply(c(M, N, O), `[[`, TRUE, "converged")))))
  }
  only <- if (length(args) > 2) strsplit(args[3], ",")[[1]] else who_index_ctrys; stopifnot(only %in% who_index_ctrys)
  out <- par_pops(CJ(country = only, sex = c("m", "f"), sorted = FALSE), one_pop, nw = nw, export = c("cs", "icd10", "old_fit"))
  b <- function(n) { x <- rbindlist(lapply(out, `[[`, n)); if (length(args) > 2) x <- rbind(fread(out_csv(c(main = "main", cau = "causes", cur = "curves", G = "G", gca = "G_causes")[[n]]))[!country %in% only], x, fill = TRUE); x[order(match(country, who_index_ctrys), sex == "f")] }
  mn <- b("main"); mn[, p := 2 * pnorm(-abs(est / se))][, p_holm := p.adjust(p, "holm"), by = version]; cau <- b("cau"); G <- b("G")
  fwrite(mn, out_csv("main")); fwrite(cau, out_csv("causes")); fwrite(b("cur"), out_csv("curves")); fwrite(G, out_csv("G")); fwrite(b("gca"), out_csv("G_causes")); if (length(args) < 3) saveRDS(lapply(out, `[[`, "cov"), paste0("data_inter/H_cov", who_cause_sfx, h_sfx, ".rds"))
  say("fits not converged:", G[, sum(bad)]); say("H, contrast 1946-1964 against neighbours (log points x 100), SE; p of the main version adjusted for all the populations (Holm)")
  print(merge(dcast(mn[, .(country, sex, version = factor(version, unique(version)), l = sprintf("%.1f (%.1f)", 100 * est, 100 * se))], country + sex ~ version, value.var = "l"), mn[version == "main", .(country, sex, p_holm = signif(p_holm, 2))], by = c("country", "sex")))
  say("G on the same fits, by where the cause drifts go; all-cause model with the same design"); print(G[, lapply(.SD, function(z) if (is.numeric(z)) round(100 * z, 1) else z), .SDcols = 1:9])
  say("contributions to H by cause (log points x 100)"); print(dcast(cau, cause ~ paste(country, sex), value.var = "est", fun.aggregate = function(z) round(100 * z[1], 1)))
} else {
  one_job <- function(ct, job) {
    source("code/joint_functions.R"); source("code/index_functions.R"); xs <- index_xs; set.seed(1946 + match(paste(ct, job), paste(jobs$country, jobs$sex))); sx <- sub("_.*", "", job); scen <- sub("^._", "", job); sc0 <- sub("_icd", "", scen); cs <- Filter(function(k) is_live(fits[[paste(ct, sx, k, sep = "|")]]), cs); key <- paste(ct, sx, cs, sep = "|"); fk <- fits[key]; d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; y0 <- icd10[country == ct, y0]
    base <- sapply(fk, function(f) f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)])); colnames(base) <- cs
    ds <- index_design(d, grid, y0); d0 <- index_design(d, grid)
    if (sc0 == "ageper") for (k in c("overdose", "other_external")) base[, k] <- base[, k] * exp(.5 * plogis((d$year - 2000) / 2) * (d$age < 50))
    if (scen != sc0) for (j in seq_along(cs)) { r <- reml_fit(fk[[j]]$data$deaths, d$pop, ds); base[, j] <- base[, j] * exp(pmax(pmin(as.vector(ds$X$step %*% r$b[ds$blk == "step"]), 1.5), -1.5)) }
    bump <- detrend(grid, exp(-(grid - 1956)^2 / 72))[match(co, grid)]; C <- 0 * base
    if (sc0 == "shared") C[] <- .1 * bump; if (sc0 == "single") C[, "lung_cancer"] <- .5 * bump; if (sc0 == "mixed") for (k in 1:4) C[, c("hiv", "overdose", "lung_cancer", "circulatory")[k]] <- c(.6, .5, .2, -.1)[k] * bump
    if (sc0 == "agevar") { for (k in c("hiv", "overdose", "other_external")) C[, k] <- .5 * bump * (d$age < 50); C[, "lung_cancer"] <- .3 * bump * (d$age >= 50) }
    Mt <- base * exp(C); Ct <- log(cohort_sums(Mt, co, xs) / cohort_sums(base, co, xs)); A <- rbind(index_contrast(xs), colMeans(detrend_matrix(xs)[xs %in% 1948:1964, ])); truth <- as.vector(A %*% Ct %*% h_weights(Mt, co))
    E <- draw_errors(joint_cohort_vcov(fits, ct, sx, cs)$W, d$year, d$age, nsim); sp <- NULL; cp <- NULL; res <- list()
    for (i in seq_len(nsim)) {
      Y <- pmax(round(Mt + sqrt(Mt) * E[, , i]), 0); w <- h_weights(Y, co)      # whole deaths: fractions of 1e-6 where HIV had none wreck the SEs
      if (is.null(sp)) sp <- list(step = lapply(seq_along(cs), function(j) reml_fit(Y[, j], d$pop, ds)), none = lapply(seq_along(cs), function(j) reml_fit(Y[, j], d$pop, d0)))
      F <- setNames(lapply(seq_along(cs), function(j) index_fit(Y[, j], d, ds, sp$step[[j]]$sp, sp$step[[j]]$b)), key); N <- lapply(seq_along(cs), function(j) index_fit(Y[, j], d, d0, sp$none[[j]]$sp, sp$none[[j]]$b, light = TRUE))
      if (is.null(cp)) { cp <- comp_setup(F); U <- lapply(1:2, function(q) sapply(seq_along(cs), function(j) w[j] * as.vector((A[q, ] %*% F[[j]]$bases$C[match(xs, grid), ]) %*% cp$op[[j]]$B[cp$op[[j]]$ic, ]))); Q <- lapply(U, function(u) lapply(cp$Ts, function(Tc) crossprod(u, Tc %*% u))) }
      W <- comp_weights(cp, sapply(F, function(f) (f$data$deaths - f$data$fitted) / sqrt(f$data$fitted))); se <- vapply(Q, function(q) sqrt(sum(vapply(seq_along(q), function(c) sum(W[, , c] * q[[c]]), 1))), 1)
      e <- index_est(F, w, A); n <- index_est(N, w, A); add <- function(m, est, s = NA_real_, ok = TRUE) res[[length(res) + 1]] <<- data.table(pop = paste(ct, sx, sep = "_"), scen = scen, sim = i, method = m, what = c("contrast", "excess"), est = est, truth = truth, se = s, conv = ok)
      add("H", e$total, se, all(vapply(F, `[[`, TRUE, "converged"))); add("H without step", n$total, ok = all(vapply(N, `[[`, TRUE, "converged")))
      if (scen %in% c("null", "shared", "single") && i <= 20) add("H, knots of 14", index_est(lapply(seq_along(cs), function(j) old_fit(Y[, j], d, y0, apc_spec(data.table(age = d$age, year = d$year, deaths = Y[, j], pop = d$pop), age_basis = "factor"), log(Mt[, j]))), w, A)$total)
    }
    rbindlist(res)
  }
  jobs <- CJ(country = c("usa", "spain"), sex = as.vector(outer(c("m", "f"), c("null", "shared", "single", "mixed", "agevar", "ageper", "null_icd", "shared_icd"), paste, sep = "_")), sorted = FALSE)
  s <- rbindlist(par_pops(jobs, one_job, nw = nw, export = c("cs", "icd10", "old_fit", "nsim", "jobs"))); fwrite(s, out_csv("sim")); say("fits not converged:", s[, sum(!conv)], "of", nrow(s))
  q <- s[, .(truth = 100 * mean(truth), mean = 100 * mean(est), sd = 100 * sd(est), rmse = 100 * sqrt(mean((est - truth)^2)), se = 100 * mean(se), cover = 100 * mean(abs(est - truth) < 1.96 * se)), by = .(pop, scen, method, what)]
  say("contrast (log points x 100)"); print(q[what == "contrast", lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)][, !"what"], nrows = 100)
  say("mean over populations and scenarios"); print(s[what == "contrast", .(rmse = round(100 * sqrt(mean((est - truth)^2)), 2), bias = round(100 * mean(est - truth), 2), cover = round(100 * mean(abs(est - truth) < 1.96 * se), 1)), by = .(scen, method)])
}

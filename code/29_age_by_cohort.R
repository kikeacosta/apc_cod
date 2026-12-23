# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 29. Cohort effects that vary smoothly with age: an age x cohort spline
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# model   the joint model of 27 (kappa = 1) with S_k(a, c), a tensor spline
#         in age and COHORT (ridge penalty, REML), in place of the age x period
#         one. the cohort effect of cause k is H_k(a, c) = C_k(c) + S_k(a, c):
#         G = log(sum D / sum D exp(-H)), split into causes as before, and it
#         can be read by age band
# NB identification: S is orthogonal (over the cells) to the additive APC space,
#    but an age x period interaction looks partly the same (c = p - a).
#    counting S as cohort is an ASSUMPTION; scenario "ageper" below shows what
#    it costs when it is wrong
# mode "real"  the 18 populations: excess of the runs of 18, total and by age
#              band (each band detrended over its own cohorts, as 26)
# mode "sim"   recovery on the bases and noise of 28: null, shared, agevar (as 28) and
#              ageper: NO cohort effect, but overdose and other external causes
#              rise by exp(0.5) around 2000 at ages 20-49 only. methods:
#              current G, separate band fits (26), age x cohort spline
# run     Rscript code/29_age_by_cohort.R real|sim    (after 14 and 18)
# output  output/tables/refine_agecohort_{excess,recovery,recovery_causes}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
stopifnot(identical(who_age_lim, c(20L, 80L)), who_ctry_sfx == "", who_tgt_sfx == "")
mode <- commandArgs(TRUE)[1]; stopifnot(mode %in% c("real", "sim")); options(width = 200)
cs <- setdiff(who_causes, "covid"); runs18 <- fread("output/tables/disadv_cohorts.csv")[disadvantaged == TRUE]
ac_design <- function(d, grid) {
  ds <- joint_design(d, grid); co <- d$year - d$age; Ba <- ns(d$age, df = 4); Bc <- ns(co, df = 8)
  Q <- do.call(cbind, lapply(seq_len(ncol(Ba)), function(j) Ba[, j] * Bc)); s <- svd(qr.resid(qr(do.call(cbind, ds$X)), Q)); k <- s$d > 1e-6 * s$d[1]
  ds$X$S <- s$u[, k]; ds$pen$S <- diag(sum(k)); ds
}
split_G <- function(D1, D0) { s1 <- rowSums(D1); s0 <- rowSums(D0); G <- log(s1 / s0); (D1 - D0) / ifelse(abs(G) > 1e-12, (s1 - s0) / G, s1) }
bands <- function(d) { o <- d$age >= 50; co <- d$year - d$age; x <- lapply(list(young = !o, old = o), function(s) { u <- sort(unique(co[s])); u[u >= 1915 & u <= 1995] })
  list(total = list(s = rep(TRUE, nrow(d)), x = 1915:1995), young = list(s = !o, x = x$young), old = list(s = o, x = x$old)) }
# mean detrended kappa over cohorts w1-w2, per band, from fitted deaths M and cohort effect H (cells x causes)
excess <- function(M, H, b, co, w1, w2) { k <- split_G(cohort_sums(M[b$s, ], co[b$s], b$x), cohort_sums((M * exp(-H))[b$s, ], co[b$s], b$x)); i <- b$x >= w1 & b$x <= w2
  if (sum(i) < 5) return(rep(NA_real_, ncol(M))); colMeans((detrend_matrix(b$x) %*% k)[i, , drop = FALSE]) }

if (mode == "real") {
  one_pop <- function(ct, sx) {
    source("code/joint_functions.R"); fk <- Filter(is_live, setNames(lapply(cs, function(k) fits[[paste(ct, sx, k, sep = "|")]]), cs)); d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid
    Y <- sapply(fk, function(f) f$data$deaths); ds <- ac_design(d, grid); r <- lapply(seq_along(fk), function(k) reml_fit(Y[, k], d$pop, ds)); grp <- unname(cause_grp[names(fk)])
    f <- joint_fit(Y, d$pop, ds, lapply(r, `[[`, "sp"), vapply(r, `[[`, 1, "phi"), fits[[paste(ct, sx, "all", sep = "|")]]$phi, 1, sapply(r, `[[`, "b"))
    Z <- cbind(ds$X$C, ds$X$S); H <- Z %*% f$B[f$blk %in% c("C", "S"), ]; nd <- 200
    dH <- lapply(f$draw_C(draw_errors(joint_cohort_vcov(fits, ct, sx, cs)$W, d$year, d$age, nd), c("C", "S")), function(z) Z %*% z); bb <- bands(d)
    rbindlist(lapply(which(runs18$country == ct & runs18$sex == sx), function(j) rbindlist(lapply(names(bb), function(b) {
      e <- excess(f$M, H, bb[[b]], co, runs18$first[j], runs18$last[j]); if (anyNA(e)) return(NULL)
      s <- vapply(seq_len(nd), function(i) sum(excess(f$M, H + sapply(dH, function(z) z[, i]), bb[[b]], co, runs18$first[j], runs18$last[j])), 1); g <- tapply(e, grp, sum)
      data.table(id = runs18$id[j], type = runs18$type[j], band = b, group = c("total", names(g)), contrib = c(sum(e), g), se = c(sd(s), rep(NA, length(g))), conv = f$conv, edf_S = median(vapply(r, function(z) z$edf[["S"]], 1)))
    }))))
  }
  ex <- rbindlist(par_pops(CJ(country = who_ctrys, sex = c("m", "f"), sorted = FALSE), one_pop, nw = 7, export = c("cs", "runs18", "ac_design", "split_G", "bands", "excess")))
  fwrite(ex, "output/tables/refine_agecohort_excess.csv")
  say("not converged:", ex[, sum(!conv)], "| median edf of S per cause", ex[, round(median(edf_S), 1)])
  print(dcast(ex[group == "total", .(id, type, band, t = sprintf("%.1f (%.1f, %.1f)", 100 * contrib, 100 * (contrib - 1.96 * se), 100 * (contrib + 1.96 * se)))], id + type ~ factor(band, c("total", "young", "old")), value.var = "t"), nrows = 50)
} else {
  nsim <- 30
  one_job <- function(ct, scen) {
    source("code/joint_functions.R"); fk <- lapply(cs, function(k) fits[[paste(ct, "m", k, sep = "|")]]); d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; bb <- bands(d)
    base <- sapply(fk, function(f) f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)])); colnames(base) <- cs
    bump <- detrend(grid, exp(-(grid - 1956)^2 / 72))[match(co, grid)]; H0 <- 0 * base
    if (scen == "shared") H0[] <- .1 * bump
    if (scen == "agevar") { for (k in c("hiv", "overdose", "other_external")) H0[, k] <- .5 * bump * (d$age < 50); H0[, "lung_cancer"] <- .3 * bump * (d$age >= 50) }
    if (scen == "ageper") for (k in c("overdose", "other_external")) base[, k] <- base[, k] * exp(.5 * plogis((d$year - 2000) / 2) * (d$age < 50))
    Mt <- base * exp(H0); truth <- lapply(bb, function(b) excess(Mt, H0, b, co, 1948, 1964)); E <- draw_errors(joint_cohort_vcov(fits, ct, "m", cs)$W, d$year, d$age, nsim); ds <- ac_design(d, grid); r <- NULL
    sep_fit <- function(Y, s) { fi <- lapply(seq_along(cs), function(k) { dt <- data.table(age = d$age, year = d$year, deaths = Y[, k], pop = d$pop)[s]; suppressWarnings(apc_fit(dt, apc_spec(dt, age_basis = "factor"))) })
      M <- H <- matrix(0, nrow(d), length(cs)); M[s, ] <- sapply(fi, function(f) f$data$fitted); H[s, ] <- sapply(fi, function(f) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co[s], f$spec$cohort_grid)]); list(M = M, H = H) }
    rbindlist(lapply(seq_len(nsim), function(i) {
      Y <- pmax(Mt + sqrt(Mt) * E[, , i], 0); res <- list(); a <- sep_fit(Y, bb$total$s); for (b in names(bb)) res[[paste("current G", b, sep = "|")]] <- excess(a$M, a$H, bb[[b]], co, 1948, 1964)
      for (b in c("young", "old")) { z <- sep_fit(Y, bb[[b]]$s); res[[paste("band fits", b, sep = "|")]] <- excess(z$M, z$H, bb[[b]], co, 1948, 1964) }
      if (is.null(r)) r <<- lapply(seq_along(cs), function(k) reml_fit(Y[, k], d$pop, ds))
      f <- joint_fit(Y, d$pop, ds, lapply(r, `[[`, "sp"), vapply(r, `[[`, 1, "phi"), fits[[paste(ct, "m", "all", sep = "|")]]$phi, 1, sapply(r, `[[`, "b"))
      if (f$conv) for (b in names(bb)) res[[paste("age x cohort spline", b, sep = "|")]] <- excess(f$M, cbind(ds$X$C, ds$X$S) %*% f$B[f$blk %in% c("C", "S"), ], bb[[b]], co, 1948, 1964)
      rbindlist(lapply(names(res), function(n) { p <- strsplit(n, "|", fixed = TRUE)[[1]]; data.table(pop = ct, scen = scen, sim = i, method = p[1], band = p[2], cause = cs, est = as.vector(res[[n]]), truth = as.vector(truth[[p[2]]])) }))
    }))
  }
  cau <- rbindlist(par_pops(CJ(country = c("usa", "spain"), sex = c("null", "shared", "agevar", "ageper"), sorted = FALSE), one_job, nw = 7, export = c("cs", "nsim", "ac_design", "split_G", "bands", "excess")))
  tot <- cau[, .(est = sum(est), truth = sum(truth)), by = .(pop, scen, sim, method, band)]
  fwrite(tot, "output/tables/refine_agecohort_recovery.csv"); fwrite(cau, "output/tables/refine_agecohort_recovery_causes.csv")
  say("excess over cohorts 1948-1964 (log points x 100):", nsim, "simulations")
  print(tot[, .(n = .N, truth = round(100 * truth[1], 1), mean = round(100 * mean(est), 1), sd = round(100 * sd(est), 1), rmse = round(100 * sqrt(mean((est - truth)^2)), 1)), by = .(pop, scen, band, method)][order(pop, scen, band)], nrows = 100)
}

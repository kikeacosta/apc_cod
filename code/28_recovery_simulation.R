# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 28. Recovery test: deaths by cause simulated with KNOWN cohort effects
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# base    age profiles, drifts and period curvatures of US and Spanish men
#         (fits of 14), every cohort curvature removed; planted on it, a bump
#         over cohorts (normal curve, centre 1956, SD 6):
#   null      none: only causes with different trends
#   single    lung cancer +0.5
#   shared    every cause +0.1
#   mixed     HIV +0.6, overdose +0.5, lung +0.2, circulatory -0.1
#   agevar    HIV, overdose, other external +0.5 at ages 20-49 only; lung
#             cancer +0.3 at 50-79 only
# noise   the error structure estimated in 24 (dispersion, shared by causes,
#         lasting over years)
# truth   the bump is detrended over all cohorts; G and kappa follow from the true deaths with
#         and without it (same formula as decompose_apc), detrended 1915-1995
# methods all-cause APC model; current G (separate fits of 14); joint additive
#         and joint Lexis (27, kappa = 1; smoothing parameters chosen by
#         REML on the first data set of each scenario, then fixed)
# scores  mean excess over cohorts 1948-1964 and its cause contributions;
#         for null and shared also the runs called significant by 18 (naive
#         SE) and by 24 (joint SE, p adjusted for the search), and coverage
# NB the base comes from the model family being tested (additive but in
#    agevar), so this checks the method, not whether real data follow it
# run     Rscript code/28_recovery_simulation.R   (after 14)
# output  output/tables/refine_recovery{,_causes,_detect}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; M0 <- detrend_matrix(xs); win <- xs >= 1948 & xs <= 1964; nsim <- 30
one_job <- function(ct, scen) {
  source("code/joint_functions.R"); sx <- "m"; z0 <- function(k) paste(ct, sx, k, sep = "|")
  fk <- lapply(cs, function(k) fits[[z0(k)]]); d <- fk[[1]]$data; n <- nrow(d); co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; phi_a <- fits[[z0("all")]]$phi
  base <- sapply(fk, function(f) f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)]))
  bump <- detrend(grid, exp(-(grid - 1956)^2 / 72))[match(co, grid)]
  amp <- switch(scen, null = c(), single = c(lung_cancer = .5), shared = setNames(rep(.1, length(cs)), cs), mixed = c(hiv = .6, overdose = .5, lung_cancer = .2, circulatory = -.1),
                agevar = c(hiv = .5, overdose = .5, other_external = .5, lung_cancer = .3))
  C <- matrix(0, n, length(cs), dimnames = list(NULL, cs)); for (k in names(amp)) C[, k] <- amp[k] * bump * (if (scen != "agevar") 1 else if (k == "lung_cancer") d$age >= 50 else d$age < 50)
  Mt <- base * exp(C); D1 <- cohort_sums(Mt, co, xs); D0 <- cohort_sums(base, co, xs); Gt <- log(rowSums(D1) / rowSums(D0))
  kt <- M0 %*% ((D1 - D0) / ifelse(abs(Gt) > 1e-12, (rowSums(D1) - rowSums(D0)) / Gt, rowSums(D1)))
  E <- draw_errors(joint_cohort_vcov(fits, ct, sx, cs)$W, d$year, d$age, nsim); ds <- lapply(c(add = FALSE, lex = TRUE), function(l) joint_design(d, grid, l)); r <- NULL; tot <- list(); cau <- list(); det <- list()
  put <- function(i, m, kd, g = rowSums(kd)) {
    tot[[length(tot) + 1]] <<- data.table(pop = ct, scen = scen, sim = i, method = m, est = mean(g[win]), truth = mean(rowSums(kt)[win]), rmse = sqrt(mean((g - rowSums(kt))^2)))
    if (!is.null(kd)) cau[[length(cau) + 1]] <<- data.table(pop = ct, scen = scen, sim = i, method = m, cause = cs, est = colMeans(kd[win, ]), truth = colMeans(kt[win, ]))
  }
  for (i in seq_len(nsim)) {
    Y <- pmax(Mt + sqrt(Mt) * E[, , i], 0); fi <- list()
    for (k in seq_along(cs)) { dt <- data.table(age = d$age, year = d$year, deaths = Y[, k], pop = d$pop); fi[[z0(cs[k])]] <- suppressWarnings(apc_fit(dt, apc_spec(dt, age_basis = "factor"))) }
    dt <- data.table(age = d$age, year = d$year, deaths = rowSums(Y), pop = d$pop); fa <- apc_fit(dt, apc_spec(dt, age_basis = "factor"))
    put(i, "all-cause model", NULL, as.vector(M0 %*% (fa$bases$C %*% fa$coef[fa$block == "C"])[match(xs, fa$spec$cohort_grid)]))
    Cs <- sapply(fi, function(f) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(xs, f$spec$cohort_grid)])
    put(i, "current G", M0 %*% kappa_of(cohort_sums(sapply(fi, function(f) f$data$fitted), co, xs), Cs))
    if (is.null(r)) r <- lapply(ds, function(q) lapply(seq_along(cs), function(k) reml_fit(Y[, k], d$pop, q)))
    for (m in names(ds)) { f <- joint_fit(Y, d$pop, ds[[m]], lapply(r[[m]], `[[`, "sp"), vapply(r[[m]], `[[`, 1, "phi"), phi_a, 1, sapply(r[[m]], `[[`, "b"))
      if (!f$conv) next
      put(i, paste("joint", m), M0 %*% kappa_of(cohort_sums(f$M, co, xs), ds[[m]]$UC[match(xs, grid), ] %*% f$B[f$blk == "C", ])) }
    if (scen %in% c("null", "shared")) for (ty in c("indep", "comp")) {
      su <- G_setup(fi, ct, sx, cs, xs, joint_cohort_vcov(fi, ct, sx, cs, ty), ndraw = 300); y <- as.vector(M0 %*% su$G_est); Yd <- M0 %*% su$G_sims; S <- cov(t(Yd)); q <- find_runs(y)
      tt <- if (nrow(q)) apply(q, 1, function(u) { j <- u[1]:u[2]; mean(y[j]) / sqrt(mean(S[j, j])) }) else 0
      ov <- if (nrow(q)) pmin(xs[q[, 2]], 1964) - pmax(xs[q[, 1]], 1948) + 1 >= 9 else FALSE
      sig <- if (ty == "indep") tt > qnorm(.95) else vapply(tt, p_adjusted, 1, null = null_max_stat(S, 500)) < .05
      det[[length(det) + 1]] <- data.table(pop = ct, scen = scen, sim = i, se = ty, any_run = any(sig), boom_run = any(sig & ov), covered = abs(mean(y[win]) - mean(rowSums(kt)[win])) < 1.96 * sd(colMeans(Yd[win, ])))
    }
  }
  list(tot = rbindlist(tot), cau = rbindlist(cau), det = rbindlist(det))
}
jobs <- CJ(country = c("usa", "spain"), sex = c("null", "shared", "mixed", "single", "agevar"), sorted = FALSE)   # "sex" carries the scenario
out <- par_pops(jobs, one_job, nw = 4, export = c("cs", "xs", "M0", "win", "nsim"))
for (n in c("tot", "cau", "det")) assign(n, rbindlist(lapply(out, `[[`, n)))
fwrite(tot, "output/tables/refine_recovery.csv"); fwrite(cau, "output/tables/refine_recovery_causes.csv"); fwrite(det, "output/tables/refine_recovery_detect.csv")
options(width = 200)
say("excess over cohorts 1948-1964 (log points x 100): truth, mean estimate, SD over", nsim, "simulations; rmse of the whole curve")
print(tot[, .(n = .N, truth = round(100 * truth[1], 1), mean = round(100 * mean(est), 1), sd = round(100 * sd(est), 1), rmse_curve = round(100 * mean(rmse), 1)), by = .(pop, scen, method)], nrows = 100)
say("cause contributions, true size 0.3 or more, or estimated so (log points x 100): mean estimate")
q <- cau[, .(truth = 100 * truth[1], est = 100 * mean(est)), by = .(pop, scen, method, cause)]
print(dcast(q[scen != "shared"], pop + scen + cause + round(truth, 1) ~ method, value.var = "est", fun.aggregate = function(v) round(v[1], 1))[abs(truth) >= .3 | abs(`current G`) >= .3], nrows = 100)
say("mean absolute error per cause contribution (log points x 100)"); print(dcast(cau[, .(e = 100 * mean(abs(est - truth))), by = .(pop, scen, method)], pop + scen ~ method, value.var = "e", fun.aggregate = function(v) round(v, 2)))
say("share of simulations with a significant run (null: any is a false positive) and coverage of the 95 % interval"); print(det[, .(any_run = mean(any_run), boom_run = mean(boom_run), coverage = mean(covered)), by = .(pop, scen, se)])

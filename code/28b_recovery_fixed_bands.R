# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 28b. Recovery test of the fixed-age G (25) and of the age-band fits (26)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# same bases, planted cohort effects and error structure as 28 (other random
# draws). these methods estimate other quantities than G, so each is scored
# against its own truth, worked out from the planted effects:
#   observed   current G, for reference
#   fixed      cause weights of ages 30-59 for every cohort
#   young, old G within ages 20-49 and 50-79, detrended over the cohorts of
#              the band
# scores  mean excess over cohorts 1948-1964, total and by cause
# run     Rscript code/28b_recovery_fixed_bands.R   (after 14)
# output  output/tables/refine_recovery_bands{,_causes}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
cs <- setdiff(who_causes, "covid"); nsim <- 30
one_job <- function(ct, scen) {
  source("code/joint_functions.R"); fk <- lapply(cs, function(k) fits[[paste(ct, "m", k, sep = "|")]]); d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid
  base <- sapply(fk, function(f) f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)]))
  bg <- detrend(grid, exp(-(grid - 1956)^2 / 72)); xs <- 1915:1995
  amp <- switch(scen, null = c(), single = c(lung_cancer = .5), shared = setNames(rep(.1, length(cs)), cs), mixed = c(hiv = .6, overdose = .5, lung_cancer = .2, circulatory = -.1),
                agevar = c(hiv = .5, overdose = .5, other_external = .5, lung_cancer = .3))
  on <- function(k, a) if (scen != "agevar") rep(TRUE, length(a)) else if (k == "lung_cancer") a >= 50 else a < 50
  C <- matrix(0, nrow(d), length(cs), dimnames = list(NULL, cs)); for (k in names(amp)) C[, k] <- amp[k] * bg[match(co, grid)] * on(k, d$age)
  Mt <- base * exp(C); E <- draw_errors(joint_cohort_vcov(fits, ct, "m", cs)$W, d$year, d$age, nsim)
  split_G <- function(D1, D0) { s1 <- rowSums(D1); s0 <- rowSums(D0); G <- log(s1 / s0); (D1 - D0) / ifelse(abs(G) > 1e-12, (s1 - s0) / G, s1) }
  score <- function(x, k) colMeans((detrend_matrix(x) %*% k)[x >= 1948 & x <= 1964, ])
  # expected deaths by age at ages 30-59, no cohort effect: ages x causes
  std_S <- function(M0, sel = d$age >= 30 & d$age < 60) { r <- rowsum(M0[sel, ] / d$pop[sel], d$age[sel]) / as.vector(table(d$age[sel])); r * as.vector(rowsum(d$pop[sel], d$age[sel])) }
  o <- d$age >= 50; sx <- lapply(list(young = !o, old = o), function(s) { x <- sort(unique(co[s])); x[x >= 1915 & x <= 1995] })
  Sa <- std_S(base); ages <- as.integer(rownames(Sa)); S0 <- matrix(colSums(Sa), length(xs), length(cs), byrow = TRUE)
  S1 <- sapply(seq_along(cs), function(j) { a <- if (cs[j] %in% names(amp)) amp[[cs[j]]] else 0; colSums(Sa[, j] * exp(a * outer(on(cs[j], ages) * 1, bg[match(xs, grid)]))) })
  truth <- list(observed = score(xs, split_G(cohort_sums(Mt, co, xs), cohort_sums(base, co, xs))), fixed = score(xs, split_G(S1, S0)))
  for (b in names(sx)) { s <- if (b == "old") o else !o; truth[[b]] <- score(sx[[b]], split_G(cohort_sums(Mt[s, ], co[s], sx[[b]]), cohort_sums(base[s, ], co[s], sx[[b]]))) }
  fit_all <- function(Y, s) lapply(seq_along(cs), function(k) { dt <- data.table(age = d$age, year = d$year, deaths = Y[, k], pop = d$pop)[s]; suppressWarnings(apc_fit(dt, apc_spec(dt, age_basis = "factor"))) })
  curv <- function(fi, x) sapply(fi, function(f) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(x, f$spec$cohort_grid)])
  rbindlist(lapply(seq_len(nsim), function(i) {
    Y <- pmax(Mt + sqrt(Mt) * E[, , i], 0); est <- list(); fi <- fit_all(Y, rep(TRUE, nrow(d))); Mf <- sapply(fi, function(f) f$data$fitted); Cx <- curv(fi, xs)
    est$observed <- score(xs, kappa_of(cohort_sums(Mf, co, xs), Cx))
    S <- matrix(colSums(std_S(Mf * exp(-curv(fi, co)))), length(xs), length(cs), byrow = TRUE); est$fixed <- score(xs, split_G(S * exp(Cx), S))
    for (b in names(sx)) { s <- if (b == "old") o else !o; fb <- fit_all(Y, s); est[[b]] <- score(sx[[b]], kappa_of(cohort_sums(sapply(fb, function(f) f$data$fitted), co[s], sx[[b]]), curv(fb, sx[[b]]))) }
    rbindlist(lapply(names(est), function(m) data.table(pop = ct, scen = scen, sim = i, method = m, cause = cs, est = as.vector(est[[m]]), truth = as.vector(truth[[m]]))))
  }))
}
jobs <- CJ(country = c("usa", "spain"), sex = c("null", "shared", "mixed", "single", "agevar"), sorted = FALSE)
cau <- rbindlist(par_pops(jobs, one_job, nw = 7, export = c("cs", "nsim")))
tot <- cau[, .(est = sum(est), truth = sum(truth)), by = .(pop, scen, sim, method)]
fwrite(tot, "output/tables/refine_recovery_bands.csv"); fwrite(cau, "output/tables/refine_recovery_bands_causes.csv")
options(width = 200)
say("excess over cohorts 1948-1964 (log points x 100), each method against its own truth;", nsim, "simulations")
print(tot[, .(truth = round(100 * truth[1], 1), mean = round(100 * mean(est), 1), sd = round(100 * sd(est), 1)), by = .(pop, scen, method)], nrows = 100)
say("agevar and single, by cause: true and mean estimated contribution")
print(cau[scen %in% c("agevar", "single"), .(truth = round(100 * truth[1], 1), mean = round(100 * mean(est), 1)), by = .(pop, scen, method, cause)][abs(truth) >= .3 | abs(mean) >= .3], nrows = 200)

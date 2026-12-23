# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 30. The improvement-rate split of Villegas, Bajekal & Haberman (2023)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# method  their APCi model: improvement rate (eq. 5) = age + period + cohort,
#         weighted least squares, weights D(t-1) + D(t); the contribution of
#         each cause (eq. 8) is fitted with the same design, so the causes add
#         up to the all-cause coefficients (their Theorem 1; checked here)
# adapted cohort function = yearly change of our cohort spline, not one
#         parameter per cohort: with 5-year ages and single years, those are
#         not identified (any 5-year cycle moves between period and cohort).
#         the theorem holds for any linear design. sign turned to mortality
# scale   a linear cohort trend in improvements is not identified, that is, a
#         quadratic in log mortality. so every method and the truth are
#         compared after removing a QUADRATIC trend over cohorts 1915-1995
# data    simulated as in 28 (US and Spanish men), without noise and 30 times
#         with noise; then the 18 real populations
# run     Rscript code/30_improvement_rate_split.R   (after 14)
# output  output/tables/refine_improvement_{sim,real}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; win <- xs >= 1948 & xs <= 1964; nsim <- 30
L <- cbind(1, xs - 1955, (xs - 1955)^2); Q2 <- diag(length(xs)) - L %*% solve(crossprod(L), t(L))
# cohort curves in log mortality (cohorts x causes, last column all causes)
apci <- function(Y, d, B, grid) {
  Y <- cbind(Y, all = rowSums(Y)); D <- Y[, "all"]; key <- paste(d$age, d$year); j <- match(paste(d$age, d$year - 1), key); i <- which(!is.na(j)); j <- j[i]
  s <- D[i] + D[j]; e <- (d$pop[i] - d$pop[j]) / (d$pop[i] + d$pop[j]); im <- 2 * ((Y[j, ] - Y[i, ]) / s + (Y[j, ] + Y[i, ]) / s * e)
  co <- d$year[i] - d$age[i]; dB <- -(B[match(co, grid), ] - B[match(co - 1, grid), ])
  X <- cbind(model.matrix(~ factor(d$age[i]) + factor(d$year[i])), dB); b <- lm.wfit(X, im, s)$coefficients; b[is.na(b)] <- 0
  B[match(xs, grid), ] %*% b[ncol(X) - ncol(B):1 + 1, ]
}
one_job <- function(ct, scen) {
  source("code/joint_functions.R"); real <- scen %in% c("m", "f"); sx <- if (real) scen else "m"
  fk <- lapply(cs, function(k) fits[[paste(ct, sx, k, sep = "|")]]); d <- fk[[1]]$data; co <- d$year - d$age; fa0 <- fits[[paste(ct, sx, "all", sep = "|")]]; grid <- fa0$spec$cohort_grid; B <- fa0$bases$C
  curv <- function(f, x = xs) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(x, f$spec$cohort_grid)]
  three <- function(Y, fi, fa) { v <- apci(Y, d, B, grid); K <- length(cs); stopifnot(max(abs(Q2 %*% (rowSums(v[, 1:K]) - v[, K + 1]))) < 1e-8)
    list(`current G` = Q2 %*% kappa_of(cohort_sums(sapply(fi, function(f) f$data$fitted), co, xs), sapply(fi, curv)), `improvement-rate split` = Q2 %*% v[, 1:K], `all-cause model` = Q2 %*% curv(fa)) }
  if (real) { Y <- sapply(fk, function(f) f$data$deaths); r <- three(Y, fk, fa0)
    return(rbindlist(lapply(names(r), function(m) data.table(country = ct, sex = sx, method = m, cohort = xs, cause = rep(if (ncol(r[[m]]) > 1) cs else "all", each = length(xs)), y = as.vector(r[[m]]))))) }
  base <- sapply(fk, function(f) f$data$fitted * exp(-curv(f, co))); g0 <- fk[[1]]$spec$cohort_grid; bump <- detrend(g0, exp(-(g0 - 1956)^2 / 72))[match(co, g0)]
  amp <- switch(scen, null = c(), single = c(lung_cancer = .5), shared = setNames(rep(.1, length(cs)), cs), mixed = c(hiv = .6, overdose = .5, lung_cancer = .2, circulatory = -.1), agevar = c(hiv = .5, overdose = .5, other_external = .5, lung_cancer = .3))
  C <- matrix(0, nrow(d), length(cs), dimnames = list(NULL, cs)); for (k in names(amp)) C[, k] <- amp[k] * bump * (if (scen != "agevar") 1 else if (k == "lung_cancer") d$age >= 50 else d$age < 50)
  Mt <- base * exp(C); D1 <- cohort_sums(Mt, co, xs); D0 <- cohort_sums(base, co, xs); G <- log(rowSums(D1) / rowSums(D0)); kt <- Q2 %*% ((D1 - D0) / ifelse(abs(G) > 1e-12, (rowSums(D1) - rowSums(D0)) / G, rowSums(D1)))
  E <- draw_errors(joint_cohort_vcov(fits, ct, "m", cs)$W, d$year, d$age, nsim); ft <- function(y) { q <- data.table(age = d$age, year = d$year, deaths = y, pop = d$pop); suppressWarnings(apc_fit(q, apc_spec(q, age_basis = "factor"))) }
  rbindlist(lapply(0:nsim, function(i) { Y <- if (i) pmax(Mt + sqrt(Mt) * E[, , i], 0) else Mt; r <- three(Y, lapply(seq_along(cs), function(k) ft(Y[, k])), ft(rowSums(Y)))
    rbindlist(lapply(names(r), function(m) { a <- ncol(r[[m]]) > 1; data.table(pop = ct, scen = scen, sim = i, method = m, cause = c("all", if (a) cs), est = c(mean(rowSums(r[[m]])[win]), if (a) colMeans(r[[m]][win, ])), truth = c(mean(rowSums(kt)[win]), if (a) colMeans(kt[win, ])), rmse = sqrt(mean((rowSums(r[[m]]) - rowSums(kt))^2))) })) }))
}
pops <- unique(fread("output/tables/disadv_cohorts.csv")[, .(country, sex)])                            # the 18 populations of 18
ex <- c("cs", "xs", "win", "nsim", "Q2", "apci")
real <- rbindlist(par_pops(pops, one_job, nw = 6, export = ex)); fwrite(real, "output/tables/refine_improvement_real.csv")
sim <- rbindlist(par_pops(CJ(country = c("usa", "spain"), sex = c("null", "shared", "mixed", "single", "agevar"), sorted = FALSE), one_job, nw = 7, export = ex)); fwrite(sim, "output/tables/refine_improvement_sim.csv")
options(width = 200)
say("excess over cohorts 1948-1964 around a QUADRATIC trend (log points x 100); exact = expected deaths, no noise; the causes add up to the all-cause fit (checked)")
a <- sim[cause == "all"]; print(merge(a[sim == 0, .(truth = round(100 * truth, 1), exact = round(100 * est, 1), rmse_exact = round(100 * rmse, 1)), by = .(pop, scen, method)], a[sim > 0, .(mean = round(100 * mean(est), 1), sd = round(100 * sd(est), 1), rmse_curve = round(100 * mean(rmse), 1)), by = .(pop, scen, method)], by = c("pop", "scen", "method")), nrows = 100)
say("by cause, no noise: true and estimated contribution, size 0.4 or more in any column")
print(dcast(sim[sim == 0 & cause != "all"], pop + scen + cause + round(100 * truth, 1) ~ method, value.var = "est", fun.aggregate = function(v) round(100 * v[1], 1))[abs(truth) >= .4 | abs(`current G`) >= .4 | abs(`improvement-rate split`) >= .4], nrows = 100)
say("real data: correlation with the current G over cohorts, all curves around a quadratic trend, and mean over 1948-1964")
w <- dcast(real[, .(y = sum(y)), by = .(country, sex, method, cohort)], country + sex + cohort ~ method, value.var = "y")
print(w[, .(r_improvement = round(cor(`current G`, `improvement-rate split`), 2), r_allcause = round(cor(`current G`, `all-cause model`), 2), r_impr_allcause = round(cor(`improvement-rate split`, `all-cause model`), 2), G = round(100 * mean(`current G`[win]), 1), improvement = round(100 * mean(`improvement-rate split`[win]), 1), allcause = round(100 * mean(`all-cause model`[win]), 1)), by = .(country, sex)])
# control: with one cause there is no cause mix, so no false cohort effect
fits <- readRDS("data_inter/fits_who.rds")
for (ct in c("usa", "spain")) {
  f0 <- fits[[paste(ct, "m", "all", sep = "|")]]; d <- f0$data; co <- d$year - d$age; grid <- f0$spec$cohort_grid
  flat <- function(k) { f <- fits[[paste(ct, "m", k, sep = "|")]]; f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)]) }
  e <- function(Y) { v <- apci(Y, d, f0$bases$C, grid); as.vector(Q2 %*% v[, ncol(v)]) * 100 }; e1 <- e(cbind(flat("all"))); e16 <- e(sapply(cs, flat))
  say("control,", ct, "men, no cohort effect, no noise: rmse with one cause", round(sqrt(mean(e1^2)), 2), "| with 16 causes", round(sqrt(mean(e16^2)), 2), "| at cohorts 1939, 1971:", paste(round(e16[match(c(1939, 1971), xs)], 1), collapse = ", "))
}

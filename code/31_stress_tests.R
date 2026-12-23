# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 31. Stress tests of G: identification, data and age-specific period change
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# identification. C_k(c) is known up to a line a_k + b_k c, and G is not
#   invariant to it: the lines are weighted by cause shares that change over
#   cohorts, so detrending G does not remove them. current G puts all the drift
#   of each cause in the period and the line through cohorts 1902-1997 at zero
#     line_core   line at zero over 1915-1995; line_mid: over 1930-1980
#     drift_half, drift_all   half / all of the drift d_k given to the cohorts
#                 (c - 1955). not HIV nor any |d| > 0.2: those are series that
#                 start at zero, a period fact
#   curvature index: sum over causes of share_k(c) x second difference of
#     C_k, summed twice over cohorts. second differences do not depend on the
#     lines, so neither does the index; it adds up over causes
# data and model (all causes refitted, G as now)
#     agegroup    births change fast around the boom, so the mean age inside
#                 a 5-year group moves: exposures weighted by the cause's own
#                 age slope over the WPP single ages
#     icd         step at the change to ICD-10, free linear + quadratic in age
#     period3     drift and period curvature free in ages 20-39, 40-59, 60-79,
#                 one cohort curve
# trend25_85      G as now, line fitted over cohorts 1925-1985
# contrast        fixed in advance and the same everywhere: mean of cohorts
#   1946-1964 minus the average of 1925-1943 and 1967-1985 (centres 21 years
#   on each side, so no line fitted to G changes it). SE from the joint errors
#   of 24. bounds: each cause gives between 0 and 1 of its drift to cohorts,
#   lowest and highest contrast found by switching causes one at a time
#   smoking: all the drift of lung cancer and respiratory to cohorts, rest 0
# all-cause drift  d_k = d_all + dev_k. a line common to every cause moves G by
#   that same line, so where d_all goes does not matter (checked below); only the
#   dev_k do. dev_lowest, dev_highest: the bounds with d_all kept common and
#   each cause giving between 0 and 1 of its dev_k to cohorts
# also null_*     all-cause model fitted to deaths WITHOUT cohort curvature (22),
#                 against what drift_all makes of the same deaths
# run     Rscript code/31_stress_tests.R    (after 14, 18, 22)
# output  output/tables/refine_stress{,_causes,_null,_contrast}.csv,
#         refine_drift_average.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R")
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; M0 <- detrend_matrix(xs)
runs <- fread("output/tables/disadv_cohorts.csv")[disadvantaged == TRUE]
cov <- fread("output/tables/who_coverage.csv"); icd10 <- cov[grepl("^10", list), .(y0 = min(from)), by = country]
w1 <- fread(paste0(dir_wpp, "WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz"), select = c("ISO3_code", "Time", "AgeGrpStart", "PopMale", "PopFemale"))[ISO3_code %in% who_iso3[unique(runs$country)] & Time %between% c(1979, 2019) & AgeGrpStart %between% c(20, 79)]
off_line <- function(x, v, sel) { b <- lm.fit(cbind(1, x[sel]), v[sel])$coefficients; v - b[1] - b[2] * x }
index2 <- function(D, C) { w <- D / rowSums(D); n <- nrow(C); d2 <- C[3:n, ] - 2 * C[2:(n - 1), ] + C[1:(n - 2), ]
  rbind(0, 0, apply(apply(w[2:(n - 1), ] * d2, 2, cumsum), 2, cumsum)) }
one_pop <- function(ct, sx) {
  source("code/joint_functions.R"); fk <- lapply(cs, function(k) fits[[paste(ct, sx, k, sep = "|")]]); d <- fk[[1]]$data; co <- d$year - d$age
  cv <- function(f, x = xs) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(x, f$spec$cohort_grid)]
  D <- cohort_sums(sapply(fk, function(f) f$data$fitted), co, xs); C <- sapply(fk, cv); dr <- sapply(fk, function(f) { v <- f$coef[f$block == "d"]; if (abs(v) > .2) 0 else v }); dr[cs == "hiv"] <- 0
  refit <- function(type) { ag <- sort(unique(d$age)); y0 <- icd10[country == ct, y0]; conv <- 0
    if (type == "agegroup") { p1 <- w1[ISO3_code == who_iso3[ct]]; p1 <- p1[, .(year = Time, age1 = AgeGrpStart, g = AgeGrpStart %/% 5 * 5 + 2, n = if (sx == "m") PopMale else PopFemale)] }
    r <- lapply(fk, function(f) { X <- apc_matrix(d$age, d$year, f$spec); bl <- attr(X, "block"); X <- unclass(X); pop <- d$pop
      if (type == "icd") { X <- cbind(X, outer((d$year >= y0) * 1, 0:2, function(s, q) s) * cbind(1, (d$age - 50) / 30, ((d$age - 50) / 30)^2)); bl <- c(bl, rep("step", 3)) }
      if (type == "period3") { b <- cut(d$age, c(0, 40, 60, 99), labels = FALSE); i <- bl %in% c("d", "P"); X <- cbind(X[, !i], do.call(cbind, lapply(1:3, function(z) X[, i] * (b == z)))); bl <- c(bl[!i], rep("P", 3 * sum(i))) }
      if (type == "agegroup") { A <- f$coef[f$block == "A"]; A <- pmax(A, max(A) - 12); sl <- c(A[2] - A[1], (A[3:length(A)] - A[1:(length(A) - 2)]) / 2, diff(tail(A, 2))) / 5
        q <- p1[, .(s = log(sum(n * exp(sl[match(g[1], ag)] * (age1 - g))) / sum(n))), by = .(year, g)]; pop <- pop * exp(q$s[match(paste(d$year, d$age), paste(q$year, q$g))]) }
      z <- suppressWarnings(glm.fit(X, f$data$deaths, offset = log(pop), family = poisson(), etastart = log(pmax(f$data$fitted, 1e-8)), control = glm.control(maxit = 200))); conv <<- conv + !z$converged
      b <- z$coefficients; b[is.na(b)] <- 0; list(mu = z$fitted.values, C = as.vector(f$bases$C %*% b[bl == "C"])[match(xs, f$spec$cohort_grid)]) })
    k <- kappa_of(cohort_sums(sapply(r, `[[`, "mu"), co, xs), sapply(r, `[[`, "C")); attr(k, "bad") <- conv; k }
  Cc <- apply(C, 2, function(v) off_line(xs, v, xs > 0)); lin <- outer(xs - 1955, dr)
  K <- list(current = kappa_of(D, C), line_core = kappa_of(D, Cc), line_mid = kappa_of(D, apply(C, 2, function(v) off_line(xs, v, xs %between% c(1930, 1980)))), drift_half = kappa_of(D, Cc + lin / 2), drift_all = kappa_of(D, Cc + lin),
            curvature_index = index2(D, C), agegroup = refit("agegroup"), icd = refit("icd"), period3 = refit("period3"))
  bad <- sapply(K, function(k) if (is.null(attr(k, "bad"))) 0 else attr(k, "bad"))
  stopifnot(max(abs(M0 %*% (index2(D, C) - index2(D, Cc + lin)))) < 1e-8)                                              # the index does not see the lines
  Kd <- lapply(K, function(k) M0 %*% k); Kd$trend25_85 <- apply(K$current, 2, function(v) off_line(xs, v, xs %between% c(1925, 1985)))
  rr <- runs[country == ct & sex == sx]
  ctr <- ((xs %in% 1946:1964) - ((xs %in% 1925:1943) + (xs %in% 1967:1985)) / 2) / 19; con <- function(k) sum(ctr * rowSums(k))
  V <- joint_cohort_vcov(fits, ct, sx, cs); Z <- psd_root(V$V) %*% matrix(rnorm(length(V$idx) * 400), length(V$idx)); BC <- lapply(seq_along(fk), function(j) apply(fk[[j]]$bases$C[match(xs, fk[[j]]$spec$cohort_grid), ], 2, function(v) off_line(xs, v, xs > 0)) %*% Z[V$idx == j, ])
  gf <- function(f, E = 0) kappa_of(D, Cc + E + lin * rep(f, each = length(xs))); seof <- function(f) sd(sapply(1:400, function(q) con(gf(f, sapply(BC, function(b) b[, q])))))
  best <- function(sg) { z <- lapply(c(0, 1), function(st) { f <- rep(st, length(cs)); v <- sg * con(gf(f)); repeat { u <- sapply(seq_along(cs), function(j) { g <- f; g[j] <- 1 - g[j]; sg * con(gf(g)) }); if (max(u) <= v + 1e-10) break; j <- which.max(u); f[j] <- 1 - f[j]; v <- u[j] }; list(v = v, f = f) }); z[[which.max(sapply(z, `[[`, "v"))]]$f }
  da <- { f <- fits[[paste(ct, sx, "all", sep = "|")]]; f$coef[f$block == "d"] }; lin0 <- lin; dev <- outer(xs - 1955, ifelse(dr == 0, 0, dr - da))
  stopifnot(max(abs(M0 %*% (rowSums(kappa_of(D, Cc + (xs - 1955) * da)) - rowSums(kappa_of(D, Cc))))) < 1e-8)
  F <- list(period = rep(0, length(cs)), smoking = (cs %in% c("lung_cancer", "respiratory")) * 1, half = rep(.5, length(cs)), cohort = rep(1, length(cs)), lowest = best(-1), highest = best(1))
  cn <- rbindlist(lapply(names(F), function(n) data.table(country = ct, sex = sx, drift = n, est = con(gf(F[[n]])), se = seof(F[[n]]))))
  lin <- dev; F2 <- list(dev_lowest = best(-1), dev_highest = best(1)); cn <- rbind(cn, rbindlist(lapply(names(F2), function(n) data.table(country = ct, sex = sx, drift = n, est = con(gf(F2[[n]])), se = seof(F2[[n]]))))); lin <- lin0
  cn <- rbind(cn, rbindlist(lapply(c("icd", "period3", "agegroup"), function(n) data.table(country = ct, sex = sx, drift = n, est = con(K[[n]]), se = NA_real_))))
  cn[, allcause_model := sum(ctr * cv(fits[[paste(ct, sx, "all", sep = "|")]]))]
  cau <- rbindlist(lapply(names(Kd), function(m) rbindlist(lapply(seq_len(nrow(rr)), function(i) data.table(id = rr$id[i], type = rr$type[i], method = m, cause = cs, est = colMeans(Kd[[m]][xs >= rr$first[i] & xs <= rr$last[i], ]))))))
  B <- sapply(fk, function(f) f$data$fitted * exp(-cv(f, co))); D0 <- cohort_sums(B, co, xs); fa <- fits[[paste(ct, sx, "all", sep = "|")]]; f0 <- apc_fit(data.table(age = d$age, year = d$year, pop = d$pop, deaths = rowSums(B)), fa$spec)
  nul <- data.table(country = ct, sex = sx, cohort = xs, allcause = as.vector(M0 %*% cv(f0)), drift_half = rowSums(M0 %*% kappa_of(D0, lin / 2)), drift_all = rowSums(M0 %*% kappa_of(D0, lin)))
  list(cau = cau, nul = nul, cn = cn, cur = rbindlist(lapply(names(Kd), function(m) data.table(country = ct, sex = sx, method = m, cohort = xs, y = rowSums(Kd[[m]])))), bad = data.table(country = ct, sex = sx, t(bad[c("agegroup", "icd", "period3")])))
}
out <- par_pops(unique(runs[, .(country, sex)]), one_pop, nw = 7, export = c("cs", "xs", "M0", "runs", "icd10", "w1", "off_line", "index2"))
g <- function(n) rbindlist(lapply(out, `[[`, n)); cau <- g("cau"); nul <- g("nul"); cur <- g("cur"); cn <- g("cn"); fwrite(cn, "output/tables/refine_stress_contrast.csv"); fwrite(cau, "output/tables/refine_stress_causes.csv"); fwrite(nul, "output/tables/refine_stress_null.csv"); fwrite(cur, "output/tables/refine_stress.csv")
options(width = 230); ms <- unique(cau$method)
say("fits that did not converge, of 16 causes"); print(g("bad"))
say("mean excess of each run (log points x 100), runs as detected on the current G")
print(dcast(cau[, .(e = round(100 * sum(est), 1)), by = .(id, type, method = factor(method, ms))], id + type ~ method, value.var = "e"), nrows = 40)
say("correlation of each curve with the current G, over cohorts"); print(dcast(merge(cur, cur[method == "current", .(country, sex, cohort, y0 = y)], by = c("country", "sex", "cohort"))[method != "current", .(r = round(cor(y, y0), 2)), by = .(country, sex, method)], country + sex ~ factor(method, ms), value.var = "r"))
say("no cohort curvature in any cause: all-cause model against the drift given to cohorts; mean over 1948-1964 and correlation")
print(nul[, .(allcause = round(100 * mean(allcause[cohort %in% 1948:1964]), 1), drift_half = round(100 * mean(drift_half[cohort %in% 1948:1964]), 1), drift_all = round(100 * mean(drift_all[cohort %in% 1948:1964]), 1), r = round(cor(allcause, drift_all), 2)), by = .(country, sex)])
say("cause shares of the positive contributions (%), three headline runs")
q <- cau[id %in% c("usa_m_1951_1966", "spain_m_1943_1976", "france_f_1947_1976") & method %in% c("current", "drift_half", "drift_all", "curvature_index", "icd", "period3")]; q[, sh := round(100 * pmax(est, 0) / sum(pmax(est, 0))), by = .(id, method)]
print(dcast(q, id + cause ~ factor(method, ms), value.var = "sh"), nrows = 60)
say("contrast 1946-1964 against 1925-1943 and 1967-1985 (log points x 100), by where the drift goes; SE in brackets")
cn[, l := ifelse(is.na(se), sprintf("%.1f", 100 * est), sprintf("%.1f (%.1f)", 100 * est, 100 * se))]; print(dcast(cn, country + sex + round(100 * allcause_model, 1) ~ factor(drift, unique(cn$drift)), value.var = "l"))
say("contrast above zero (one-sided 5 %) wherever the drift goes:"); print(cn[drift == "lowest" & est > 1.645 * se, paste(country, sex)])

say("the same with the all-cause drift common to all causes:"); print(cn[drift == "dev_lowest" & est > 1.645 * se, paste(country, sex)])

# is the all-cause drift the average of the cause drifts? weights = deaths; HIV and |d| > 0.2 left out
fits <- readRDS("data_inter/fits_who.rds"); av <- unique(runs[, .(country, sex)])[, { z <- lapply(cs, function(k) fits[[paste(country, sex, k, sep = "|")]]); dk <- vapply(z, function(f) f$coef[f$block == "d"], 1); w <- vapply(z, function(f) sum(f$data$deaths), 1)
  ok <- cs != "hiv" & abs(dk) <= .2; fa <- fits[[paste(country, sex, "all", sep = "|")]]; .(all_cause = fa$coef[fa$block == "d"], average = sum((w * dk)[ok]) / sum(w[ok])) }, by = .(country, sex)]
fwrite(av, "output/tables/refine_drift_average.csv"); say("all-cause drift against the death-weighted average of the cause drifts (% a year)"); print(av[, .(country, sex, all_cause = round(100 * all_cause, 2), average = round(100 * average, 2))])
say("mean and largest gap:", round(100 * av[, mean(abs(average - all_cause))], 2), round(100 * av[, max(abs(average - all_cause))], 2))

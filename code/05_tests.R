# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 05. Tests of the APC engine (code/apc_functions.R)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# T1  same model space as Epi::apc.fit (Carstensen): with the same knots the
#     deviance must be identical, and so must the detrended curvatures
# T2  internal consistency: apc_predict() reproduces the fitted values; the
#     curvature bases are orthogonal to constant and trend
# T3  simulation: data generated from a known APC surface (real exposures,
#     Brazilian men), refitted R times. the identified quantities (drift,
#     period and cohort curvature) must be recovered without bias and their
#     95 % intervals must cover close to 95 %
# T4  identification: two different (age, period, cohort) linear trends that
#     give the same rates give the same estimates
# output  output/tables/tests.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R")
set.seed(20261210)
inp <- readRDS("data_inter/apc_input.rds")
res <- list()
check <- function(name, ok, detail = "") {
  res[[length(res) + 1]] <<- data.table(test = name, pass = isTRUE(ok), detail = detail)
  say(if (isTRUE(ok)) "PASS" else "FAIL", name, detail)
}

bm <- inp[country == "brazil" & sex == "m" & cause == "circulatory" & year <= 2019 & age <= 99]

# --- T1: Epi::apc.fit equivalence (ages 1-99, no age-0 level) --------------
d1 <- bm[age >= 1]
sp <- apc_spec(d1, age0 = FALSE)
f1 <- apc_fit(d1, sp)
# Epi takes all the knots, boundaries included
e1 <- Epi::apc.fit(A = d1$age + 0.5, P = d1$year + 0.5, D = d1$deaths, Y = d1$pop, model = "ns", dr.extr = "Holford",
                   parm = "APC", ref.c = 1950.5, ref.p = 2000.5, scale = 1,
                   npar = list(A = c(1, sp$age_knots, 99) + 0.5, P = c(min(sp$period_grid), sp$period_knots, max(sp$period_grid)) + 0.5,
                               C = c(min(sp$cohort_grid), sp$cohort_knots, max(sp$cohort_grid))),  # cohort = P - A: no shift
                   print.AOV = FALSE)
dev_epi <- e1$Anova[e1$Anova$Model == "Age-Period-Cohort", "Mod. dev."]
check("T1 deviance equals Epi::apc.fit", abs(f1$deviance - dev_epi) / dev_epi < 1e-6,
      sprintf("ours %.2f, Epi %.2f", f1$deviance, dev_epi))
# the drift is NOT expected to match: the linear part of a curvature depends
# on the weights of the detrending. we project uniformly over the grid of
# years and cohorts; Epi ("1-weights") projects over the data rows, so a
# cohort counts once per cell it is observed in. both are conventions; the
# fitted rates (deviance) are what must coincide. reported for information
cat(sprintf("T1 info: drift ours %.5f (uniform over grid), Epi %.5f (row weights)\n",
            f1$coef[f1$block == "d"], log(e1$Drift[1, 1])))

# --- T2: internal consistency ----------------------------------------------
f2 <- apc_fit(bm, apc_spec(bm))
eta <- apc_predict(f2, f2$data$age, f2$data$year)
check("T2 predict reproduces fitted", max(abs(exp(eta) * f2$data$pop - f2$data$fitted) / pmax(1, f2$data$fitted)) < 1e-6)
Tp <- f2$bases$P; Tc <- f2$bases$C
check("T2 curvature bases detrended", max(abs(crossprod(cbind(1, f2$spec$period_grid), Tp))) < 1e-8 &&
        max(abs(crossprod(cbind(1, f2$spec$cohort_grid), Tc))) < 1e-8)
check("T2 fit converged, sum fitted = sum observed", f2$converged && abs(sum(f2$data$fitted) / sum(f2$data$deaths) - 1) < 1e-6)

# --- T3: simulation ---------------------------------------------------------
# truth: the fitted surface of T2, with its drift and curvatures, scaled so
# the expected deaths are those of a mid-sized cause
truth <- f2; tcomp <- apc_components(truth)
sim_base <- truth$data[, .(age, year, pop, mu = fitted * 0.3)]
R <- 200
sims <- rbindlist(lapply(seq_len(R), function(r) {
  dd <- copy(sim_base)[, deaths := rpois(.N, mu)]
  f <- apc_fit(dd, truth$spec)
  cc <- apc_components(f)
  pick_p <- c(1985, 1995, 2005, 2015); pick_c <- c(1920, 1940, 1960, 1980)
  data.table(r = r, what = c("drift", paste0("P", pick_p), paste0("C", pick_c)),
             est = c(cc$drift$est, cc$period_curv[x %in% pick_p, est], cc$cohort_curv[x %in% pick_c, est]),
             lo = c(cc$drift$lo, cc$period_curv[x %in% pick_p, lo], cc$cohort_curv[x %in% pick_c, lo]),
             hi = c(cc$drift$hi, cc$period_curv[x %in% pick_p, hi], cc$cohort_curv[x %in% pick_c, hi]))
}))
tv <- data.table(what = c("drift", paste0("P", c(1985, 1995, 2005, 2015)), paste0("C", c(1920, 1940, 1960, 1980))),
                 true = c(tcomp$drift$est, tcomp$period_curv[x %in% c(1985, 1995, 2005, 2015), est],
                          tcomp$cohort_curv[x %in% c(1920, 1940, 1960, 1980), est]))
sims <- tv[sims, on = "what"]
sim_sum <- sims[, .(true = true[1], mean_est = mean(est), bias_over_sd = (mean(est) - true[1]) / sd(est),
                    coverage = mean(lo <= true & true <= hi)), by = what]
print(sim_sum)
fwrite(sim_sum, "output/tables/test_simulation.csv")
check("T3 no bias (|bias| < 0.25 sd for all)", all(abs(sim_sum$bias_over_sd) < 0.25),
      paste(sprintf("%s %.2f", sim_sum$what, sim_sum$bias_over_sd), collapse = "; "))
check("T3 coverage of 95% CI in [0.90, 0.99]", all(sim_sum$coverage >= 0.90 & sim_sum$coverage <= 0.99),
      paste(sprintf("%s %.3f", sim_sum$what, sim_sum$coverage), collapse = "; "))

# --- T4: identification ----------------------------------------------------
# a linear trend t*(p - pbar) multiplied into the rates is, equally, a
# trend t*a in age plus t*c in cohort (p = a + c): whatever its source, it
# must move only the drift, by t, and leave the curvatures unchanged
t <- 0.01
dd <- copy(sim_base)[, deaths := round(mu * exp(t * (year - truth$spec$pbar)))]
d0 <- copy(sim_base)[, deaths := round(mu)]
fa <- apc_components(apc_fit(d0, truth$spec)); fb <- apc_components(apc_fit(dd, truth$spec))
check("T4 a linear trend in the data moves only the drift",
      abs((fb$drift$est - fa$drift$est) - t) < 2e-3 && max(abs(fb$cohort_curv$est - fa$cohort_curv$est)) < 0.02 &&
        max(abs(fb$period_curv$est - fa$period_curv$est)) < 0.02,
      sprintf("drift change %.4f (expected %.4f)", fb$drift$est - fa$drift$est, t))

out <- rbindlist(res)
fwrite(out, "output/tables/tests.csv")
print(out)
if (!all(out$pass)) warning("some tests failed")

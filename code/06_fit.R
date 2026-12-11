# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 06. Fit the cause-specific APC models: country x sex x cause
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# window  Brazil 1979-2019, Mexico 1990-2019 (2020+ left out: COVID-19 is a
#         period shock that would dominate the period curvature; it is
#         used in 08 as an out-of-sample check), ages 0-99
# causes  the 12 groups of 00_setup.R except covid, plus "all"
# output  output/fits/components.csv   (age_cs, age_long, period,
#                                        period_curv, cohort_curv, drift)
#         output/fits/anova.csv, output/fits/tests_cohort_period.csv
#         output/fits/fit_summary.csv  (deviance, phi, drift)
#         output/fits/coherence.csv    (sum of causes vs all-cause)
#         data_inter/fits.rds          (the fitted objects)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R")
inp <- readRDS("data_inter/apc_input.rds")
win <- list(brazil = 1979:2019, mexico = 1990:2019)
cs <- c("all", setdiff(causes, "covid"))
grid <- CJ(country = names(win), sex = c("m", "f"), cause = cs, sorted = FALSE)

fits <- list(); comps <- list(); anovas <- list(); tests <- list(); summ <- list()
for (i in seq_len(nrow(grid))) {
  g <- grid[i]
  dt <- inp[country == g$country & sex == g$sex & cause == g$cause & year %in% win[[g$country]] & age <= 99]
  sp <- apc_spec(dt)
  f <- apc_fit(dt, sp)
  av <- apc_anova(dt, sp)
  cc <- apc_components(f)
  key <- paste(g$country, g$sex, g$cause, sep = "|")
  fits[[key]] <- f
  comps[[key]] <- rbindlist(lapply(names(cc), function(n) cbind(component = n, x = if ("x" %in% names(cc[[n]])) cc[[n]]$x else NA_real_,
                                                                  cc[[n]][, .(est, se, lo, hi)])))[, `:=`(country = g$country, sex = g$sex, cause = g$cause)]
  anovas[[key]] <- av$table[, `:=`(country = g$country, sex = g$sex, cause = g$cause)]
  tests[[key]] <- av$tests[, `:=`(country = g$country, sex = g$sex, cause = g$cause)]
  summ[[key]] <- data.table(country = g$country, sex = g$sex, cause = g$cause, deaths = sum(dt$deaths), n = f$n, rank = f$rank,
                            deviance = f$deviance, df = f$df_resid, phi = f$phi, drift = cc$drift$est, drift_se = cc$drift$se,
                            n_knots_p = length(sp$period_knots), n_knots_c = length(sp$cohort_knots), converged = f$converged)
  say(key, "| deaths", round(sum(dt$deaths)), "| phi", round(f$phi, 2), "| drift %/yr", round(100 * cc$drift$est, 2),
      "| p cohort|AP", signif(av$tests[test == "cohort_given_AP", p_value], 2),
      "| p period|AC", signif(av$tests[test == "period_given_AC", p_value], 2))
}
fwrite(rbindlist(comps), "output/fits/components.csv")
fwrite(rbindlist(anovas), "output/fits/anova.csv")
fwrite(rbindlist(tests), "output/fits/tests_cohort_period.csv")
fwrite(rbindlist(summ), "output/fits/fit_summary.csv")
saveRDS(fits, "data_inter/fits.rds")

# coherence: the cause-specific models are fitted separately; their fitted
# deaths summed over causes vs the observed and the all-cause fitted deaths
coh <- rbindlist(lapply(names(fits), function(k) {
  p <- strsplit(k, "|", fixed = TRUE)[[1]]
  fits[[k]]$data[, .(country = p[1], sex = p[2], cause = p[3], year, age, deaths, fitted)]
}))
coh[, ag := cut(age, c(-1, 0, 4, 14, 29, 44, 64, 79, 99), labels = c("0", "1-4", "5-14", "15-29", "30-44", "45-64", "65-79", "80-99"))]
coherence <- merge(coh[cause != "all", .(obs = sum(deaths), sum_causes = sum(fitted)), by = .(country, sex, year, ag)],
                   coh[cause == "all", .(all_cause_fit = sum(fitted)), by = .(country, sex, year, ag)])
coherence[, `:=`(err_sum_causes = sum_causes / obs - 1, err_all_cause = all_cause_fit / obs - 1)]
fwrite(coherence, "output/fits/coherence.csv")
print(coherence[, .(mean_abs_err_sum_causes = round(100 * mean(abs(err_sum_causes)), 2),
                    mean_abs_err_all_cause = round(100 * mean(abs(err_all_cause)), 2)), by = .(country, sex, ag)])

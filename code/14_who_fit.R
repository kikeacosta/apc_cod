# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 14. Fit the cause-specific APC models for the WHO countries: country x sex
#     x cause, 5-year age groups
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# model   apc_functions.R, as in 06, with the grouped-age set-up of variant
#         G84 of 10_sensitivity_age5.R:
#           ages 20-24, ..., 75-79 (window who_age_lim of 00_setup.R;
#           WHO_AGES=0-84 refits on 0, 1-4, ..., 80-84, suffix "_a0_84");
#           age effect one level per group (age_basis "factor");
#           each group placed at its lower bound + 2 (0 -> 0, 1-4 -> 2,
#           5-9 -> 7, ..., 80-84 -> 82) so the cohort index stays integer
#         period and cohort knots: apc_spec() defaults
# window  each country's first year to 2019 (2020+ left out: COVID-19),
#         usa/france/uk/italy/canada/netherlands/belgium 1979, spain 1980,
#         colombia 1984
#         sensitivity (crisis years in): Rscript code/14_who_fit.R 2024 fits
#         to each country's last year (2022-2024); COVID-19 deaths (U07.1,
#         U07.2, U09, U10) are then added to respiratory, as a separate cause
#         with no deaths before 2020 cannot be fitted. outputs get "_to2024"
# causes  who_causes of 00_setup.R (lung cancer and liver split out) except
#         covid, plus "all"
# NB      the ICD-9 -> ICD-10 switch (1997-2003 by country) is a step in
#         some causes (infectious x1.5, respiratory x0.8); the period
#         curvature absorbs it, smoothed by the spline. UK homicide in
#         ICD-10 years is incomplete (deaths awaiting inquest coded
#         undetermined) and should not be interpreted
#         Rscript code/14_who_fit.R 2019 australia,hungary fits only those
#         countries and keeps the other rows of the existing outputs
# output  output/fits_who/components.csv, anova.csv, tests_cohort_period.csv,
#         fit_summary.csv, coherence.csv; data_inter/fits_who.rds (+ sfx)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R")
args <- commandArgs(TRUE); end <- if (length(args)) as.integer(args[1]) else 2019L
sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_age_sfx)
out_dir <- paste0("output/fits_who", sfx, "/")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
inp <- readRDS("data_inter/apc_input_who.rds")[age >= who_age_lim[1] & age < who_age_lim[2] & year <= end]
if (end > 2019L) {
  inp[cause == "covid", cause := "respiratory"]
  inp <- inp[, .(deaths = sum(deaths)), by = .(country, sex, cause, year, age, pop)]
}
stopifnot(inp[, .N, by = .(country, sex, cause, year, age)][, all(N == 1)])
say("window end", end, "| last year:", paste(inp[, .(y = max(year)), by = country][, paste(country, y)], collapse = ", "))
inp[, age := fifelse(age == 0L, 0L, fifelse(age == 1L, 2L, age + 2L))]
cs <- c("all", setdiff(who_causes, "covid"))
only <- if (length(args) > 1) strsplit(args[2], ",")[[1]] else names(who_iso3); stopifnot(only %in% names(who_iso3))
grid <- CJ(country = only, sex = c("m", "f"), cause = cs, sorted = FALSE)

fits <- list(); comps <- list(); anovas <- list(); tests <- list(); summ <- list()
for (i in seq_len(nrow(grid))) {
  g <- grid[i]
  dt <- inp[country == g$country & sex == g$sex & cause == g$cause, .(year, age, deaths, pop)]
  if (sum(dt$deaths) == 0) {
    # no deaths in any year (overdose in Russia and Ukraine, whose condensed
    # lists do not separate it): a zero placeholder built on the all-cause fit
    # of the same country and sex (grid order puts "all" first), so that the
    # decompositions (16-21) see Dk = 0 and kappa = 0; no components, tests or
    # summary row
    f0 <- fits[[paste(g$country, g$sex, "all", sep = "|")]]
    f0$data <- copy(f0$data)[, `:=`(deaths = 0, fitted = 0)]
    f0$coef[] <- 0; f0$vcov[] <- 0; f0$phi <- NA_real_; f0$zero <- TRUE
    fits[[paste(g$country, g$sex, g$cause, sep = "|")]] <- f0
    say(paste(g$country, g$sex, g$cause, sep = "|"), "| no deaths: zero placeholder")
    next
  }
  sp <- apc_spec(dt, age_basis = "factor")
  f <- apc_fit(dt, sp)
  av <- apc_anova(dt, sp)
  cc <- apc_components(f)
  key <- paste(g$country, g$sex, g$cause, sep = "|")
  fits[[key]] <- f
  comps[[key]] <- rbindlist(lapply(names(cc), function(n) cbind(component = n, x = if ("x" %in% names(cc[[n]])) cc[[n]]$x else NA_real_,
                                                                  cc[[n]][, .(est, se, lo, hi)])))[, `:=`(country = g$country, sex = g$sex, cause = g$cause)]
  anovas[[key]] <- av$table[, `:=`(country = g$country, sex = g$sex, cause = g$cause)]
  tests[[key]] <- av$tests[, `:=`(country = g$country, sex = g$sex, cause = g$cause)]
  summ[[key]] <- data.table(country = g$country, sex = g$sex, cause = g$cause, years = paste(range(dt$year), collapse = "-"),
                            deaths = sum(dt$deaths), n = f$n, rank = f$rank, deviance = f$deviance, df = f$df_resid, phi = f$phi,
                            drift = cc$drift$est, drift_se = cc$drift$se,
                            n_knots_p = length(sp$period_knots), n_knots_c = length(sp$cohort_knots), converged = f$converged)
  say(key, "| deaths", round(sum(dt$deaths)), "| phi", round(f$phi, 2), "| drift %/yr", round(100 * cc$drift$est, 2),
      "| p cohort|AP", signif(av$tests[test == "cohort_given_AP", p_value], 2),
      "| p period|AC", signif(av$tests[test == "period_given_AC", p_value], 2))
}
all_new <- setequal(only, names(who_iso3))
keep <- function(f, new) if (all_new) new else rbind(fread(paste0(out_dir, f))[!country %in% only], new)
# ages back to the lower bound of the group in the age components
comps <- rbindlist(comps)
comps[component %in% c("age_cs", "age_long"), x := fifelse(x == 0, 0, fifelse(x == 2, 1, x - 2))]
comps <- keep("components.csv", comps); fwrite(comps, paste0(out_dir, "components.csv"))
fwrite(keep("anova.csv", rbindlist(anovas)), paste0(out_dir, "anova.csv"))
fwrite(keep("tests_cohort_period.csv", rbindlist(tests)), paste0(out_dir, "tests_cohort_period.csv"))
fwrite(keep("fit_summary.csv", rbindlist(summ)), paste0(out_dir, "fit_summary.csv"))
if (!all_new) { old <- readRDS(paste0("data_inter/fits_who", sfx, ".rds")); fits <- c(old[!sub("\\|.*", "", names(old)) %in% only], fits) }
saveRDS(fits, paste0("data_inter/fits_who", sfx, ".rds"))

# coherence: fitted deaths summed over the cause models vs observed and vs
# the all-cause model (age index of the fits: 0, 2, 7, ..., 82)
coh <- rbindlist(lapply(names(fits), function(k) {
  p <- strsplit(k, "|", fixed = TRUE)[[1]]
  fits[[k]]$data[, .(country = p[1], sex = p[2], cause = p[3], year, age, deaths, fitted)]
}))
coh[, ag := cut(age, c(-1, 0, 4, 14, 29, 44, 64, 84), labels = c("0", "1-4", "5-14", "15-29", "30-44", "45-64", "65-84"))]
coherence <- merge(coh[cause != "all", .(obs = sum(deaths), sum_causes = sum(fitted)), by = .(country, sex, year, ag)],
                   coh[cause == "all", .(all_cause_fit = sum(fitted)), by = .(country, sex, year, ag)])
coherence[, `:=`(err_sum_causes = sum_causes / obs - 1, err_all_cause = all_cause_fit / obs - 1)]
fwrite(coherence, paste0(out_dir, "coherence.csv"))
print(coherence[, .(mae_sum_causes = round(100 * mean(abs(err_sum_causes)), 2),
                    mae_all_cause = round(100 * mean(abs(err_all_cause)), 2)), by = .(country, sex)])

s <- rbindlist(summ)
say("fits", nrow(s), "| not converged", sum(!s$converged))
print(dcast(s, cause ~ country + sex, value.var = "drift", fun.aggregate = function(v) round(100 * v, 2), fill = NA))
t <- rbindlist(tests)
print(dcast(t[test %in% c("cohort_given_AP", "period_given_AC")], test ~ ., value.var = "p_value",
            fun.aggregate = function(p) sprintf("%d of %d with p < 0.01", sum(p < 0.01), length(p))))

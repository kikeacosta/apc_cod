# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 10. Sensitivity: 5-year age groups (the WHO Mortality Database format)
#     against single years of age, same deaths and exposures
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# variants (all with single calendar years, as in the WHO data):
#   S99  single ages 0-99                       (the main fits of 06)
#   G99  age groups 0, 1-4, 5-9, ..., 95-99
#   S84  single ages 0-84
#   G84  age groups 0, 1-4, ..., 80-84: the usual WHO practice when the
#        last group is open (85+ or 95+), which leaves it out
# S vs G isolates the grouping; 99 vs 84 the truncation.
# grouped data: the age effect is one level per group (no spline needed);
# each group is placed at its lower bound + 2 (0 -> 0, 1-4 -> 2, 5-9 -> 7):
# with person-years centred at mid-year, a group's mean age is low + 2.5
# and its mean cohort year - low - 2, so the cohort index stays an integer.
# a 5-year age group in one calendar year mixes 6 birth cohorts: the cohort
# effect is identified from overlapping diagonals.
# period and cohort knots are those of S99 (cohort knots outside a
# variant's cohort range dropped), so only the data change.
# comparison with S99, per country x sex x cause:
#   drift difference; period and cohort curvature: correlation, RMS
#   difference and RMS difference / SD of the S99 curve ("relative
#   distortion"), cohorts 1920-1995 (84: 1935-1995 also inside) and all years;
#   and the decomposition of the all-cause cohort curvature (8 groups)
# output  output/tables/sens_age5_components.csv, sens_age5_compare.csv,
#         sens_age5_decomp.csv; data_inter/fits_sens_age5.rds. figures: 11
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
options(datatable.print.nrows = 500, width = 200)
inp <- readRDS("data_inter/apc_input.rds")
win <- list(brazil = 1979:2019, mexico = 1990:2019)
cs <- setdiff(causes, "covid")
grid <- CJ(country = names(win), sex = c("m", "f"), cause = c("all", cs), sorted = FALSE)

group5 <- function(a) fifelse(a == 0, 0L, fifelse(a <= 4, 2L, a %/% 5 * 5L + 2L))
make_data <- function(dt, v) {
  top <- if (grepl("99", v)) 99 else 84
  dt <- dt[age <= top]
  if (startsWith(v, "G")) dt <- dt[, .(deaths = sum(deaths), pop = sum(pop)), by = .(year, age = group5(age))]
  dt[]
}

variants <- c("S99", "G99", "S84", "G84")
fits <- setNames(lapply(variants, function(v) list()), variants)
for (i in seq_len(nrow(grid))) {
  g <- grid[i]
  base <- inp[country == g$country & sex == g$sex & cause == g$cause & year %in% win[[g$country]]]
  sp0 <- apc_spec(base[age <= 99])
  for (v in variants) {
    dt <- make_data(base, v)
    sp <- apc_spec(dt, age_basis = if (startsWith(v, "G")) "factor" else "ns")
    sp$period_knots <- sp0$period_knots
    sp$cohort_knots <- sp0$cohort_knots[sp0$cohort_knots > min(sp$cohort_grid) & sp0$cohort_knots < max(sp$cohort_grid)]
    fits[[v]][[paste(g$country, g$sex, g$cause, sep = "|")]] <- apc_fit(dt, sp)
  }
  say(g$country, g$sex, g$cause)
}

saveRDS(fits, "data_inter/fits_sens_age5.rds")

# --- components and comparison --------------------------------------------
comp <- rbindlist(lapply(variants, function(v) rbindlist(lapply(names(fits[[v]]), function(k) {
  p <- strsplit(k, "|", fixed = TRUE)[[1]]; cc <- apc_components(fits[[v]][[k]])
  rbind(cc$period_curv[, .(component = "period_curv", x, est, se)], cc$cohort_curv[, .(component = "cohort_curv", x, est, se)],
        cc$drift[, .(component = "drift", x = NA_real_, est, se)])[, `:=`(variant = v, country = p[1], sex = p[2], cause = p[3])]
}))))
fwrite(comp, "output/tables/sens_age5_components.csv")

ref <- comp[variant == "S99", .(component, x, country, sex, cause, ref = est, ref_se = se)]
cmp <- ref[comp[variant != "S99"], on = .(component, x, country, sex, cause)]
win_c <- c(1935, 1995) # cohorts seen at many ages in all four variants (84: from 1935)
cmp <- cmp[component != "cohort_curv" | x %between% win_c]
# the variants have different cohort grids (0-84 is shorter) and so a
# different linear part removed: re-detrend both curves over the same
# comparison window, or a difference of convention would count as distortion
setorder(cmp, variant, component, country, sex, cause, x)
cmp[component != "drift", `:=`(est = detrend(x, est), ref = detrend(x, ref)), by = .(variant, component, country, sex, cause)]
summ <- cmp[, .(n = .N, cor = if (.N > 2) cor(est, ref) else NA_real_, rms_diff = sqrt(mean((est - ref)^2)),
                max_abs_diff = max(abs(est - ref)), sd_ref = if (.N > 2) sd(ref) else NA_real_,
                mean_ref_se = mean(ref_se)), by = .(variant, component, country, sex, cause)]
summ[, rel_distortion := rms_diff / sd_ref]
# diff in units of the S99 standard error: is the change bigger than the noise?
summ[, diff_over_se := rms_diff / mean_ref_se]
fwrite(summ, "output/tables/sens_age5_compare.csv")
print(dcast(summ[component == "cohort_curv"], country + sex + cause ~ variant, value.var = "rel_distortion",
            fun.aggregate = function(v) round(v, 2)))
print(dcast(summ[component == "period_curv"], country + sex + cause ~ variant, value.var = "rel_distortion",
            fun.aggregate = function(v) round(v, 2)))
print(dcast(summ[component == "drift"], country + sex + cause ~ variant, value.var = "rms_diff",
            fun.aggregate = function(v) round(100 * v, 2)))

# --- decomposition of the all-cause cohort curvature, by variant -----------
dec <- rbindlist(lapply(variants, function(v) rbindlist(lapply(names(win), function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  d <- decompose_apc(fits[[v]], ctry, sx, cs, "cohort", window = win_c)
  d$by_cause[, .(kappa_dt = sum(kappa_dt)), by = .(country, sex, x, group = cause_group8[cause])][, variant := v]
}))))))
fwrite(dec, "output/tables/sens_age5_decomp.csv")
dc <- dec[variant == "S99", .(country, sex, x, group, ref = kappa_dt)][dec[variant != "S99"], on = .(country, sex, x, group)]
print(dc[, .(rms_diff = round(sqrt(mean((kappa_dt - ref)^2)), 4), sd_ref = round(sd(ref), 4), cor = round(cor(kappa_dt, ref), 3)),
         by = .(variant, country, sex, group)][order(variant, country, sex, group)])

say("sensitivity done; figures: code/11_sensitivity_figures.R")

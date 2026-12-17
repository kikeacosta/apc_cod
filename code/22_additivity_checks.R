# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 22. Three checks of the additive (log-linear) APC structure, WHO countries
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# (1) composition curvature. Every cause model keeps its age, drift and
#     period curvature but loses its cohort curvature; their fitted deaths
#     are summed and the all-cause APC model (same specification as 14) is
#     refitted to them. Its cohort curvature (detrended 1915-1995), C_comp,
#     is what the all-cause model shows when no cause has a cohort pattern:
#     the log of a sum of causes with different drifts and age profiles is
#     not additive in age, period and cohort. C_all - C_comp is the part of
#     the all-cause curvature the cause models' cohort effects account for;
#     G (decompose_apc) is the same quantity built directly. This is why
#     18-21 detect the disadvantaged cohorts on G (00_setup: who_target)
# (2) age-window stability. Under the additive model a cohort's curvature
#     is the same at every age. All-cause and selected cause models are
#     refitted on ages 20-49 and on 50-79 separately and the detrended
#     cohort curvatures compared over the cohorts seen in both windows
#     (about 1932-1967): correlation and the SD of each curve. Low
#     correlation or very different amplitude = age-specific period (or
#     cohort) change that the additive model expresses as cohort curvature
# (3) cross-cause residual correlation. The G draws treat the cause models as
#     independent; residuals summed by year and by cohort test that
#     (R = Var of the summed errors / sum of their variances)
# run     Rscript code/22_additivity_checks.R    (fits of 14, to 2019)
# output  output/tables/additivity_composition<sfx>.csv (curves),
#         additivity_composition_summary<sfx>.csv,
#         additivity_agewindow<sfx>.csv, additivity_crosscause{,_pairs}<sfx>.csv;
#         figures/additivity_composition<sfx>.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
stopifnot(identical(who_age_lim, c(20L, 80L)))
sfx <- who_ctry_sfx
fits <- readRDS("data_inter/fits_who.rds")
cs <- setdiff(who_causes, "covid"); xs_core <- 1915:1995
ctrys <- who_core_ctrys(fits, who_ctrys, xs_core)
curv_of <- function(f, xs) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(xs, f$spec$cohort_grid)]

# ---- (1) composition curvature ---------------------------------------------------------
comp <- rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  d0 <- rbindlist(lapply(cs, function(k) {
    f <- fits[[paste(ctry, sx, k, sep = "|")]]
    C <- as.vector(f$bases$C %*% f$coef[f$block == "C"])
    f$data[, .(year, age, pop, d0 = fitted * exp(-C[match(year - age, f$spec$cohort_grid)]))]
  }))[, .(deaths = sum(d0)), by = .(year, age, pop)]
  fa <- fits[[paste(ctry, sx, "all", sep = "|")]]
  f0 <- apc_fit(d0, fa$spec)
  G <- decompose_apc(fits, ctry, sx, cs, "cohort", window = range(xs_core))$total
  data.table(country = ctry, sex = sx, x = xs_core, C_all = detrend(xs_core, curv_of(fa, xs_core)),
             C_comp = detrend(xs_core, curv_of(f0, xs_core)), G_dt = G$G_dt[match(xs_core, G$x)])
}))))
comp[, C_net := C_all - C_comp]
fwrite(comp, paste0("output/tables/additivity_composition", sfx, ".csv"))
cs_sum <- comp[, .(sd_all = sd(C_all), sd_comp = sd(C_comp), cor_all_comp = cor(C_all, C_comp),
                   cor_net_G = cor(C_net, G_dt), cor_all_G = cor(C_all, G_dt),
                   comp_1915 = C_comp[x == 1915], comp_1955 = C_comp[x == 1955], comp_1995 = C_comp[x == 1995]), by = .(country, sex)]
fwrite(cs_sum, paste0("output/tables/additivity_composition_summary", sfx, ".csv"))
say("composition curvature of the all-cause model (log points)")
print(cs_sum[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)], nrows = 50)

# ---- (2) age-window stability ------------------------------------------------------------
inp <- readRDS("data_inter/apc_input_who.rds")[age >= 20 & age < 80 & year <= 2019]
inp[, age := age + 2L]                         # coded ages, as 14
causes2 <- c("all", "circulatory", "lung_cancer", "other_neoplasms", "respiratory", "suicide")
win <- rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) rbindlist(lapply(causes2, function(k) {
  d <- inp[country == ctry & sex == sx & cause == k, .(year, age, deaths, pop)]
  if (sum(d$deaths) == 0) return(NULL)
  fy <- apc_fit(d[age < 50], apc_spec(d[age < 50], age_basis = "factor"))
  fo <- apc_fit(d[age >= 50], apc_spec(d[age >= 50], age_basis = "factor"))
  xs <- intersect(fy$data[, unique(year - age)], fo$data[, unique(year - age)])
  xs <- sort(xs)[-c(1:2, length(xs) - 0:1)]    # drop the 2 cohorts at each end (seen in a corner only)
  y <- detrend(xs, curv_of(fy, xs)); o <- detrend(xs, curv_of(fo, xs))
  data.table(country = ctry, sex = sx, cause = k, cohorts = paste(range(xs), collapse = "-"),
             cor = cor(y, o), sd_20_49 = sd(y), sd_50_79 = sd(o), rmse = sqrt(mean((y - o)^2)))
}))))))
fwrite(win, paste0("output/tables/additivity_agewindow", sfx, ".csv"))
say("age-window stability of the cohort curvature (20-49 vs 50-79)")
print(win[, .(country, sex, cause, cohorts, cor = round(cor, 2), sd_20_49 = round(100 * sd_20_49, 1), sd_50_79 = round(100 * sd_50_79, 1))], nrows = 200)
print(win[, .(median_cor = round(median(cor), 2), n_cor_below_0.5 = sum(cor < 0.5), n = .N,
              median_sd_ratio = round(median(pmax(sd_20_49, sd_50_79) / pmin(sd_20_49, sd_50_79)), 1)), by = cause])

# ---- (3) residual correlation across causes ----------------------------------------------
# e_k = observed - fitted deaths of cause k, summed over a year or a cohort.
# R = Var(sum_k e_k) / sum_k Var(e_k): 1 if the cause models' errors are
# independent (as the G draws of decomp_functions assume), < 1 if deaths move
# between causes (coding transfers), > 1 if shocks are shared. sqrt(R) by
# cohort approximates how much the SEs of G are understated
res <- rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) rbindlist(lapply(cs, function(k) {
  f <- fits[[paste(ctry, sx, k, sep = "|")]]
  if (is.null(f) || isTRUE(f$zero)) return(NULL)
  f$data[, .(country = ctry, sex = sx, cause = k, year, cohort = year - age, e = deaths - fitted, fitted)]
}))))))
xc <- rbindlist(lapply(c("year", "cohort"), function(by) {
  agg <- res[, .(e = sum(e), fit = sum(fitted)), by = c("country", "sex", "cause", by)]
  agg[, .(by = by, R = var(tapply(e, get(by), sum)) / sum(tapply(e, cause, var))), by = .(country, sex)]
}))
xp <- rbindlist(lapply(c("year", "cohort"), function(by) {
  agg <- res[, .(z = sum(e) / sqrt(sum(fitted))), by = c("country", "sex", "cause", by)]
  agg[, {w <- dcast(.SD, as.formula(paste(by, "~ cause")), value.var = "z"); m <- as.matrix(w[, -1])
         m <- m[, colSums(!is.na(m)) > 5, drop = FALSE]; cc <- cor(m, use = "pairwise.complete.obs")
         cc[upper.tri(cc, TRUE)] <- NA; d <- as.data.table(as.table(cc))[!is.na(N)]
         setnames(d, c("cause1", "cause2", "r")); d[, by := by]}, by = .(country, sex)]
}))
fwrite(xc, paste0("output/tables/additivity_crosscause", sfx, ".csv"))
fwrite(xp, paste0("output/tables/additivity_crosscause_pairs", sfx, ".csv"))
say("residual correlation across causes: R = Var(sum) / sum of Var (1 = independent)")
print(dcast(xc, country + sex ~ by, value.var = "R")[, .(country, sex, year = round(year, 2), cohort = round(cohort, 2))], nrows = 200)
print(xc[, .(median_R = round(median(R), 2), min_R = round(min(R), 2), max_R = round(max(R), 2)), by = by])
pp <- xp[, .(median_r = median(r)), by = .(by, cause1, cause2)]
print(pp[order(by, median_r), head(.SD, 4), by = by][, median_r := round(median_r, 2)])
print(pp[order(by, -median_r), head(.SD, 4), by = by][, median_r := round(median_r, 2)])
# effect on the disadvantaged runs (18): SEs scaled by sqrt(R by cohort), and by sqrt(3)
rf <- paste0("output/tables/disadv_cohorts", sfx, ".csv")
if (file.exists(rf)) {
  ru <- merge(fread(rf), xc[by == "cohort", .(country, sex, R)], by = c("country", "sex"))
  say(sprintf("runs with p < 0.05 (of %d): SE x1 %d | x sqrt(R) %d | x sqrt(3) %d", nrow(ru),
              sum(pnorm(-ru$excess / ru$se) < 0.05), sum(pnorm(-ru$excess / (ru$se * sqrt(ru$R))) < 0.05),
              sum(pnorm(-ru$excess / (ru$se * sqrt(3))) < 0.05)))
}

# ---- figure -----------------------------------------------------------------------------
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
ink <- "#191919"; ink2 <- "#666666"
pl <- melt(comp, id.vars = c("country", "sex", "x"), measure.vars = c("C_all", "C_comp", "G_dt"))
pl[, line := factor(variable, c("C_all", "C_comp", "G_dt"),
                    c("All-cause APC model", "Composition only (no cause has a cohort effect)", "Implied by the cause models, G"))]
pl[, `:=`(ctryl = factor(lab_ctry[country], lab_ctry), sexl = factor(sex, c("m", "f"), c("Men", "Women")))]
p <- ggplot(pl, aes(x, 100 * value, colour = line, linetype = line)) +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) + geom_line(linewidth = 0.5) +
  facet_grid(sexl ~ ctryl) +
  scale_colour_manual(values = c(ink, "#ec4647", "#2a78d6"), name = NULL) +
  scale_linetype_manual(values = c("solid", "22", "solid"), name = NULL) +
  scale_x_continuous(breaks = c(1920, 1950, 1980)) +
  labs(x = "Birth cohort", y = "Cohort curvature (log points x 100, detrended 1915-1995)",
       title = "How much of the all-cause cohort curvature is composition?",
       subtitle = "Red: the all-cause APC model refitted to the cause models' fitted deaths with every cause's cohort curvature switched off",
       caption = paste0("WHO Mortality Database and WPP 2024; APC models 1979-2019, ", who_age_lab, ".")) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top", legend.justification = "left",
        strip.text = element_text(face = "bold", colour = ink, hjust = 0), plot.title = element_text(face = "bold"),
        plot.title.position = "plot", plot.caption = element_text(colour = ink2, hjust = 0))
ggsave(paste0("figures/additivity_composition", sfx, ".png"), p, width = 19, height = 6, dpi = 200, bg = "white")
say("additivity checks written")

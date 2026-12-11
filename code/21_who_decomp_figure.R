# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 21. WHO countries: all-cause cohort curvature split into cause
#     contributions, every country x sex (the WHO counterpart of the
#     Brazil/Mexico figure in 09)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# decompose_apc() (decomp_functions.R) over cohorts 1915-1995: bars = the
# detrended contributions kappa_k summed into the 11 cause groups of 18,
# solid line = their sum G, dashed = the detrended cohort curvature of the
# all-cause model fitted on its own. Shading = the disadvantaged runs of 18
# (output/tables/disadv_cohorts.csv), run 18 first.
# run    Rscript code/21_who_decomp_figure.R        main fits (to 2019)
#        Rscript code/21_who_decomp_figure.R 2024   fits to 2022-2024
#        Rscript code/21_who_decomp_figure.R 2019 causes   shade the runs of
#        18 detected on the sum of causes (figure gets suffix _causes)
# output figures/who_decomp_cohort<sfx>.png
#        output/tables/who_decomp_cohort_groups<sfx>.csv,
#        who_decomp_cohort_total<sfx>.csv, who_decomp_agreement<sfx>.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
args <- commandArgs(TRUE); end <- if (length(args)) as.integer(args[1]) else 2019L
def <- if (length(args) >= 2) args[2] else "above"; stopifnot(def %in% c("above", "ci", "causes"))
fit_sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_age_sfx)
sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_sfx)
run_sfx <- paste0(sfx, if (def == "above") "" else paste0("_", def))   # which runs of 18 to shade
fits <- readRDS(paste0("data_inter/fits_who", fit_sfx, ".rds"))
cs <- setdiff(who_causes, "covid")
stopifnot(all(cs %in% names(cause_grp)))
core <- c(1915, 1995)
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
lab_ctry <- lab_ctry[names(lab_ctry) %in% who_ctrys]

res <- list()
for (ctry in names(lab_ctry)) for (sx in c("m", "f"))
  res[[paste(ctry, sx)]] <- decompose_apc(fits, ctry, sx, cs, "cohort", window = core)
bc <- rbindlist(lapply(res, `[[`, "by_cause"))
tt <- rbindlist(lapply(res, `[[`, "total"))
g <- bc[, .(kappa_dt = sum(kappa_dt)), by = .(country, sex, x, group = factor(cause_grp[cause], cause_grp_order))]
agree <- tt[, .(cor = cor(G_dt, all_cause_model), mean_abs_gap = mean(abs(G_dt - all_cause_model)),
                sd_all_cause = sd(all_cause_model), sd_sum_causes = sd(G_dt)), by = .(country, sex)]
fwrite(g, paste0("output/tables/who_decomp_cohort_groups", sfx, ".csv"))
fwrite(tt, paste0("output/tables/who_decomp_cohort_total", sfx, ".csv"))
fwrite(agree, paste0("output/tables/who_decomp_agreement", sfx, ".csv"))
print(agree)

runs <- fread(paste0("output/tables/disadv_cohorts", run_sfx, ".csv"))[disadvantaged == TRUE]

lv <- as.vector(t(outer(lab_ctry, c("men", "women"), paste)))
pan <- function(d) d[, panel := factor(paste(lab_ctry[country], fifelse(sex == "m", "men", "women")), lv)]
pan(g); pan(tt); pan(runs)
ink <- "#191919"; ink2 <- "#666666"
src <- if (end == 2019L) paste0("WHO Mortality Database and WPP 2024; APC models 1979-2019 (Spain 1980-, Colombia 1984-), ", who_age_lab, " in 5-year groups.") else
  paste0("Fits to 2022-2024 (COVID-19 deaths in respiratory). WHO Mortality Database and WPP 2024; ", who_age_lab, " in 5-year groups.")
p <- ggplot() +
  geom_rect(data = runs, aes(xmin = first - 0.5, xmax = last + 0.5, ymin = -Inf, ymax = Inf), fill = "#fbe3e3") +
  geom_col(data = g, aes(x, 100 * kappa_dt, fill = group), width = 0.9) +
  geom_line(data = tt, aes(x, 100 * G_dt, linetype = "Sum of causes"), linewidth = 0.5, colour = ink) +
  geom_line(data = tt, aes(x, 100 * all_cause_model, linetype = "All-cause model"), linewidth = 0.5, colour = "grey40") +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = ink2) +
  facet_wrap(~panel, ncol = 4, scales = "free_y") +
  scale_fill_manual(values = cause_grp_pal) +
  scale_linetype_manual(values = c("Sum of causes" = "solid", "All-cause model" = "22")) +
  labs(x = "Birth cohort", y = "Contribution to all-cause cohort curvature (log points x 100)", fill = NULL, linetype = NULL,
       title = "All-cause cohort curvature split into cause contributions, WHO countries",
       subtitle = paste0("Detrended over cohorts 1915-1995; bars add up to the solid line. Dashed: cohort curvature of the all-cause APC model. Pink shading: disadvantaged runs", if (def == "causes") " (detected on the sum of causes)" else "", ". Y scales differ by panel"),
       caption = src) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        plot.title.position = "plot", plot.caption = element_text(colour = ink2, hjust = 0)) +
  guides(fill = guide_legend(nrow = 3, order = 2), linetype = guide_legend(nrow = 2, order = 1))
ggsave(paste0("figures/who_decomp_cohort", run_sfx, ".png"), p, width = 14, height = 15, dpi = 200, bg = "white")
say("WHO decomposition figure written")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 11. Figures of the 5-year age-group sensitivity analysis (tables of 10)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# every curve is re-detrended over the window shown (cohorts 1920-1995), so
# that the variants, whose cohort grids differ, share one convention
# figures/sens_age5_cohort.png      cohort curvature by variant, men
# figures/sens_age5_distortion.png  relative distortion by cause
# figures/sens_age5_decomp.png      cause contributions by variant
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/decomp_functions.R")
variants <- c("S99", "G99", "S84", "G84")
cs <- setdiff(causes, "covid")
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "top",
                                            strip.text = element_text(face = "bold", hjust = 0))
vcol <- c(S99 = "#191919", G99 = "#257de0", S84 = "#999999", G84 = "#f47230")
vlab <- c(S99 = "S99 single ages 0-99", G99 = "G99 5-year groups 0-99", S84 = "S84 single ages 0-84", G84 = "G84 5-year groups 0-84")
panel_lab <- function(country, sex) paste(tools::toTitleCase(country), fifelse(sex == "m", "men", "women"))

comp <- fread("output/tables/sens_age5_components.csv")
show_causes <- c("all", "circulatory", "neoplasms", "diabetes", "respiratory", "homicide", "transport", "infectious")
pc <- comp[component == "cohort_curv" & sex == "m" & cause %in% show_causes & x %between% c(1920, 1995)]
setorder(pc, variant, country, cause, x)
pc[, est := detrend(x, est), by = .(variant, country, cause)]
pc[, cause := factor(cause, show_causes)][, variant := factor(variant, variants)][, country := tools::toTitleCase(country)]
p1 <- ggplot(pc, aes(x, exp(est), colour = variant)) + geom_hline(yintercept = 1, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + facet_grid(cause ~ country, scales = "free_y") + scale_colour_manual(values = vcol, labels = vlab) +
  labs(x = "Birth cohort", y = "Cohort curvature (rate ratio, detrended over 1920-1995)", colour = NULL,
       title = "Cohort curvature of men by age format: 5-year groups smooth the saw-tooth of the 1920s cohorts",
       subtitle = "Open 85+ group left out in the 84 variants, as is usual with WHO data") + th
ggsave("figures/sens_age5_cohort.png", p1, width = 9, height = 12, dpi = 200, bg = "white")

ds <- fread("output/tables/sens_age5_compare.csv")[component %in% c("cohort_curv", "period_curv")]
ds[, cause := factor(cause, rev(c("all", cs)))]
ds[, component := factor(component, c("cohort_curv", "period_curv"), c("Cohort curvature (1935-1995)", "Period curvature"))]
ds[, cs_lab := panel_lab(country, sex)][, variant := factor(variant, variants)]
p2 <- ggplot(ds, aes(rel_distortion, cause, colour = variant)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) + geom_vline(xintercept = 0.25, colour = "grey85", linewidth = 0.3, linetype = 2) +
  geom_point(size = 1.8) + facet_grid(component ~ cs_lab) + scale_colour_manual(values = vcol, labels = vlab) +
  scale_x_continuous(limits = c(0, NA)) +
  labs(x = "RMS difference from S99 / SD of the S99 curve", y = NULL, colour = NULL,
       title = "Grouping ages moves the cohort curvature; dropping 85+ moves the period curvature",
       subtitle = "0 = same curve as single ages 0-99; 1 = a difference as large as the curve itself") + th
ggsave("figures/sens_age5_distortion.png", p2, width = 11, height = 7, dpi = 200, bg = "white")

dd <- fread("output/tables/sens_age5_decomp.csv")[variant %in% c("S99", "G99", "G84")]
dd[, panel := panel_lab(country, sex)][, variant := factor(variant, variants)]
dd[, group := factor(group, unique(cause_group8))]
p3 <- ggplot(dd, aes(x, kappa_dt, colour = variant)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + facet_grid(group ~ panel, scales = "free_y") + scale_colour_manual(values = vcol, labels = vlab) +
  labs(x = "Birth cohort", y = "Contribution to all-cause cohort curvature (log points)", colour = NULL,
       title = "Cause contributions to the all-cause cohort curvature by age format, cohorts 1935-1995") + th
ggsave("figures/sens_age5_decomp.png", p3, width = 11, height = 13, dpi = 200, bg = "white")
say("sensitivity figures written")

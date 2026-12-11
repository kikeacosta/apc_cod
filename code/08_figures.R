# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 08. Figures of the cause-specific APC fits and of the holdout test
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# figures/apc_age.png      cross-sectional age profile (log rate per 100k)
# figures/apc_period.png   period effect: drift + curvature (rate ratio)
# figures/apc_cohort.png   cohort curvature (rate ratio, detrended)
# figures/holdout.png      out-of-sample error by model
# colour = country, line type = sex, one panel per cause. 95 % bands
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
cc <- fread("output/fits/components.csv")
lev <- c("all", setdiff(causes, "covid"))
cc[, cause := factor(cause, lev)]
cc[, sex := factor(sex, c("m", "f"), c("men", "women"))]
cols <- c(brazil = "#257de0", mexico = "#f47230")

th <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        legend.position = "top", strip.text = element_text(face = "bold", hjust = 0), plot.title.position = "plot")

pl <- function(comp, xlab, ylab, title, sub, trans = exp, cohort_min = NULL) {
  d <- cc[component == comp]
  if (!is.null(cohort_min)) d <- d[x >= cohort_min]
  ggplot(d, aes(x, trans(est), colour = country, fill = country, linetype = sex, group = interaction(country, sex))) +
    geom_hline(yintercept = trans(0), colour = "grey60", linewidth = 0.3) +
    geom_ribbon(aes(ymin = trans(lo), ymax = trans(hi)), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~cause, scales = "free_y", ncol = 4) +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(x = xlab, y = ylab, title = title, subtitle = sub, colour = NULL, fill = NULL, linetype = NULL) + th
}

# age: rate per 100,000 at the mean year (cross-sectional)
pa <- ggplot(cc[component == "age_cs"], aes(x, exp(est) * 1e5, colour = country, linetype = sex, group = interaction(country, sex))) +
  geom_line(linewidth = 0.6) + facet_wrap(~cause, scales = "free_y", ncol = 4) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) + scale_colour_manual(values = cols) +
  labs(x = "Age", y = "Deaths per 100,000 (log scale)", title = "Age profile by cause, Brazil and Mexico",
       subtitle = "APC model, cross-sectional at the mean year of the window (Brazil 1979-2019, Mexico 1990-2019)",
       colour = NULL, linetype = NULL) + th
ggsave("figures/apc_age.png", pa, width = 11, height = 8, dpi = 200, bg = "white")

pp <- pl("period", "Year", "Rate ratio (vs. mean year)", "Period effect by cause: drift + curvature",
         "Drift put in the period (Holford); 95% intervals, quasi-Poisson")
ggsave("figures/apc_period.png", pp, width = 11, height = 8, dpi = 200, bg = "white")

pc <- pl("cohort_curv", "Birth cohort", "Rate ratio (detrended)", "Cohort curvature by cause",
         "Departure from the log-linear cohort trend; cohorts from 1900. 95% intervals, quasi-Poisson", cohort_min = 1900)
ggsave("figures/apc_cohort.png", pc, width = 11, height = 8, dpi = 200, bg = "white")

if (file.exists("output/tables/holdout.csv")) {
  h <- fread("output/tables/holdout.csv")
  h[, model := factor(model, c("naive", "A", "Ad", "AP", "AC", "APC"))]
  h[, cause := factor(cause, lev)]
  ph <- ggplot(h[model != "A"], aes(model, male, colour = country, shape = sex)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.5)) +
    facet_wrap(~cause, scales = "free_y", ncol = 4) + scale_colour_manual(values = cols) +
    labs(x = NULL, y = "Mean absolute log error (deaths-weighted)", colour = NULL, shape = NULL,
         title = "Out-of-sample error, forecasts of 2010-2019 from fits to years up to 2009",
         subtitle = "10-year age groups x years. naive = 2007-2009 rates held fixed") + th
  ggsave("figures/holdout.png", ph, width = 11, height = 8, dpi = 200, bg = "white")
}
say("figures written")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 15. Figures of the WHO-country APC fits (14)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# figures/who_drift.png    drift (% per year) by cause, country and sex
# figures/who_age.png      cross-sectional age profile (deaths per 100k)
# figures/who_period.png   period effect: drift + curvature (rate ratio)
# figures/who_cohort.png   cohort curvature (rate ratio, detrended)
# small multiples: rows = cause, columns = country, colour + line type = sex
# (seven overlaid country colours are not colour-blind safe). 95 % bands
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
cc <- fread(paste0("output/fits_who", who_age_sfx, "/components.csv"))
cc <- cc[country %in% who_ctrys]
lev <- c("all", setdiff(who_causes, "covid"))
lab_cause <- c(all = "All causes", infectious = "Other infectious", hiv = "HIV/AIDS", lung_cancer = "Lung cancer", other_neoplasms = "Other neoplasms", diabetes = "Diabetes",
               circulatory = "Circulatory", respiratory = "Respiratory", liver = "Liver (cirrhosis)", other_digestive = "Other digestive", ill_defined = "Ill-defined",
               transport = "Transport", overdose = "Drug overdose", suicide = "Suicide", homicide = "Homicide", other_external = "Other external",
               other = "Other")
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
cc[, cause := factor(cause, lev, lab_cause[lev])]
cc[, country := factor(country, names(lab_ctry), lab_ctry)]
cc[, sex := factor(sex, c("m", "f"), c("Men", "Women"))]
cols <- c(Men = "#257de0", Women = "#f47230")
ink <- "#191919"; ink2 <- "#666666"

th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        legend.position = "top", legend.justification = "left", legend.text = element_text(colour = ink2),
        strip.text = element_text(face = "bold", colour = ink, hjust = 0), strip.text.y = element_text(angle = 0),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot",
        panel.spacing = unit(0.5, "lines"))
caveat <- paste(paste0("Data: WHO Mortality Database (Feb 2026), WPP 2024 exposures. ", tools::toTitleCase(who_age_lab), " in 5-year groups; 2020+ excluded."),
                "ICD-9 to ICD-10 switch 1997-2003 shows as a step in some period curves.",
                "UK homicide from 2001 is incomplete (deaths awaiting inquest coded as undetermined intent).", sep = "\n")

small_multiples <- function(comp, ylab, title, sub, trans = exp, xmin = NULL, ref = TRUE) {
  d <- cc[component == comp]
  if (!is.null(xmin)) d <- d[x >= xmin]
  ggplot(d, aes(x, trans(est), colour = sex, fill = sex, linetype = sex)) +
    (if (ref) geom_hline(yintercept = trans(0), colour = "#c2c2c2", linewidth = 0.3)) +
    geom_ribbon(aes(ymin = trans(lo), ymax = trans(hi)), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 0.5) +
    facet_grid(cause ~ country, scales = "free_y") +
    scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    scale_linetype_manual(values = c(Men = "solid", Women = "22")) +
    labs(x = NULL, y = ylab, title = title, subtitle = sub, caption = caveat, colour = NULL, fill = NULL, linetype = NULL) + th
}

# ---- drift heatmap ---------------------------------------------------------
dr <- cc[component == "drift"]
dr[, col := factor(paste(country, sex, sep = "\n"), paste(rep(lab_ctry, each = 2), c("Men", "Women"), sep = "\n"))]
dr[, pct := 100 * est]
dr[, flag := cause == "Homicide" & country == "UK"]
lim <- max(abs(dr$pct))
pd <- ggplot(dr, aes(col, cause, fill = pct)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = paste0(sprintf("%+.1f", pct), fifelse(flag, "*", ""))), size = 2.7, colour = ink) +
  scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", midpoint = 0, limits = c(-lim, lim),
                       name = "Drift, % per year") +
  scale_y_discrete(limits = rev(levels(dr$cause))) +
  labs(x = NULL, y = NULL, title = "Drift of age-specific death rates by cause, 1979-2019",
       subtitle = "Annual % change common to period and cohort (APC model). Blue = falling, red = rising. Colombia from 1984, Spain from 1980",
       caption = paste(caveat, "* not interpretable (see above).")) +
  th + theme(panel.grid.major = element_blank(), axis.text.x = element_text(colour = ink, size = 7.5))
ggsave(paste0("figures/who_drift", who_sfx, ".png"), pd, width = 17, height = 6.5, dpi = 200, bg = "white")

pa <- small_multiples("age_cs", "Deaths per 100,000 (log scale)", "Age profile by cause",
                      "APC model, cross-sectional at the mean year of the window; one level per age group",
                      trans = function(v) exp(v) * 1e5, ref = FALSE)
ggsave(paste0("figures/who_age", who_sfx, ".png"), pa, width = 19, height = 20, dpi = 170, bg = "white")

pp <- small_multiples("period", "Rate ratio vs. mean year (log scale)", "Period effect by cause: drift + curvature",
                      "Drift put in the period (Holford); 95% intervals, quasi-Poisson")
ggsave(paste0("figures/who_period", who_sfx, ".png"), pp, width = 19, height = 20, dpi = 170, bg = "white")

pc <- small_multiples("cohort_curv", "Rate ratio, detrended (log scale)", "Cohort curvature by cause",
                      "Departure from the log-linear cohort trend; cohorts born from 1900. 95% intervals, quasi-Poisson", xmin = 1900)
ggsave(paste0("figures/who_cohort", who_sfx, ".png"), pc, width = 19, height = 20, dpi = 170, bg = "white")
say("figures written")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 23. Compact figure for the REVES 2027 abstract (one A4 page, text width
#     17 cm): the cause split of the cohort curvature for three example
#     populations, with the cause shares of their boom-era disadvantaged run
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# top row    the detrended cohort curvature G (line) and the cause
#            contributions that add up to it (bars; negative ones, causes
#            that offset it, at half opacity), cohorts 1915-1995
#            (output/tables/who_decomp_cohort_*.csv, written by 21)
# bottom row the shares of the causes that add to the excess of the
#            boom-era disadvantaged run (shaded above), from 18
#            (output/tables/disadv_cohorts.csv, disadv_shares.csv)
# boom-era   a disadvantaged run whose peak cohort falls in 1946-1964 (the
#            rule stated in the abstract; the "type" column of 18 uses an
#            overlap of 10+ cohorts with 1946-1964 instead)
# run    Rscript code/23_reves_abstract_figure.R   (after 18 and 21)
# output figures/reves_abstract_fig.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
sel <- data.table(country = c("spain", "usa", "france"), sex = c("m", "m", "f"),
                  lab = c("A. Spain, men", "B. United States, men", "C. France, women"))
sel[, lab := factor(lab, lab)]
short <- setNames(c("Circulatory & diabetes", "Lung cancer", "Other neoplasms", "Cirrhosis", "Drug overdose", "Suicide",
                    "Homicide", "Transport & other external", "HIV/AIDS", "Other infectious & resp.", "Other"), cause_grp_order)
pal <- setNames(cause_grp_pal, short); txt <- setNames(cause_grp_txt, short)

g <- fread("output/tables/who_decomp_cohort_groups.csv")[sel, on = .(country, sex)]
tt <- fread("output/tables/who_decomp_cohort_total.csv")[sel, on = .(country, sex)]
boom <- c(1946, 1964)
runs <- fread("output/tables/disadv_cohorts.csv")[disadvantaged == TRUE & peak %between% boom][sel, on = .(country, sex)]
sh <- fread("output/tables/disadv_shares.csv")[runs[, .(country, sex, first, last, lab)], on = .(country, sex, first, last)]
stopifnot(nrow(runs) == 3, uniqueN(sh[, .(country, sex)]) == 3)
for (d in list(g, sh)) d[, group := factor(short[group], short)]
runs[, rr_lab := sprintf("%d-%d\n+%.0f%% mortality", first, last, 100 * (exp(excess) - 1))]

ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 7) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0, size = 7.5, colour = ink),
        axis.text = element_text(colour = ink2, size = 6), plot.margin = margin(1, 2, 1, 2), panel.spacing.x = unit(8, "pt"))

# (a) curvature split into causes
pa <- ggplot() +
  geom_rect(data = runs, aes(xmin = first - 0.5, xmax = last + 0.5, ymin = -Inf, ymax = Inf), fill = "#ececec") +
  # negative contributions (causes that offset the curvature) drawn lighter
  geom_col(data = g, aes(x, 100 * kappa_dt, fill = group, alpha = kappa_dt < 0), width = 1, colour = NA) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.5), guide = "none") +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = ink2) +
  geom_line(data = tt, aes(x, 100 * G_dt), linewidth = 0.45, colour = ink) +
  geom_text(data = runs, aes(x = (first + last) / 2, y = Inf, label = rr_lab), vjust = 1.15, size = 2.1,
            lineheight = 0.9, colour = ink) +
  facet_wrap(~lab, nrow = 1, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.22))) +
  scale_x_continuous(breaks = seq(1920, 1990, 10), labels = function(v) ifelse(v %% 20 == 0, v, ""), expand = c(0.01, 0)) +
  scale_fill_manual(values = pal, drop = FALSE) +
  labs(x = "Birth cohort", y = "Cohort curvature\n(log points x 100)", fill = NULL) + th +
  theme(legend.position = "none", axis.title = element_text(size = 6.5, colour = ink2))

# (b) cause shares of the boom-era excess, one 100% bar per population
setorder(sh, lab, group)
sh[, `:=`(s = share_pct / sum(share_pct) * 100), by = lab][, pos := cumsum(s) - s / 2, by = lab]
pb <- ggplot(sh, aes(s, "x", fill = group)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.25, orientation = "y", position = position_stack(reverse = TRUE)) +
  geom_text(data = sh[s >= 9.5], aes(x = pos, y = "x", label = sprintf("%.0f", s), colour = group), size = 2, show.legend = FALSE) +
  facet_wrap(~lab, nrow = 1) +
  scale_fill_manual(values = pal, drop = FALSE) + scale_colour_manual(values = txt) +
  scale_x_continuous(breaks = c(25, 50, 75), labels = function(v) paste0(v, "%"), expand = c(0, 0)) +
  labs(x = "Share of each cause in the excess mortality of the shaded cohorts", y = "Cause\nshares", fill = NULL) + th +
  theme(strip.text = element_blank(), axis.text.y = element_blank(), panel.grid = element_blank(),
        axis.title = element_text(size = 6.5, colour = ink2), legend.position = "bottom",
        legend.text = element_text(size = 6.2, colour = ink), legend.key.size = unit(7, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

p <- pa / pb + plot_layout(heights = c(4.2, 1))
ggsave("figures/reves_abstract_fig.png", p, width = 17, height = 8.6, units = "cm", dpi = 400, bg = "white")
say("REVES abstract figure written")

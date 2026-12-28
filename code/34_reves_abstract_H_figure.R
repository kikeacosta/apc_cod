# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 34. Figures of the REVES 2027 abstract, versions 3 to 5 (main measure H)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# bars   contribution of each cause group to H, cohorts 1946-1964 against
#        1925-1943 and 1967-1985; causes that offset the penalty go left
# point  H with its 95% interval; filled where the interval of every version
#        of 33 lies above zero (the "nine populations" of the abstract)
# label  exp(H) - 1
# v3     16 causes. v4: finer cause list (33 with WHO_CAUSES=fine), with cancers of
#        the mouth, throat and oesophagus on their own; its order of causes passes
#        the checks for colour-blind readers (v3 has pink next to green)
# v5     as v4, with the symmetric weights of H (33 with H_WEIGHTS=symmetric)
# run    Rscript code/34_reves_abstract_H_figure.R   (after 33 real)
# output figures/reves_abstract_H_fig.png (v3), reves_abstract_H_fine_fig.png (v4),
#        reves_abstract_H_fine_sym_fig.png (v5)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
nm <- c(spain = "Spain", netherlands = "Netherlands", belgium = "Belgium", france = "France", italy = "Italy", usa = "United States", canada = "Canada", uk = "United Kingdom")
# groups of 00, with the small ones joined; colours follow the group
to <- setNames(cause_grp_order, cause_grp_order); to[c("Suicide", "Homicide", "Transport & other external")] <- "Other external causes"; to[c("Other infectious & respiratory", "Other (incl. other digestive, ill-defined)")] <- "Other"
to[c("Other neoplasms", "Liver (cirrhosis)")] <- c("Other neoplasms", "Liver cirrhosis")
ord <- c("Lung cancer", "Other neoplasms", "HIV/AIDS", "Drug overdose", "Liver cirrhosis", "Other external causes", "Circulatory & diabetes", "Other")
src <- c("Lung cancer", "Other neoplasms", "HIV/AIDS", "Drug overdose", "Liver (cirrhosis)", "Transport & other external", "Circulatory & diabetes", "Other (incl. other digestive, ill-defined)"); pal <- setNames(cause_grp_pal[src], ord)
ua <- "Mouth, throat & oesophageal cancer"; ord4 <- c("Lung cancer", ua, "Other neoplasms", "Liver cirrhosis", "HIV/AIDS", "Other external causes", "Drug overdose", "Circulatory & diabetes", "Other")
gr4 <- c(setNames(to[cause_grp], names(cause_grp)), unique(fine_map[, .(group, parent)])[, setNames(fcase(group == "upper_aerodig", ua, parent == "other_neoplasms", "Other neoplasms", default = "Other"), group)])
lb <- function(d) d[, `:=`(ctry = factor(nm[country], rev(nm)), sx = factor(sex, c("m", "f"), c("Men", "Women")))]
draw <- function(sfx, gr, ord, pal, file) {
g <- fread(paste0("output/tables/refine_H_causes", sfx, ".csv"))[country %in% names(nm)][, .(est = 100 * sum(est)), by = .(country, sex, group = factor(gr[cause], ord))]; lb(g)
m <- fread(paste0("output/tables/refine_H_main", sfx, ".csv"))[country %in% names(nm)]; m <- m[, .(H = 100 * est[version == "main"], se = 100 * se[version == "main"], all = all(est - 1.96 * se > 0)), by = .(country, sex)]; lb(m)
stopifnot(!anyNA(g), max(abs(merge(g[, .(s = sum(est)), by = .(country, sex)], m, by = c("country", "sex"))[, s - H])) < 1e-8, m[, sum(all)] == 9)
m[, lab := sprintf("%+.0f%%", 100 * (exp(H / 100) - 1))][lab %in% c("+0%", "-0%"), lab := "0%"]; m <- merge(m, g[, .(top = sum(pmax(est, 0))), by = .(country, sex)], by = c("country", "sex")); m[, x := pmax(top, H + 1.96 * se) + .8]
ink <- "#191919"; ink2 <- "#666666"
p <- ggplot(g, aes(est, ctry)) +
  geom_col(aes(fill = group), width = .66, colour = "white", linewidth = .2, orientation = "y", position = position_stack(reverse = TRUE)) +
  geom_vline(xintercept = 0, linewidth = .3, colour = ink2) +
  geom_linerange(data = m, aes(y = ctry, xmin = H - 1.96 * se, xmax = H + 1.96 * se), inherit.aes = FALSE, linewidth = .45, colour = ink) +
  geom_point(data = m, aes(H, ctry, shape = all), size = 1.6, stroke = .5, colour = ink, fill = "white") + scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), guide = "none") +
  geom_text(data = m, aes(x, ctry, label = lab, fontface = ifelse(all, "bold", "plain")), hjust = 0, size = 2.2, colour = ink) +
  facet_wrap(~sx, nrow = 1) + scale_fill_manual(values = pal) + scale_x_continuous(breaks = seq(-10, 20, 10), expand = expansion(mult = c(.03, .09))) +
  labs(x = "Mortality of cohorts 1946-1964 relative to their neighbours (log points x 100)", y = NULL, fill = NULL) + theme_minimal(base_size = 7) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = .25, colour = "#e6e6e6"), panel.spacing.x = unit(10, "pt"), plot.margin = margin(2, 3, 1, 2),
        strip.text = element_text(face = "bold", hjust = 0, size = 7.5, colour = ink), axis.text.x = element_text(colour = ink2, size = 6), axis.text.y = element_text(colour = ink, size = 6.8), axis.title.x = element_text(size = 6.5, colour = ink2),
        legend.position = "bottom", legend.text = element_text(size = 6.4, colour = ink), legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-3, 0, 0, 0)) + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
ggsave(file, p, width = 17, height = 8.6, units = "cm", dpi = 400, bg = "white"); say(file, "written")
}
draw("", setNames(to[cause_grp], names(cause_grp)), ord, pal, "figures/reves_abstract_H_fig.png")
draw("_fine", gr4, ord4, c(pal, setNames("#9c2f86", ua))[ord4], "figures/reves_abstract_H_fine_fig.png")
draw("_fine_sym", gr4, ord4, c(pal, setNames("#9c2f86", ua))[ord4], "figures/reves_abstract_H_fine_sym_fig.png")

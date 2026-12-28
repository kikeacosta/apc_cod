# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 34. Figures of the REVES 2027 abstract, versions 3 to 6 (main measure H)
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
# v6     cohorts selected in each population (49), 42 causes
# run    Rscript code/34_reves_abstract_H_figure.R   (after 33 real)
# output figures/reves_abstract_H_fig.png (v3), reves_abstract_H_fine_fig.png (v4),
#        reves_abstract_H_fine_sym_fig.png (v5), reves_abstract_dynamic_fig.png (v6)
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

# ---- v6: the penalised cohorts selected in each population (after 49 tables) -----------------------
# one row per population: its post-war penalty, the 9 cohorts with the highest H; hollow point and *: the peak is at the limit of the data
s6 <- fread("output/tables/dynamic_selected.csv")[country %in% names(nm) & peak > 1940]; stopifnot(nrow(s6) == 15, !s6[, any(country == "uk" & sex == "f")], !anyDuplicated(s6[, .(country, sex)]), s6[, all(H - crit * H_se > 0)])
gr6 <- fread("output/tables/grouping_map_sym.csv")   # the 42 causes; codes of 00 for the groups shown
c6 <- fread("output/tables/dynamic_causes.csv")[s6[, .(country, sex, peak)], on = .(country, sex, peak)]
to6 <- function(k) { m <- gr6[match(k, cause), main]; fcase(k == "lung_cancer", "Lung cancer", k == "upper_aerodig", ua, k == "liver", "Liver cirrhosis", k == "hiv", "HIV/AIDS", k == "overdose", "Drug overdose", k %in% c("suicide", "homicide", "transport", "other_external"), "Other external causes",
  k %in% c("ihd", "stroke", "circ_rest", "circulatory", "diabetes"), "Circulatory & diabetes", k %in% c("other_neoplasms", fine_map[parent == "other_neoplasms", group]), "Other neoplasms", default = "Other") }
c6[, group := factor(to6(cause), ord4)]; stopifnot(c6$cause %in% gr6$cause, setequal(levels(droplevels(c6$group)), ord4))
g6 <- c6[, .(est = 100 * sum(H)), by = .(country, sex, group)]; m6 <- s6[, .(country, sex, H = 100 * H, se = 100 * H_se, complete, coh = paste0(first, "\u2013", substr(last, 3, 4)))]
stopifnot(max(abs(merge(g6[, .(s = sum(est)), by = .(country, sex)], m6, by = c("country", "sex"))[, s - H])) < 1e-6)
m6 <- merge(m6, g6[, .(top = sum(pmax(est, 0))), by = .(country, sex)], by = c("country", "sex")); m6[, `:=`(x = pmax(top, H + 1.96 * se) + .5, lab = sprintf("%+.0f%%", 100 * (exp(H / 100) - 1)), sx = factor(sex, c("m", "f"), c("Men", "Women")), key = paste0(nm[country], "  ", coh, ifelse(complete, "", "*"), ifelse(sex == "f", " ", "")))]
m6[, key := factor(key, m6[order(sex, H), key])]; g6 <- g6[m6[, .(country, sex, key, sx)], on = .(country, sex)]
ink <- "#191919"; ink2 <- "#666666"
p <- ggplot(g6, aes(est, key)) + geom_col(aes(fill = group), width = .66, colour = "white", linewidth = .2, orientation = "y", position = position_stack(reverse = TRUE)) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) +
  geom_linerange(data = m6, aes(y = key, xmin = H - 1.96 * se, xmax = H + 1.96 * se), inherit.aes = FALSE, linewidth = .45, colour = ink) + geom_point(data = m6, aes(H, key, shape = complete), size = 1.6, stroke = .5, colour = ink, fill = "white") + scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), guide = "none") +
  geom_text(data = m6, aes(x, key, label = lab), hjust = 0, size = 2.2, fontface = "bold", colour = ink) + facet_wrap(~sx, nrow = 1, scales = "free_y") + scale_fill_manual(values = c(pal, setNames("#9c2f86", ua))[ord4]) + scale_x_continuous(breaks = seq(0, 20, 5), expand = expansion(mult = c(.03, .17))) +
  labs(x = "Mortality of the selected cohorts relative to the 9 cohorts on each side (log points x 100)", y = NULL, fill = NULL) + theme_minimal(base_size = 7) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = .25, colour = "#e6e6e6"), panel.spacing.x = unit(8, "pt"), plot.margin = margin(2, 3, 1, 2), strip.text = element_text(face = "bold", hjust = 0, size = 7.5, colour = ink), axis.text.x = element_text(colour = ink2, size = 6),
        axis.text.y = element_text(colour = ink, size = 6.4), axis.title.x = element_text(size = 6.5, colour = ink2), legend.position = "bottom", legend.text = element_text(size = 6.4, colour = ink), legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-3, 0, 0, 0)) + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
ggsave("figures/reves_abstract_dynamic_fig.png", p, width = 17, height = 8.6, units = "cm", dpi = 400, bg = "white"); say("figures/reves_abstract_dynamic_fig.png written")
# numbers quoted in the abstract
z6 <- c6[s6[, .(country, sex, peak, tot = H)], on = .(country, sex, peak)][order(-H)]; q6 <- function(k) z6[cause == k, .(country, sex, pct = round(100 * H / tot))]
print(z6[, .(first = cause[1], sh1 = round(100 * H[1] / tot[1]), second = cause[2], sh2 = round(100 * H[2] / tot[1]), third = cause[3]), by = .(country, sex)]); print(q6("upper_aerodig")[order(-pct)][1:4])
print(s6[, .(n = .N, strict_low = min(strict - 1.96 * strict_se), kept = sum(strict) / sum(H), complete = sum(complete))]); print(s6[, .(country, sex, pct = round(100 * (exp(H) - 1)), strict = round(100 * (exp(strict) - 1)))])

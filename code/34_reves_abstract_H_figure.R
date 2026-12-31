# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 34. Figures of the REVES 2027 abstract, versions 3 to 7 (main measure H)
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
# v7     falls and rises between the advantaged and the penalised cohorts (53), 42 causes
# run    Rscript code/34_reves_abstract_H_figure.R   (after 33 real)
# output figures/reves_abstract_H_fig.png (v3), reves_abstract_H_fine_fig.png (v4),
#        reves_abstract_H_fine_sym_fig.png (v5), reves_abstract_dynamic_fig.png (v6),
#        reves_abstract_turns_fig.png (v7)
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

# ---- v7: falls and rises between advantaged and penalised cohorts (after 53 tables) ----------------
# falls to the left, rises to the right, on one scale. *: the end at the limit of the data. The second fall of US men (1957 to 1969) goes in the caption
all7 <- fread("output/tables/turns_stretches.csv")[country %in% names(nm)]; s7 <- all7[!(type == "fall" & to > 1950)]
stopifnot(nrow(all7) - nrow(s7) == 1, s7[, .N, by = type][order(type), N] == c(12, 15), s7[type == "fall", all(from <= 1931 & !complete)], s7[type == "rise" & complete == FALSE, paste(country, sex)] == "uk m")
c7 <- fread("output/tables/turns_causes.csv")[s7[, .(country, sex, what = type, from, to)], on = .(country, sex, what, from, to)]; c7[, group := factor(to6(cause), ord4)]; stopifnot(!anyNA(c7$group))
sg <- c(fall = -1, rise = 1); sxl <- c(m = "Men", f = "Women"); pnl <- c(fall = "Falls: penalised to advantaged", rise = "Rises: advantaged to penalised")
g7 <- c7[, .(est = 100 * sg[[what[1]]] * sum(H)), by = .(country, sex, type = what, group)]
m7 <- s7[, .(country, sex, type, H = 100 * sg[type] * swing, se = 100 * swing_se, lab = paste0(sprintf("%+.0f%%", 100 * (exp(sg[type] * swing) - 1)), "  ", from, ifelse(type == "fall", "*", ""), "\u2192", to, ifelse(type == "rise" & !complete, "*", "")))]
m7[, lab := sub("-", "\u2212", lab, fixed = TRUE)]; stopifnot(max(abs(merge(g7[, .(s = sum(est)), by = .(country, sex, type)], m7, by = c("country", "sex", "type"))[, s - H])) < 1e-6)
m7 <- merge(m7, g7[, .(top = sum(pmax(sg[type] * est, 0))), by = .(country, sex, type)], by = c("country", "sex", "type")); m7[, x := sg[type] * (pmax(top, abs(H) + 1.96 * se) + .4)]
miss <- fsetdiff(CJ(country = names(nm), sex = c("m", "f"), type = c("fall", "rise")), m7[, .(country, sex, type)]); miss[, `:=`(x = sg[type] * .4, lab = paste("no clear", type))]
key <- merge(CJ(country = names(nm), sex = c("m", "f")), m7[type == "rise", .(country, sex, H)], all.x = TRUE, by = c("country", "sex"))[order(-sex, !is.na(H), H)]; kl <- paste(key$sex, key$country)
prep <- function(d) d[, `:=`(key = factor(paste(sex, country), kl), sx = factor(sxl[sex], sxl), pn = factor(pnl[type], pnl))]; for (d in list(g7, m7, miss)) prep(d)
blank <- prep(CJ(country = names(nm), sex = c("m", "f"), type = c("fall", "rise"))[, est := c(fall = -16.5, rise = 25.6)[type]])   # every country in each panel, in order; room for the labels
p <- ggplot(g7, aes(est, key)) + geom_blank(data = blank) + geom_col(aes(fill = group), width = .72, colour = "white", linewidth = .2, orientation = "y", position = position_stack(reverse = TRUE)) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) +
  geom_linerange(data = m7, aes(y = key, xmin = H - 1.96 * se, xmax = H + 1.96 * se), inherit.aes = FALSE, linewidth = .4, colour = ink) + geom_point(data = m7, aes(H, key), size = 1.2, colour = ink) +
  geom_text(data = m7, aes(x, key, label = lab, hjust = ifelse(type == "fall", 1, 0)), size = 2.05, colour = ink) + geom_text(data = miss, aes(x, key, label = lab, hjust = ifelse(type == "fall", 1, 0)), size = 2, colour = ink2) +
  facet_grid(sx ~ pn, scales = "free", space = "free", switch = "y") + scale_y_discrete(labels = function(k) nm[sub("^. ", "", k)]) + scale_x_continuous(breaks = seq(-10, 20, 5), expand = c(0, 0)) + scale_fill_manual(values = c(pal, setNames("#9c2f86", ua))[ord4]) +
  labs(x = "Change in relative mortality between the two groups of cohorts (log points x 100)", y = NULL, fill = NULL) + theme_minimal(base_size = 7) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = .25, colour = "#e6e6e6"), panel.spacing.x = unit(4, "pt"), panel.spacing.y = unit(5, "pt"), plot.margin = margin(2, 3, 1, 2), strip.placement = "outside",
        strip.text.x = element_text(face = "bold", size = 7.2, colour = ink), strip.text.y.left = element_text(face = "bold", size = 7.2, colour = ink, angle = 90), axis.text.x = element_text(colour = ink2, size = 6), axis.text.y = element_text(colour = ink, size = 6.3), axis.title.x = element_text(size = 6.5, colour = ink2),
        legend.position = "bottom", legend.text = element_text(size = 6.3, colour = ink), legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0)) + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
ggsave("figures/reves_abstract_turns_fig.png", p, width = 17, height = 9.6, units = "cm", dpi = 400, bg = "white"); say("figures/reves_abstract_turns_fig.png written")
# numbers quoted in the abstract, checked here
h7 <- c("ihd", "stroke", "circ_rest"); G7 <- fread("output/tables/turns_groups.csv")[country %in% names(nm)]; A7 <- fread("output/tables/turns_causes.csv")[country %in% names(nm) & what == "advantaged" & from < 1955][order(H), .(first = cause[1]), by = .(country, sex)]
pc <- function(v) round(100 * (exp(v) - 1)); r7 <- c7[what == "rise"][order(-H), .(first = cause[1], z = (H[1] - H[2]) / sqrt(H_se[1]^2 + H_se[2]^2)), by = .(country, sex)]
w7 <- fread("output/tables/turns_same_weights.csv")[country %in% names(nm)]; w7[, mech := gr6$mechanism[match(cause, gr6$cause)]]; f7 <- fread("output/tables/turns_test_false.csv")[country %in% names(nm)]
print(w7[, .(fall = sum(fall), rise = sum(rise)), by = mech][, .(mech, fall = round(100 * fall / sum(fall)), rise = round(100 * rise / sum(rise)))]); print(r7)
stopifnot(G7[sign < 0 & centre < 1955, .N == 16 && all(range(centre) == c(1937, 1948))], G7[sign > 0 & centre > 1950, .N == 15 && all(range(centre) == c(1955, 1969))], s7[type == "fall", all(range(pc(-swing)) == c(-8, -3))], s7[type == "rise", all(range(pc(swing)) == c(6, 19))],
  A7[, sum(first %in% h7)] == 15, w7[, uniqueN(paste(country, sex))] == 11, w7[cause %in% h7, round(100 * sum(fall))] / w7[, sum(fall)] > 39.5, w7[, round(100 * c(sum(fall[cause %in% h7]) / sum(fall), sum(rise[cause %in% h7]) / sum(rise)))] == c(40, 26),
  r7[, sum(first == "lung_cancer")] == 12, r7[first == "lung_cancer", sum(z < 1.96)] == 5, r7[first == "hiv", paste(country, sex)] %in% c("spain m", "italy m"), r7[country == "uk", first == "suicide" & z < 1.96], f7[, all(firm)], G7[, all(sign * strict - 1.96 * strict_se > 0)], s7[country == "france" & sex == "m", pc(sg[type] * swing)] == c(-8, 15))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35. Figures: H, G and the all-cause APC model compared on real data
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# all three on the fits of 33 and with the same contrast, cohorts 1946-1964
# against 1925-1943 and 1967-1985, log points x 100
# methods  H with its 95% interval; G with cause trends in period (as defined)
#          and its range, dev_low to dev_high of 33, as each cause trend, net of
#          the all-cause trend, goes to period or to cohort; all-cause model.
#          33 gives no sampling error for the last two
# causes   contributions to H and to G (trends in period), causes joined into
#          the groups of 34; the all-cause model has no split by cause
# not the same quantity: H averages cause effects with fixed weights, G and the
# all-cause model refer to all-cause deaths
# run     Rscript code/35_method_comparison_figure.R   (after 33 real)
# output  figures/report_method_comparison.png, report_method_comparison_causes.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
rt <- function(f) fread(paste0("output/tables/", f, ".csv")); key <- c("country", "sex")
nm <- c(usa = "United States", canada = "Canada", uk = "United Kingdom", france = "France", netherlands = "Netherlands", belgium = "Belgium", italy = "Italy", spain = "Spain", colombia = "Colombia")
h <- rt("refine_H_main")[version == "main", .(country, sex, H = 100 * est, se = 100 * se)]; g <- rt("refine_H_G")[, .(country, sex, G = 100 * period, low = 100 * dev_low, high = 100 * dev_high, all = 100 * allcause)]; m <- merge(h, g, by = key)
cs <- merge(rt("refine_H_causes")[, .(country, sex, cause, H = 100 * est)], rt("refine_H_G_causes")[, .(country, sex, cause, G = 100 * period)], by = c(key, "cause"), all = TRUE)
# same populations and causes in every table, causes add up, G within its range
stopifnot(!anyNA(m), !anyNA(cs), nrow(m) == nrow(h), nrow(m) == nrow(g), all(m$country %in% names(nm)), all(cs$cause %in% names(cause_grp)), m[, all(G >= low & G <= high)],
          merge(cs[, .(h = sum(H), g = sum(G)), by = key], m, by = key)[, max(abs(h - H), abs(g - G))] < 1e-8)
ctry <- m[, mean(H), by = country][order(-V1), country]; nc <- length(ctry)                      # countries by mean H of the two sexes
lb <- function(d) d[, `:=`(sx = factor(sex, c("m", "f"), c("Men", "Women")), y0 = nc + 1 - match(country, ctry))]
ink <- "#191919"; ink2 <- "#666666"; blue <- "#2a78d6"; orange <- "#eb6834"
xl <- "Mortality of cohorts 1946-1964 relative to 1925-1943 and 1967-1985 (log points x 100)"
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = .3, colour = "#e7e7e7"), panel.spacing.x = unit(16, "pt"),
  strip.text = element_text(face = "bold", hjust = 0, size = 11, colour = ink), axis.text.x = element_text(colour = ink2), axis.text.y = element_text(colour = ink, size = 10), axis.title.x = element_text(colour = ink2, margin = margin(t = 6)),
  legend.position = "top", legend.justification = "left", legend.location = "plot", legend.text = element_text(size = 9.5, colour = ink), plot.margin = margin(6, 10, 6, 6),
  plot.caption = element_text(colour = ink2, size = 9, hjust = 0, margin = margin(t = 8)), plot.caption.position = "plot")
rows <- function(p) p + geom_hline(yintercept = seq_len(nc - 1) + .5, linewidth = .3, colour = "#e7e7e7") + geom_vline(xintercept = 0, linewidth = .4, colour = ink2) + facet_wrap(~sx, nrow = 1)

# ---- the penalty by method -------------------------------------------------------------
ml <- c("H, main measure (line: 95% interval)", "G, trends in period (band: range over trend placements, not a confidence interval)", "All-cause APC model (no interval computed)")
d <- rbind(m[, .(country, sex, k = 1, est = H, lo = H - 1.96 * se, hi = H + 1.96 * se)], m[, .(country, sex, k = 2, est = G, lo = low, hi = high)], m[, .(country, sex, k = 3, est = all, lo = NA, hi = NA)]); lb(d)[, `:=`(y = y0 + c(.27, 0, -.27)[k], ml = factor(ml[k], ml))]
p1 <- rows(ggplot(d, aes(est, y))) +
  geom_linerange(data = d[k == 2], aes(xmin = lo, xmax = hi), linewidth = 2.6, colour = "#f9d3c2") + geom_linerange(data = d[k == 1], aes(xmin = lo, xmax = hi), linewidth = .8, colour = blue) +
  geom_point(aes(shape = ml, fill = ml), size = 2.7, colour = "white", stroke = .5) + scale_shape_manual(values = c(21, 23, 24), name = NULL) + scale_fill_manual(values = c(blue, orange, ink), name = NULL) +
  scale_y_continuous(breaks = nc:1, labels = nm[ctry], limits = c(.5, nc + .5), expand = expansion(0)) + scale_x_continuous(breaks = seq(-20, 30, 10)) + labs(x = xl, y = NULL, caption = "Not the same quantity: H averages the cause effects with fixed weights; G and the all-cause model refer to all-cause deaths.") + th + guides(shape = guide_legend(ncol = 1, override.aes = list(size = 3.2)), fill = guide_legend(ncol = 1)) + theme(legend.key.height = unit(13, "pt"))
ggsave("figures/report_method_comparison.png", p1, width = 11, height = 7.4, dpi = 180, bg = "white")

# ---- causes under H and G --------------------------------------------------------------
# order and colours of 00, which keep neighbours apart for colour-blind readers
to <- c(Suicide = "Other external causes", Homicide = "Other external causes", "Transport & other external" = "Other external causes", "Other infectious & respiratory" = "Other", "Other (incl. other digestive, ill-defined)" = "Other", "Liver (cirrhosis)" = "Liver cirrhosis")
src <- setNames(cause_grp_order, ifelse(cause_grp_order %in% names(to), to[cause_grp_order], cause_grp_order)); src <- src[!duplicated(names(src), fromLast = TRUE)]; src["Other external causes"] <- "Transport & other external"; pal <- setNames(cause_grp_pal[src], names(src))
b <- melt(cs, id.vars = c(key, "cause"), measure.vars = c("H", "G"), variable.name = "k", value.name = "est")[, gr := cause_grp[cause]][gr %in% names(to), gr := to[gr]][, .(est = sum(est)), by = .(country, sex, k, group = factor(gr, names(src)))]
stopifnot(!anyNA(b)); lb(b); setorder(b, country, sex, k, group); off <- c(H = .2, G = -.2); hw <- .165
b[, x1 := cumsum(est), by = .(country, sex, k, est > 0)][, `:=`(x0 = x1 - est, y = y0 + off[as.character(k)])]                  # stacks away from zero on each side
t2 <- b[, .(tot = sum(est), end = max(0, x1), start = min(0, x0, x1)), by = .(country, sex, sx, k, y)][, lab := sub("^[+-]0.0$", "0.0", sprintf("%+.1f", tot))]
p2 <- rows(ggplot(b)) + geom_rect(aes(xmin = x0, xmax = x1, ymin = y - hw, ymax = y + hw, fill = group), colour = "white", linewidth = .25) + geom_vline(xintercept = 0, linewidth = .4, colour = ink2) +
  geom_point(data = t2, aes(tot, y), shape = 21, size = 2, stroke = .6, colour = "white", fill = ink) + geom_text(data = t2, aes(end + .7, y, label = lab), hjust = 0, size = 2.9, colour = ink) + geom_text(data = t2, aes(start - .7, y, label = k), hjust = 1, size = 2.9, colour = ink2) +
  scale_fill_manual(values = pal, name = NULL) + scale_y_continuous(breaks = nc:1, labels = nm[ctry], limits = c(.5, nc + .5), expand = expansion(0)) + scale_x_continuous(breaks = seq(-20, 30, 10), expand = expansion(mult = c(.04, .08))) +
  labs(x = xl, y = NULL, caption = "Black point and number: total of the bar. G with cause trends in period. The all-cause APC model cannot be split by cause.") + th + guides(fill = guide_legend(nrow = 2, byrow = TRUE)) + theme(legend.key.size = unit(11, "pt"))
ggsave("figures/report_method_comparison_causes.png", p2, width = 11, height = 7.6, dpi = 180, bg = "white")

# ---- values drawn, and where the methods part ------------------------------------------
options(width = 200); say("log points x 100; G range over trend placements"); print(m[order(-H), .(country, sex, H = round(H, 1), H_lo = round(H - 1.96 * se, 1), H_hi = round(H + 1.96 * se, 1), G = round(G, 1), G_low = round(low, 1), G_high = round(high, 1), all_cause = round(all, 1))])
say("of", nrow(m), "| G below H:", m[, sum(G < H)], "| all-cause below H:", m[, sum(all < H)], "| all-cause of opposite sign to H:", m[, sum(all * H < 0)], "| G of opposite sign to H:", m[, sum(G * H < 0)], "| G range includes zero:", m[, sum(low < 0 & high > 0)], "| H inside the G range:", m[, sum(H >= low & H <= high)])
say("mean over populations, H minus G", m[, round(mean(H - G), 1)], "| H minus all-cause", m[, round(mean(H - all), 1)]); print(cs[, .(H = round(mean(H), 2), G = round(mean(G), 2), H_minus_G = round(mean(H - G), 2)), by = cause][order(-abs(H_minus_G))][1:6])

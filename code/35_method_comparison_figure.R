# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35. Figures: every method compared on real data
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# methods, data and contrast of 35b: cohorts 1946-1964 against 1925-1943 and
# 1967-1985, log points x 100
# methods    penalty with 95% interval, one panel per method, H repeated in grey.
#            band in the panel of G: dev_low to dev_high of 33, as each cause
#            trend, net of the all-cause trend, goes to period or to cohort
# causes     contributions by method, causes joined into the groups of 34. the
#            all-cause model and APC-I have no split by cause
# partition  the same split on terms that CoDA can also give: contribution of a
#            cause minus its share of deaths (weights w of H) times the total of
#            the method. adds up to zero in every method. H: w_k (C_k - H);
#            CoDA: w_k times its effect. says which causes stand out, not how
#            large the penalty is
# not the same quantity: H averages cause effects with fixed weights; G, the
# joint models and the all-cause model refer to all-cause deaths; improvement
# rates leave out a quadratic cohort trend, so they are set against H_quad
# not estimable: any estimate with a standard error above 10 is left out of the
# figures and comparisons (it stays in the table of 35b). only fixed-age G for
# Hungarian women: 37 HIV deaths, whose cohort effect it applies to all of 30-59
# env H_WEIGHTS=symmetric: the main version since 2026-12-26 (after 45 with it too). H and strict H
# come from 45, and the shares of deaths and CoDA take the same weights; no other method
# uses them. tables with suffix "_sym". without it the figures get the suffix "_1946_64"
# run     Rscript code/35_method_comparison_figure.R   (after 33 real and 35b)
# output  figures/report_method_comparison{,_causes,_partition}.png
#         output/tables/methods_partition.csv (contribution and partition by cause)
#         output/tables/methods_agreement.csv (each method against H, by population)
#         output/tables/methods_{contrast,causes,coda}_sym.csv (35b with symmetric weights)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
rt <- function(f) fread(paste0("output/tables/", f, ".csv")); key <- c("country", "sex")
nm <- c(usa = "US", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium", italy = "Italy", spain = "Spain", colombia = "Colombia", australia = "Australia", japan = "Japan", hungary = "Hungary")
ml <- c(H = "H (main measure)", G = "G", fixed_age = "Fixed-age G", joint = "Joint model (Camarda)", joint_ap = "Joint, age x period", age_cohort = "Age x cohort spline", allcause = "All-cause APC model", improvement = "Improvement rates (Villegas)*", apci = "APC-I (Luo & Hodges)*")
m <- rt("methods_contrast"); cs <- rt("methods_causes"); cd <- rt("methods_coda"); png_of <- function(n) paste0("figures/report_method_comparison", n, if (!h_sym) "_1946_64", ".png")
if (h_sym) {
  s <- rt("refine_H_strict_sym")[list == 16 & version == "main"]; k <- rt("refine_H_strict_causes_sym")[list == 16]; hh <- c(H = "H", H_quad = "strict")
  m[rbindlist(lapply(names(hh), function(n) s[, .(country, sex, method = n, e = get(hh[[n]]), s = get(paste0(hh[[n]], "_se")))])), on = c(key, "method"), `:=`(est = i.e, se = i.s)]
  cs[rbindlist(lapply(names(hh), function(n) k[, .(country, sex, cause, method = n, e = get(hh[[n]]))])), on = c(key, "cause", "method"), est := i.e]
  cd <- k[, .(country, sex, cause, w_new = w)][cd, on = c(key, "cause")][, `:=`(coda = coda - sum(w_new * coda), coda_clr = coda_clr - sum(w_new * coda_clr), causes_minus_H = causes_minus_H - sum(w_new * causes_minus_H), w = w_new), by = key][, !"w_new"]
  fwrite(m, "output/tables/methods_contrast_sym.csv"); fwrite(cs, "output/tables/methods_causes_sym.csv"); fwrite(cd, "output/tables/methods_coda_sym.csv")
}
m[, `:=`(est = 100 * est, se = 100 * se)]; cs[, est := 100 * est]; g <- rt("refine_H_G")[, .(country, sex, low = 100 * dev_low, high = 100 * dev_high)]
# complete, converged, causes add up, G within its range
stopifnot(!anyNA(m), all(m$conv), setequal(m$country, who_index_ctrys), m[, .N, by = method][, all(N == 2 * length(who_index_ctrys))], all(names(ml) %in% m$method), all(m$country %in% names(nm)), all(cs$cause %in% names(cause_grp)), max(cd$gap) < 1e-5,
          merge(cs[, .(s = sum(est)), by = c(key, "method")], m, by = c(key, "method"))[, max(abs(s - est))] < 1e-8, merge(m[method == "G"], g, by = key)[, all(est >= low & est <= high)])
pn <- function(ct, sx) paste(nm[ct], ifelse(sx == "m", "men", "women")); ord <- m[method == "H"][order(est), pn(country, sex)]                  # populations by H
ne <- m[se > 10, .(country, sex, method)]; say("not estimable:", ne[, paste(country, sex, method, collapse = "; ")]); stopifnot(!any(ne$method %in% c("H", "H_quad", "G"))); m <- m[!ne, on = c(key, "method")]; cs <- cs[!ne, on = c(key, "method")]
ink <- "#191919"; ink2 <- "#666666"; blue <- "#2a78d6"; orange <- "#eb6834"
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = .3, colour = "#e7e7e7"), strip.text = element_text(face = "bold", hjust = 0, size = 9.5, colour = ink), axis.text.x = element_text(colour = ink2), axis.text.y = element_text(colour = ink, size = 9),
  axis.title.x = element_text(colour = ink2, margin = margin(t = 6)), legend.position = "top", legend.justification = "left", legend.location = "plot", legend.text = element_text(size = 9.5, colour = ink), plot.margin = margin(6, 10, 6, 6), plot.caption = element_text(colour = ink2, size = 9, hjust = 0, margin = margin(t = 8)), plot.caption.position = "plot")
xl <- "Mortality of cohorts 1946-1964 relative to 1925-1943 and 1967-1985 (log points x 100)"

# ---- the penalty by method -------------------------------------------------------------
d <- m[method %in% names(ml)][, `:=`(row = factor(pn(country, sex), ord), ml = factor(ml[method], ml))]
ref <- merge(d[method != "H", .(country, sex, method, row, ml)], m[method %in% c("H", "H_quad"), .(country, sex, hm = method, x = est)], by = key, allow.cartesian = TRUE)[hm == ifelse(method == "improvement", "H_quad", "H")]
nl <- ne[, .(row = factor(pn(country, sex), ord), ml = factor(ml[method], ml))]
ref <- rbind(ref, m[method == "H"][ne, on = key][, .(country, sex, method = i.method, row = factor(pn(country, sex), ord), ml = factor(ml[i.method], ml), hm = "H", x = est)])
bd <- g[, `:=`(row = factor(pn(country, sex), ord), ml = factor(ml[["G"]], ml))]
p1 <- ggplot(d, aes(est, row)) + geom_linerange(data = bd, aes(y = row, xmin = low, xmax = high), inherit.aes = FALSE, linewidth = 2.6, colour = "#d3e3f8") + geom_vline(xintercept = 0, linewidth = .4, colour = ink2) +
  geom_point(data = ref, aes(x, row), shape = 124, size = 3, colour = "#8a8a8a") + geom_linerange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), linewidth = .7, colour = blue) + geom_point(size = 2, shape = 21, colour = "white", fill = blue, stroke = .4) +
  geom_text(data = nl, aes(1, row, label = "not estimable"), hjust = 0, size = 2.7, colour = ink2) + facet_wrap(~ml, nrow = 2) + scale_x_continuous(breaks = seq(-40, 40, 10)) + th + theme(panel.spacing.x = unit(12, "pt")) +
  labs(x = xl, y = NULL, caption = "Blue: estimate and 95% interval. Grey tick: H. Pale band on G: its range as cause trends move between period and cohort. Not estimable: standard error above 10.\n* On another scale. The model of improvement rates we ran cannot identify a quadratic cohort trend; it is also removed from H in that panel. APC-I defines a cohort effect as an age-by-period interaction.")
ggsave(png_of(""), p1, width = 13, height = 10.6, dpi = 170, bg = "white")

# ---- causes by method ------------------------------------------------------------------
# order and colours of 00, which keep neighbours apart for colour-blind readers
to <- c(Suicide = "Other external causes", Homicide = "Other external causes", "Transport & other external" = "Other external causes", "Other infectious & respiratory" = "Other", "Other (incl. other digestive, ill-defined)" = "Other", "Liver (cirrhosis)" = "Liver cirrhosis")
src <- setNames(cause_grp_order, ifelse(cause_grp_order %in% names(to), to[cause_grp_order], cause_grp_order)); src <- src[!duplicated(names(src), fromLast = TRUE)]; src["Other external causes"] <- "Transport & other external"; pal <- setNames(cause_grp_pal[src], names(src))
grp <- function(k) { z <- cause_grp[k]; factor(ifelse(z %in% names(to), to[z], z), names(src)) }
kl <- c(H = "H", G = "G", fixed_age = "Fixed-age G", joint = "Joint (Camarda)", joint_ap = "Joint, age x period", age_cohort = "Age x cohort", improvement = "Improvement*")
b <- cs[method %in% names(kl), .(est = sum(est)), by = .(country, sex, method, group = grp(cause))]; stopifnot(!anyNA(b), setequal(b$method, names(kl)))
co <- m[method == "H", mean(est), by = country][order(-V1), country]; b[, pop := factor(pn(country, sex), as.vector(t(outer(co, c("m", "f"), pn))))]; b[, y := length(kl) + 1 - match(method, names(kl))]; setorder(b, pop, y, group)
b[, x1 := cumsum(est), by = .(pop, y, est > 0)][, x0 := x1 - est]; t2 <- b[, .(tot = sum(est)), by = .(pop, y)]                 # stacks away from zero on each side
p2 <- ggplot(b) + geom_vline(xintercept = 0, linewidth = .4, colour = ink2) + geom_rect(aes(xmin = x0, xmax = x1, ymin = y - .36, ymax = y + .36, fill = group), colour = "white", linewidth = .2) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) +
  geom_point(data = t2, aes(tot, y), shape = 21, size = 1.7, stroke = .5, colour = "white", fill = ink) +
  geom_text(data = ne[, .(pop = factor(pn(country, sex), levels(b$pop)), y = length(kl) + 1 - match(method, names(kl)))], aes(1, y, label = "not estimable"), hjust = 0, size = 2.5, colour = ink2) + facet_wrap(~pop, ncol = 6) + scale_fill_manual(values = pal, name = NULL) + scale_y_continuous(breaks = length(kl):1, labels = kl, expand = expansion(add = .2)) + scale_x_continuous(breaks = seq(-60, 60, 20)) +
  labs(x = xl, y = NULL, caption = "Black point: total. The all-cause APC model and APC-I cannot be split by cause. CoDA gives no total: see the next figure. * On another scale: a quadratic cohort trend is left out.") + th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 8), legend.key.size = unit(11, "pt"), panel.spacing.x = unit(12, "pt")) + guides(fill = guide_legend(nrow = 1))
ggsave(png_of("_causes"), p2, width = 13, height = 10, dpi = 170, bg = "white")

# ---- the split that CoDA can also give ---------------------------------------------------
wt <- cd[, .(country, sex, cause, w)]; pt <- cs[wt, on = c(key, "cause")][, rel := est - w * sum(est), by = c(key, "method")]
pt <- rbind(pt, cd[, .(country, sex, method = "coda", cause, est = NA_real_, w, rel = 100 * w * coda)]); stopifnot(!anyNA(pt$rel), wt[, sum(w), by = key][, max(abs(V1 - 1))] < 1e-8, pt[, sum(rel), by = c(key, "method")][, max(abs(V1))] < 1e-8)
fwrite(pt[, .(country, sex, method, cause, w, contribution = est / 100, partition = rel / 100)], paste0("output/tables/methods_partition", h_sfx, ".csv"))
q <- pt[, .(v = sum(rel)), by = .(country, sex, method, group = grp(cause))][, row := factor(pn(country, sex), ord)]; oth <- c("G", "fixed_age", "joint", "joint_ap", "age_cohort")
p3 <- ggplot(q[method %in% oth, .(lo = min(v), hi = max(v)), by = .(row, group)]) + geom_vline(xintercept = 0, linewidth = .4, colour = ink2) + geom_linerange(aes(y = row, xmin = lo, xmax = hi, colour = "o"), linewidth = 2.8) +
  geom_point(data = q[method == "H"], aes(v, row, colour = "h"), shape = 21, size = 2.6, stroke = .8, fill = NA) + geom_point(data = q[method == "coda"], aes(v, row, colour = "c"), size = 1.1) + facet_wrap(~group, nrow = 2) +
  scale_colour_manual(values = c(h = blue, c = orange, o = "#cfcfcf"), breaks = c("h", "c", "o"), labels = c("H", "CoDA", "Range of G, fixed-age G, both joint models and age x cohort"), name = NULL, guide = guide_legend(override.aes = list(shape = c(21, 16, NA), linetype = c(0, 0, 1), linewidth = c(0, 0, 2.8), size = c(2.6, 1.8, 1)))) +
  scale_x_continuous(breaks = seq(-40, 40, 5)) + th + theme(panel.spacing.x = unit(12, "pt")) +
  labs(x = "Contribution of the cause minus its weight in H times the total (log points x 100)", y = NULL, caption = "Right of zero: the cause contributes more to the total than its weight in H alone would give. The causes add up to zero in every method.")
ggsave(png_of("_partition"), p3, width = 13, height = 10, dpi = 170, bg = "white")

# ---- agreement with H by cause -------------------------------------------------------------
hq <- function(m) ifelse(m == "improvement", "H_quad", "H"); z <- merge(pt[!method %in% c("H", "H_quad")][, hm := hq(method)], pt[method %in% c("H", "H_quad"), .(country, sex, cause, hm = method, h = est, hrel = rel)], by = c(key, "cause", "hm"))
ag <- z[, .(r_partition = cor(rel, hrel), moved = sum(abs(rel - hrel)) / 2, moved_of = sum(abs(hrel)) / 2, top_partition = cause[which.max(rel)] == cause[which.max(hrel)], r_contribution = cor(est, h), top_contribution = cause[which.max(est)[1]] == cause[which.max(h)],
  gap_cause = cause[which.max(abs(est - h))[1]], gap = (est - h)[which.max(abs(est - h))[1]]), by = c(key, "method")]
fwrite(copy(ag)[, `:=`(moved = moved / 100, moved_of = moved_of / 100, gap = gap / 100)], paste0("output/tables/methods_agreement", h_sfx, ".csv"))

# ---- values drawn, and where the methods part ------------------------------------------
options(width = 230); rd <- function(x) x[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)]; w <- dcast(m, country + sex ~ factor(method, c(names(ml), "H_quad")), value.var = "est"); say("log points x 100"); print(rd(w[order(-H)]))
s <- merge(m[!method %in% c("H", "H_quad")], m[method %in% c("H", "H_quad"), .(country, sex, hm = method, h = est, hse = se)], by = key, allow.cartesian = TRUE)[hm == hq(method)]
say("each method against H (improvement rates: against H without a quadratic trend)"); print(s[, .(mean_diff = round(mean(est - h), 1), max_diff = round(max(abs(est - h)), 1), r = round(cor(est, h), 2), rank_r = round(cor(est, h, method = "spearman"), 2), opposite_sign = sum(est * h < 0), opposite_and_both_clear = sum(est * h < 0 & abs(est) > 1.96 * se & abs(h) > 1.96 * hse)), by = .(method = factor(method, names(ml)))][order(method)])
kc <- c("H", oth, "coda", "H_quad", "improvement"); say("contribution by cause, mean of the populations"); print(rd(dcast(pt[method != "coda"], cause ~ factor(method, kc), value.var = "est", fun.aggregate = mean)))
say("partition by cause, mean of the populations"); print(rd(dcast(pt, cause ~ factor(method, kc), value.var = "rel", fun.aggregate = mean)))
say("agreement with H by cause: median and lowest correlation over causes, log points moved between causes, populations with the same leading cause"); print(ag[, .(r = round(median(r_partition), 3), r_min = round(min(r_partition), 2), lowest = pn(country, sex)[which.min(r_partition)], moved = round(mean(moved), 1), moved_max = round(max(moved), 1), of = round(mean(moved_of), 1), same_top = sum(top_partition), r_contr = round(median(r_contribution), 3), same_top_contr = sum(top_contribution), n = .N), by = .(method = factor(method, kc))][order(method)])
say("cause behind the gap to H in the total: how often, mean gap in that cause"); print(ag[method != "coda", .(n = .N, gap = round(mean(gap), 1)), by = .(method = factor(method, kc), gap_cause)][order(method, -n)][, .SD[1:min(3, .N)], by = method])

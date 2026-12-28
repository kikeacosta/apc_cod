# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 42. Figures and worked examples of the methods document on H
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# H is defined in index_functions.R and computed in 33. this script refits it for
# US and Spanish men (finer causes), stops if the result differs from the tables
# of 33, and checks every property that the document states:
#   lines    a line moved between age, period and cohort leaves the fitted deaths
#            and the contrast of every cause as they are
#   split    contributions add up to H
#   G        G(c) = -log sum_k s_k(c) exp(-C_k(c)), s_k the cohort's own shares
#   bridge   from H to G: average in logs or of ratios, then weights by cohort
#   strict   strict H = H + 441 b, b the coefficient of c^2 in H(c); same split; a
#            quadratic added to every cause leaves it as it is; the example where
#            mortality changes at different speeds by age gives H +11, strict H 0
#   tests    numbers quoted from the tests of 35e-35h and 43b (16 causes, 5 causes)
# symmetric weights since 2026-12-26 (h_weights): tables with suffix _sym and those of 47.
# reads the finer fits directly, so it runs without WHO_CAUSES (guard of 00)
# run     Rscript code/42_H_method_figures.R fit usa     (after 33 with both lists, 35g copy, 35h and 45, all with H_WEIGHTS=symmetric; 35b, 35e, 35f, 43b, 47)
#         Rscript code/42_H_method_figures.R fit spain   (slow, once; can run side by side)
#         Rscript code/42_H_method_figures.R             (figures and numbers, seconds)
# output  output/fits/Hdoc_{usa,spain}.rds
#         figures/Hdoc_{lexis,lines,weights,buildup,skyline,methods,populations}.png
#         output/tables/Hdoc_{causes,bridge,strict}.csv; numbers of the text in the log
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R"); source("code/joint_functions.R"); source("code/index_functions.R")
options(width = 200); stopifnot(!who_fine)
blue <- "#2a78d6"; red <- "#d0453e"; ink <- "#191919"; ink2 <- "#666666"; pale <- "#e9e9e9"; xs <- index_xs; con <- index_contrast(xs); r1 <- function(x) sprintf("%.1f", x); sg <- function(x) sub("-", "\u2212", sprintf("%+.1f", x))
th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = .3, colour = "#ececec"), axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), strip.text = element_text(face = "bold", hjust = 0, colour = ink, size = 11.5),
  plot.title = element_text(face = "bold", size = 12, colour = ink), plot.subtitle = element_text(colour = ink2, size = 10.5), plot.title.position = "plot", legend.position = "top", legend.justification = "left", plot.margin = margin(6, 12, 6, 6))
grp3 <- data.table(g = c("Older neighbours", "Boom cohorts", "Younger neighbours"), lo = c(1925, 1946, 1967), hi = c(1943, 1964, 1985)); save_png <- function(n, p, w, h) ggsave(paste0("figures/Hdoc_", n, ".png"), p, width = w, height = h, dpi = 200, bg = "white")

# ---- fits of H, US and Spanish men -----------------------------------------------------------
cs <- setdiff(c(setdiff(who_causes, names(fine_groups)), unique(fine_map$group)), "covid"); stopifnot(length(cs) == 38)
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
fit_pop <- function(ct, sx = "m") {
  fits <- readRDS("data_inter/fits_who_fine.rds"); ks <- Filter(function(k) is_live(fits[[paste(ct, sx, k, sep = "|")]]), cs); key <- paste(ct, sx, ks, sep = "|"); f0 <- fits[key]; rm(fits); invisible(gc()); d <- f0[[1]]$data; co <- d$year - d$age; grid <- f0[[1]]$spec$cohort_grid; y0 <- icd10[country == ct]$y0
  Y <- sapply(f0, function(f) f$data$deaths); ds <- index_design(d, grid, y0); M <- setNames(lapply(seq_along(ks), function(j) { r <- reml_fit(Y[, j], d$pop, ds); index_fit(Y[, j], d, ds, r$sp, r$b) }), key)
  V <- joint_cohort_vcov(M, ct, sx, ks); w <- h_weights(Y, co); e <- index_est(M, w, con, V); C <- detrend_matrix(xs) %*% sapply(M, curv); colnames(C) <- ks
  ref <- fread("output/tables/refine_H_main_fine_sym.csv")[country == ct & sex == sx & version == "main"]; stopifnot(abs(ref$est - e$total) < 1e-6, abs(ref$se - e$se) < 1e-6, abs(sum(e$part) - e$total) < 1e-12)
  cv <- index_est(M, w, detrend_matrix(xs), V); M <- lapply(M, function(f) { f[c("X", "vcov")] <- NULL; f })                         # keep the file small
  list(ct = ct, ks = ks, M = M, w = w, e = e, C = C, d = d, co = co, Y = Y, ds = ds[c("X", "UC")], curve = cv[c("total", "se")], delta = as.vector(con %*% C))
}
args <- commandArgs(TRUE); file_fit <- function(ct) paste0("output/fits/Hdoc_", ct, ".rds")
if (length(args) && args[1] == "fit") { t0 <- Sys.time(); saveRDS(fit_pop(args[2]), file_fit(args[2])); say("saved", args[2], round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "seconds"); quit("no") }
us <- readRDS(file_fit("usa")); es <- readRDS(file_fit("spain")); say("H equals the tables of 33: US men", r1(100 * us$e$total), "Spanish men", r1(100 * es$e$total))
say("deaths of cohorts 1946-1964 in the window, US men:", format(round(sum(us$Y[us$co %in% 1946:1964, ])), big.mark = ","), "Spanish men:", format(round(sum(es$Y[es$co %in% 1946:1964, ])), big.mark = ","), "| causes", length(us$ks), length(es$ks))

# ---- 1. the three groups of cohorts in the observed window ---------------------------------
clip <- function(lo, hi) {                                                     # cohorts lo to hi + 1 inside ages 20-80, 1979-2020
  y <- seq(1979, 2020, .05); a0 <- pmax(20, y - hi - 1); a1 <- pmin(80, y - lo); k <- a1 > a0; data.table(x = c(y[k], rev(y[k])), y = c(a0[k], rev(a1[k])))
}
lx <- grp3[, clip(lo, hi), by = g]; lab <- data.table(x = c(1988, 1997.5, 2009), y = c(1988 - 1934.5, 1997.5 - 1955.5, 2009 - 1976.5), l = c("1925\u20131943", "1946\u20131964", "1967\u20131985"))
p <- ggplot(lx, aes(x, y)) + annotate("rect", xmin = 1979, xmax = 2020, ymin = 20, ymax = 80, fill = "#f6f6f6", colour = "#b5b5b5", linewidth = .4) + geom_polygon(aes(group = g, fill = g)) + geom_text(data = lab, aes(label = l), angle = 45, colour = c(ink, "white", ink), fontface = "bold", size = 4.3) +
  scale_fill_manual(values = c("Older neighbours" = "#c9c9c9", "Boom cohorts" = blue, "Younger neighbours" = "#c9c9c9"), guide = "none") + coord_equal(xlim = c(1979, 2020), ylim = c(20, 80), expand = FALSE, clip = "off") + scale_x_continuous(breaks = seq(1980, 2020, 10)) + scale_y_continuous(breaks = seq(20, 80, 10)) + labs(x = "Year of death", y = "Age") + th + theme(plot.margin = margin(8, 16, 6, 6))
ob <- lx[, .(a0 = min(y), a1 = max(y)), by = g][, l := factor(lab$l, rev(lab$l))]; print(ob)                      # ages seen for at least one cohort of the group
pb <- ggplot(ob, aes(y = l)) + geom_linerange(aes(xmin = a0, xmax = a1, colour = g), linewidth = 9) + geom_text(aes(x = a0 + 1.5, label = sprintf("%.0f to %.0f", a0, a1)), hjust = 0, size = 4, fontface = "bold", colour = c(ink, "white", ink)) + scale_colour_manual(values = c("Older neighbours" = "#c9c9c9", "Boom cohorts" = blue, "Younger neighbours" = "#c9c9c9"), guide = "none") +
  scale_x_continuous(breaks = seq(20, 80, 10), limits = c(20, 80)) + labs(x = "Age", y = NULL, title = "Ages at which each group is observed") + th + theme(axis.text.y = element_text(colour = ink, size = 11), panel.grid.major.y = element_blank())
save_png("lexis", (p + labs(title = "Data window")) + (pb / plot_spacer() + plot_layout(heights = c(1, .9))) + plot_layout(widths = c(1, 1.5)), 9, 5.4)

# ---- check: lines. eta + lam * (c - p + a) is the same eta -------------------------------------
chk <- function(o, k, lam) {
  f <- o$M[[match(k, o$ks)]]; d <- o$d; b <- f$coef; bl <- f$block; ages <- sort(unique(d$age)); X <- o$ds$X; pbar <- mean(unique(d$year)); A <- b[bl == "A"] + lam * (ages - mean(ages)); dr <- b[bl == "d"] - lam; Cn <- curv(f, f$spec$cohort_grid) + lam * (f$spec$cohort_grid - (pbar - mean(ages)))
  eta <- A[match(d$age, ages)] + dr * (d$year - pbar) + as.vector(X$P %*% b[bl == "P"]) + as.vector(X$step %*% b[bl == "step"]) + Cn[match(o$co, f$spec$cohort_grid)]
  c(change_in_fit = max(abs(exp(eta) * d$pop / f$data$fitted - 1)), contrast_before = sum(con * curv(f)), contrast_after = sum(con * Cn[match(xs, f$spec$cohort_grid)]))
}
z <- sapply(c(-.03, .03), function(l) chk(es, "lung_cancer", l)); print(signif(z, 6)); stopifnot(z[1, ] < 1e-8, abs(z[2, ] - z[3, ]) < 1e-10)

# ---- 2. what is known about one cause: height above the line between neighbours ------------------
k <- match("lung_cancer", es$ks); base <- es$C[, k]; ln <- c(-.02, 0, .02); lv <- c("Trend moved to cohorts: falling", "Trend left in period", "Trend moved to cohorts: rising")
g2 <- rbindlist(lapply(1:3, function(i) data.table(cohort = xs, y = 100 * (base + ln[i] * (xs - 1955)), v = factor(lv[i], lv))))
mn <- g2[, .(m = c(mean(y[cohort %in% 1925:1943]), mean(y[cohort %in% 1946:1964]), mean(y[cohort %in% 1967:1985])), x = c(1934, 1955, 1976)), by = v]; ch <- mn[, .(y0 = m[1], y1 = m[3], mid = (m[1] + m[3]) / 2, top = m[2]), by = v]; stopifnot(abs(ch$top - ch$mid - 100 * es$delta[k]) < 1e-8)
rc <- CJ(v = factor(lv, lv), i = 1:3)[, `:=`(lo = grp3$lo[i] - .5, hi = grp3$hi[i] + .5, f = c("n", "b", "n")[i])]
p <- ggplot(g2, aes(cohort, y)) + geom_rect(data = rc, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = f), inherit.aes = FALSE) + scale_fill_manual(values = c(n = "#efefef", b = "#dce9f8"), guide = "none") + geom_line(linewidth = .8, colour = ink) +
  geom_segment(data = ch, aes(x = 1934, xend = 1976, y = y0, yend = y1), linetype = "22", colour = ink2, linewidth = .6) + geom_segment(data = ch, aes(x = 1955, xend = 1955, y = mid, yend = top), colour = red, linewidth = 1.1) + geom_point(data = mn, aes(x, m), size = 2.6, shape = 21, fill = ink, colour = "white", stroke = .8) +
  geom_text(data = ch, aes(1955, mid - 26, label = sg(top - mid)), colour = red, fontface = "bold", size = 4.6) + facet_wrap(~v) + scale_x_continuous(breaks = c(1934, 1955, 1976)) + labs(x = "Birth cohort", y = "Cohort effect (log points \u00d7 100)") + th + theme(panel.grid.major.x = element_blank(), panel.spacing.x = unit(14, "pt"))
save_png("lines", p, 9, 3.8); say("lung cancer, Spanish men: contrast", sg(100 * es$delta[k]), "in all three")

# ---- 3. toy: two causes, no bend in either --------------------------------------------------------
x <- 1925:1985; tw <- list("Same weights for every cohort" = rep(.5, length(x)), "Weights that change over cohorts" = .5 - .25 / 21 * (x - 1955)); CA <- -.02 * (x - 1955); ct3 <- index_contrast(x)
t3 <- rbindlist(lapply(names(tw), function(n) data.table(cohort = x, w = tw[[n]], avg = 100 * tw[[n]] * CA, n = factor(n, names(tw))))); toy <- t3[, .(contrast = sum(ct3 * avg)), by = n]; print(toy); stopifnot(abs(toy$contrast - c(0, -10.5)) < 1e-8)
gx <- -log(tw[[2]] * exp(-CA) + 1 - tw[[2]]); say("same toy with the exact formula of G:", r1(100 * sum(ct3 * gx)), "| trend rising instead:", r1(100 * sum(ct3 * -log(tw[[2]] * exp(CA) + 1 - tw[[2]]))))
a3 <- rbind(t3[, .(cohort, y = 100 * w, n, s = "Share of cause A in the average (%)")], t3[, .(cohort, y = avg, n, s = "Average cohort effect (log points \u00d7 100)")]); sl <- unique(a3$s)
pw <- ggplot(t3, aes(cohort, 100 * w)) + geom_area(fill = "#dce9f8") + geom_line(colour = blue, linewidth = 1.1) + facet_wrap(~n, ncol = 1) + scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) + scale_x_continuous(breaks = c(1934, 1955, 1976)) + labs(x = "Birth cohort", y = NULL, title = "Weight of cause A (%)") + th
m3 <- t3[, .(m = c(mean(avg[cohort %in% 1925:1943]), mean(avg[cohort %in% 1946:1964]), mean(avg[cohort %in% 1967:1985])), x = c(1934, 1955, 1976)), by = n]; c3 <- m3[, .(y0 = m[1], y1 = m[3], mid = (m[1] + m[3]) / 2, top = m[2]), by = n][, lb := ifelse(abs(top - mid) < 1e-8, "0", sg(top - mid))]
pa <- ggplot(t3, aes(cohort, avg)) + geom_hline(yintercept = 0, colour = "#b5b5b5", linewidth = .4) + geom_line(linewidth = .9, colour = ink) + geom_segment(data = c3, aes(x = 1934, xend = 1976, y = y0, yend = y1), linetype = "22", colour = ink2, linewidth = .6) + geom_segment(data = c3[lb != "0"], aes(x = 1955, xend = 1955, y = mid, yend = top), colour = red, linewidth = 1.1) +
  geom_point(data = m3, aes(x, m), size = 2.6, shape = 21, fill = ink, colour = "white", stroke = .8) + geom_text(data = c3, aes(1957.5, mid + 6, label = lb), hjust = 0, colour = red, fontface = "bold", size = 4.6) + facet_wrap(~n, ncol = 1) + scale_x_continuous(breaks = c(1934, 1955, 1976)) + labs(x = "Birth cohort", y = NULL, title = "Average effect of the two causes (log points \u00d7 100)") + th
save_png("weights", pw + pa + plot_layout(widths = c(1, 1.35)), 8.6, 5)

# ---- 4. from causes to H: US men ---------------------------------------------------------------------
grp <- function(k) fcase(k == "hiv", "HIV/AIDS", k == "overdose", "Drug overdose", k == "infectious", "Other infectious", k == "lung_cancer", "Lung cancer", k %in% fine_map[parent == "other_neoplasms", group], "Other neoplasms", k %in% c("circulatory", "diabetes"), "Circulatory & diabetes", k == "liver", "Liver cirrhosis",
  k %in% c("suicide", "homicide", "transport", "other_external"), "Other external", default = "All other")
tab <- function(o) data.table(country = o$ct, cause = o$ks, group = grp(o$ks), w = o$w, delta = o$delta, part = as.vector(o$e$part), se = as.vector(o$e$part_se))
ca <- rbind(tab(us), tab(es)); stopifnot(ca[, max(abs(w * delta - part))] < 1e-10); fwrite(ca, "output/tables/Hdoc_causes.csv"); gr <- ca[, .(w = sum(w), part = sum(part), delta = sum(part) / sum(w)), by = .(country, group)]
say("by group (share %, effect, contribution)"); print(gr[order(country, -delta), .(country, group, share = round(100 * w, 1), effect = round(100 * delta, 1), contribution = round(100 * part, 2))]); say("largest single causes"); print(ca[order(-abs(part)), .SD[1:12, .(cause, share = round(100 * w, 1), effect = round(100 * delta, 1), contribution = round(100 * part, 1), se = round(100 * se, 1))], by = country])
wc <- melt(data.table(cohort = xs, sweep(us$C, 2, us$w, "*")), "cohort", variable.name = "cause", value.name = "y")[, .(y = 100 * sum(y)), by = .(cohort, group = grp(as.character(cause)))]; o1 <- gr[country == "usa"][order(-part), group]; wl <- gr[country == "usa"][match(o1, group), sprintf("%s\nweight %s%%, %s", group, r1(100 * w), sg(100 * part))]; wc[, f := factor(wl[match(group, o1)], wl)]
bands <- function(p) Reduce(`+`, lapply(1:3, function(i) annotate("rect", xmin = grp3$lo[i] - .5, xmax = grp3$hi[i] + .5, ymin = -Inf, ymax = Inf, fill = c("#efefef", "#dce9f8", "#efefef")[i])), p) + geom_hline(yintercept = 0, colour = "#b5b5b5", linewidth = .4)
p1 <- bands(ggplot(wc, aes(cohort, y))) + geom_line(linewidth = .8, colour = ink) + facet_wrap(~f, ncol = 5) + scale_x_continuous(breaks = c(1934, 1955, 1976), limits = c(1915, 1995)) + labs(x = NULL, y = "Weight \u00d7 effect", title = "Each cause: cohort effect times its fixed weight") + th + theme(strip.text = element_text(size = 9.5, lineheight = 1.05), axis.text.x = element_text(size = 8.5), panel.grid.major.x = element_blank())
hc <- data.table(cohort = xs, H = 100 * us$curve$total, se = 100 * us$curve$se); hm <- c(mean(hc[cohort %in% 1925:1943, H]), mean(hc[cohort %in% 1946:1964, H]), mean(hc[cohort %in% 1967:1985, H])); hd <- (hm[1] + hm[3]) / 2; stopifnot(abs(hm[2] - hd - 100 * us$e$total) < 1e-8, abs(wc[, sum(y), by = cohort]$V1 - hc$H) < 1e-8)
p2 <- bands(ggplot(hc, aes(cohort, H))) + geom_ribbon(aes(ymin = H - 1.96 * se, ymax = H + 1.96 * se), fill = blue, alpha = .22) + geom_line(linewidth = 1, colour = blue) + annotate("segment", x = 1934, xend = 1976, y = hm[1], yend = hm[3], linetype = "22", colour = ink2, linewidth = .6) + annotate("segment", x = 1955, xend = 1955, y = hd, yend = hm[2], colour = red, linewidth = 1.1) +
  annotate("point", x = c(1934, 1955, 1976), y = hm, size = 2.8, shape = 21, fill = ink, colour = "white", stroke = .8) + annotate("text", x = 1956.5, y = hd + 1.6, label = paste("H =", sg(100 * us$e$total)), hjust = 0, colour = red, fontface = "bold", size = 4.6) + annotate("text", x = c(1934, 1955, 1976), y = Inf, vjust = 1.6, label = c("1925\u20131943", "1946\u20131964", "1967\u20131985"), colour = ink2, size = 3.5) +
  scale_x_continuous(breaks = seq(1915, 1995, 10), limits = c(1915, 1995)) + labs(x = "Birth cohort", y = "H(c)", title = "Their sum: H(c), with 95% interval") + th + theme(panel.grid.major.x = element_blank())
save_png("buildup", p1 / p2 + plot_layout(heights = c(1.35, 1)), 9.4, 8)

# ---- 5. share x effect = contribution ------------------------------------------------------------------
sk <- gr[order(country, -delta)][, x1 := 100 * cumsum(w), by = country][, x0 := x1 - 100 * w][, `:=`(xm = (x0 + x1) / 2, y = 100 * delta, a = 100 * part, pop = factor(country, c("usa", "spain"), c("US men", "Spanish men")))]
tl <- data.table(pop = factor(c("US men", "Spanish men"), levels(sk$pop)), H = 100 * c(us$e$total, es$e$total)); print(sk[, .(pop, group, x0 = round(x0, 1), x1 = round(x1, 1), y = round(y, 1), a = round(a, 1))])
# label positions, by hand: hjust 0 = beside or above with a thin leader; wide bars have two lines, inside or just above
lb <- rbind(data.table(pop = "US men", group = c("HIV/AIDS", "Drug overdose", "Other infectious", "Lung cancer", "Liver cirrhosis", "All other", "Other external", "Other neoplasms", "Circulatory & diabetes"), lx = c(3.1, 7.1, 9.3, 12.5, 18, NA, NA, NA, NA), ly = c(81, 56, 36, 29.5, 23, 14.5, 13.5, 13.5, -5.4), lead = c(0, 0, 0, 1, 1, 0, 0, 0, 0)),
  data.table(pop = "Spanish men", group = c("HIV/AIDS", "Lung cancer", "Drug overdose", "Liver cirrhosis", "Other infectious", "Other neoplasms", "All other", "Other external", "Circulatory & diabetes"), lx = c(3.6, NA, 17.5, 18.8, 20.2, NA, NA, NA, NA), ly = c(104, 42, 68, 50, 34, 10.5, 8.6, 14, 14), lead = c(0, 0, 1, 0, 0, 0, 0, 0, 0)))
sk <- merge(sk[, pop := as.character(pop)], lb, by = c("pop", "group")); stopifnot(nrow(sk) == 18)
sky <- function(pp) {
  s <- sk[pop == pp]; h <- tl[as.character(pop) == pp, H]; wd <- s[is.na(lx)]; nr <- s[!is.na(lx)]
  ggplot(s) + geom_rect(aes(xmin = x0, xmax = x1, ymin = 0, ymax = y, fill = y > 0), colour = "white", linewidth = .7) + geom_hline(yintercept = 0, colour = ink2, linewidth = .4) + annotate("segment", x = 0, xend = 100, y = h, yend = h, colour = ink, linetype = "22", linewidth = .6) + annotate("text", x = 100, y = h, vjust = -.7, hjust = 1, label = paste("mean height = H =", sg(h)), size = 3.9, fontface = "bold", colour = ink) +
    geom_segment(data = nr[lead == 1], aes(x = xm, xend = lx - .3, y = y + .5, yend = ly - 1), colour = "#a8a8a8", linewidth = .3) + geom_text(data = nr, aes(lx, ly, label = sprintf("%s  %s", group, sg(a))), hjust = 0, size = 3.6, colour = ink) + geom_text(data = wd, aes(xm, ly, label = sprintf("%s\n%s", group, sg(a))), size = 3.6, lineheight = .95, colour = ink) +
    scale_fill_manual(values = c("TRUE" = "#f0a8a3", "FALSE" = "#a9c9f0"), guide = "none") + scale_x_continuous(breaks = seq(0, 100, 25), labels = function(v) paste0(v, "%"), limits = c(0, 100.5), expand = c(0, 0)) + scale_y_continuous(expand = expansion(mult = c(.04, .06))) + labs(x = if (pp == "Spanish men") "Weight of the cause" else NULL, y = "Effect (log points \u00d7 100)", title = pp) + th + theme(panel.grid.major.x = element_blank())
}
save_png("skyline", sky("US men") / sky("Spanish men"), 9, 7.6)

# ---- strict H: the same comparison without the quadratic trend over cohorts ---------------------------------
z2 <- (xs - 1955)^2; cs2 <- index_strict(con, xs); b2 <- function(v) lm.fit(cbind(1, xs - 1955, z2), v)$coefficients[[3]]; stopifnot(abs(sum(con * xs^2) + 441) < 1e-8)                 # comparison of c^2
sth <- fread("output/tables/refine_H_strict_sym.csv")[list == 38 & version == "main"]; sf <- function(v, se) sprintf("%s (%s to %s)", r1(100 * v), r1(100 * (v - 1.96 * se)), r1(100 * (v + 1.96 * se)))
for (o in list(us, es)) {
  h <- as.vector(o$C %*% o$w); ref <- sth[country == o$ct & sex == "m"]; sk1 <- apply(o$C, 2, function(v) sum(con * v) + 441 * b2(v)); set.seed(1); qd <- outer(xs, rnorm(length(o$w), 0, .01)) + outer(z2, rnorm(length(o$w), 0, .001))
  stopifnot(abs(sum(con * h) + 441 * b2(h) - ref$strict) < 1e-8, abs(sum(cs2 * h) - ref$strict) < 1e-8, abs(sum(o$w * sk1) - ref$strict) < 1e-8, max(abs(cs2 %*% (o$C + qd) - cs2 %*% o$C)) < 1e-10, max(abs(con %*% (o$C + qd) - con %*% o$C)) > .01)
  say("strict H", o$ct, "men:", sf(ref$strict, ref$strict_se), "| H", sf(ref$H, ref$H_se), "| share", round(ref$strict / ref$H, 2), "| b x 100:", signif(100 * b2(h), 3))
}
# example: no cohort effect; mortality falls 2% a year at age 30, not at all at 70, on a line. exact algebra, then the cause model of H fitted to those deaths
ex <- copy(us$d); ey <- ex$year - mean(unique(ex$year)); eta <- -.02 * (70 - ex$age) / 40 * ey; ec <- (us$co - 1955)^2; al <- lm.fit(cbind(model.matrix(~ factor(ex$age) + factor(ex$year)), us$co, ec), eta); g2 <- tail(al$coefficients, 1); stopifnot(max(abs(al$residuals)) < 1e-10, abs(g2 + .00025) < 1e-10)
dy <- exp(-9 + .08 * (ex$age - 22) + eta) * ex$pop * 5; dsx <- index_design(ex, us$M[[1]]$spec$cohort_grid, NULL); rx <- reml_fit(dy, ex$pop, dsx); cx <- curv(index_fit(dy, ex, dsx, rx$sp, rx$b)); toy2 <- 100 * c(exact = -441 * g2[[1]], H = sum(con * cx), strict = sum(cs2 * cx)); say("different speeds by age, no cohort effect"); print(round(toy2, 3)); stopifnot(abs(toy2 - c(11.025, 11.025, 0)) < .05)
nc <- fread("output/tables/methods_neutral_copy_sym.csv"); pt2 <- fread("output/tables/age_speed_test_sym.csv")[effect == "shared" & world == "own", .(H = mean(truth_H), strict = mean(truth_Hq))]; say("planted bump, the same in every cause: H", r1(pt2$H), "strict H", r1(pt2$strict))
ms <- sth[sex == "m"]; fwrite(rbind(data.table(case = "different speeds by age, no cohort effect", H = toy2[["H"]], strict = toy2[["strict"]]), data.table(case = "planted bump, same in every cause", pt2), ms[country %in% c("usa", "spain"), .(case = paste(country, "men"), H = 100 * H, H_lo = 100 * (H - 1.96 * H_se), H_hi = 100 * (H + 1.96 * H_se), strict = 100 * strict, strict_lo = 100 * (strict - 1.96 * strict_se), strict_hi = 100 * (strict + 1.96 * strict_se))], fill = TRUE), "output/tables/Hdoc_strict.csv")

# ---- 7. H and strict H in 24 populations, 38 causes (Colombia 16) ---------------------------------------------
fine16 <- function(a, b) rbind(a, b[country == "colombia"], fill = TRUE); hm <- rbind(fine16(fread("output/tables/refine_H_main_fine_sym.csv"), fread("output/tables/refine_H_main_sym.csv")), fine16(fread("output/tables/refine_H_main_fine.csv"), fread("output/tables/refine_H_main.csv"))[version == "main"][, version := "w_boom"], fill = TRUE); st <- fine16(sth, fread("output/tables/refine_H_strict_sym.csv")[list == 16 & version == "main"]); lc <- c(usa = "US", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium", italy = "Italy", spain = "Spain", colombia = "Colombia", australia = "Australia", japan = "Japan", hungary = "Hungary")
nm <- function(ct, sx) paste0(lc[ct], ifelse(sx == "m", " men", " women"), ifelse(ct == "colombia", " (16 causes)", "")); m0 <- hm[version == "main"][st, on = .(country, sex)]; stopifnot(nrow(m0) == 24, !anyNA(lc[m0$country]), abs(m0$est - m0$H) < 1e-6, abs(m0$se - m0$H_se) < 1e-6); lv7 <- m0[order(est), nm(country, sex)]
pp <- rbind(m0[, .(row = nm(country, sex), est, se, m = "H", dy = 0)], m0[, .(row = nm(country, sex), est = strict, se = strict_se, m = "Strict H", dy = -.36)])[, y := match(row, lv7) + dy]; vl <- c(w_boom = "Weights: cohorts 1946\u20131964", w_all = "Weights: all deaths", w_30_59 = "Weights: ages 30\u201359", near = "Nearer neighbours", no_step = "No ICD-10 step", old_knots = "Original knots"); vv <- hm[version != "main"][, `:=`(y = match(nm(country, sex), lv7), v = factor(vl[version], vl))]; stopifnot(!anyNA(vv$v), vv[, uniqueN(v)] == 6)
p7 <- ggplot(pp, aes(100 * est, y)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .4) + geom_point(data = vv, aes(shape = v), size = 1.9, colour = "#8a8a8a", stroke = .6) + geom_linerange(aes(xmin = 100 * (est - 1.96 * se), xmax = 100 * (est + 1.96 * se), colour = m), linewidth = .8) + geom_point(aes(colour = m), size = 2.5) +
  scale_colour_manual(values = c(H = blue, "Strict H" = "#eb6834"), name = NULL) + scale_shape_manual(values = c(3, 4, 5, 0, 1, 2), name = "H, one choice changed") + scale_y_continuous(breaks = seq_along(lv7) - .15, labels = lv7, expand = expansion(add = c(.5, .4))) + guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  labs(x = "Mortality of cohorts 1946\u20131964 relative to their neighbours (log points \u00d7 100), 95% intervals", y = NULL) + th + theme(axis.text.y = element_text(colour = ink, size = 10.5), panel.grid.major.y = element_blank(), legend.box = "vertical", legend.box.just = "left", legend.location = "plot", legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(2, "pt"), legend.title = element_text(size = 10.5), legend.text = element_text(size = 10.5))
save_png("populations", p7, 9.4, 8.2)
clear <- hm[, .(lo = min(est / se)), by = .(country, sex)][lo > 1.96]; mc0 <- m0[clear, on = .(country, sex)]; say("every version of H above zero:", nrow(mc0), "| strict H above zero in", mc0[, sum(strict > 1.96 * strict_se)], "| not in:", mc0[strict <= 1.96 * strict_se, paste(nm(country, sex), sf(strict, strict_se))])

# ---- numbers quoted from the tests that do not start from our model (35e-35h) and from 43b --------------------
sc <- fread("output/tables/methods_neutral_scores.csv")[truth == "own"]; ce <- fread("output/tables/methods_neutral_cells.csv")[scen == "none" & world %in% c("leecarter", "inter", "improve", "shares")]; fl <- ce[, .(lo = r1(min(est)), hi = r1(max(est))), by = method]
say("scores on real deaths with an added effect (spike) and on Lee-Carter"); print(dcast(sc[world %in% c("spike", "leecarter") & !is.na(overall)], method ~ world, value.var = "overall")[, .(method, spike = round(spike), leecarter = round(leecarter))]); say("mean estimate on deaths from four models without a cohort effect"); print(fl); say("the same for APC-I and the all-cause model on deaths from our own type of model"); print(fread("output/tables/methods_neutral_cells.csv")[world == "additive" & scen == "none" & method %in% c("allcause", "apci", "H"), .(method, r1(est))])
ts <- fread("output/tables/age_speed_test_sym.csv")[effect == "none" & world != "own" & model %in% c("current", "full"), .(H = mean(H), strict = mean(Hq), n = .N), by = .(world, model)]; say("same four models, runs of 35h: H, strict H, and strict H with own speeds by age (full)"); print(ts[, .(H = paste(r1(min(H)), r1(max(H))), strict = paste(r1(min(strict)), r1(max(strict))), n = n[1]), by = model])
ar <- fread("output/tables/age_speed_real_sym.csv"); aw <- dcast(ar[what == "Hq" & model != "trend"], country + sex ~ model, value.var = c("est", "se"))[ar[what == "H" & model == "current", .(country, sex, H = est)], on = .(country, sex)][, `:=`(lo = est_full - 1.96 * se_full, hi = est_full + 1.96 * se_full)][, holds := lo > 0 & est_current > 0 & est_full >= .5 * est_current]
c16 <- rbind(fread("output/tables/refine_H_main_sym.csv"), fread("output/tables/refine_H_main.csv")[version == "main"])[, .(z = min(est / se)), by = .(country, sex)][z > 1.96]; a11 <- aw[c16, on = .(country, sex)]; say("clear penalties with 16 causes:", nrow(a11), "| hold:", sum(a11$holds), "| strict H left:", round(100 * a11[, sum(est_full) / sum(est_current)]), "% | strict H of H:", round(100 * a11[, sum(est_current) / sum(H)]), "%"); print(a11[, .(pop = nm(country, sex), H = r1(H), strict = r1(est_current), own_speeds = r1(est_full), holds)])
print(aw[paste(country, sex) %in% c("usa m", "usa f", "japan m", "italy f", "canada m", "canada f"), .(pop = nm(country, sex), H = r1(H), strict = r1(est_current), own_speeds = r1(est_full), lo = r1(lo), hi = r1(hi), holds)]); say("US men, false penalties of H without noise:", nc[country == "usa" & sex == "m" & group == "background", paste(r1(H), collapse = " ")], "| real", nc[country == "usa" & sex == "m" & group == "real", r1(H)])
lf <- fread("output/tables/methods_neutral_fit.csv")[, .(a = sum(additive), l = sum(lee_carter)), by = .(country, sex)]; say("our model fits better than Lee-Carter in", lf[, sum(a < l)], "of", nrow(lf)); say("five artificial causes: scores with all trends in period, and as planted"); print(dcast(fread("output/tables/artificial_score_sym.csv")[reading %in% c("period", "planted") & method %in% c("H", "G", "fixed_age", "joint")], method ~ reading, value.var = "overall")[, .(method, period = round(period), planted = round(planted))])

# ---- from H to G -----------------------------------------------------------------------------------------
bridge <- function(o) {
  D <- cohort_sums(sapply(o$M, function(f) f$data$fitted), o$co, xs); s <- D / rowSums(D); C <- o$C; W <- rep(1, length(xs)) %o% o$w; lg <- function(S, C) -log(rowSums(S * exp(-C))); G <- rowSums(kappa_of(D, C)); stopifnot(abs(lg(s, C) - G) < 1e-10)
  dr <- sapply(o$M, function(f) f$coef[f$block == "d"]); dr[o$ks == "hiv" | abs(dr) > .2] <- 0; L <- outer(xs - 1955, dr); cc <- function(v) 100 * sum(con * v)
  data.table(country = o$ct, step = c("H: fixed weights, average of log effects", "own weights of each cohort, average of log effects", "G: own weights, log of the average ratio", "G, half of each trend in cohorts", "G, all of each trend in cohorts", "H, half of each trend in cohorts", "H, all of each trend in cohorts", "fixed weights, log of the average ratio"),
    value = c(cc(C %*% o$w), cc(rowSums(s * C)), cc(G), cc(lg(s, C + L / 2)), cc(lg(s, C + L)), cc((C + L / 2) %*% o$w), cc((C + L) %*% o$w), cc(lg(W, C))))
}
br <- rbind(bridge(us), bridge(es)); print(dcast(br, step ~ country, value.var = "value")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)]); fwrite(br, "output/tables/Hdoc_bridge.csv"); G33 <- fread("output/tables/refine_H_G_fine.csv")[sex == "m"]
stopifnot(abs(br[country == "usa" & step %like% "^G", value] - 100 * unlist(G33[country == "usa", .(period, half, cohort)])) < 1e-4, abs(br[country == "spain" & step %like% "^G", value] - 100 * unlist(G33[country == "spain", .(period, half, cohort)])) < 1e-4)

# ---- 6. the same deaths under several methods (16 causes) ---------------------------------------------------
# H with symmetric weights; the other methods do not use them
hs <- fread("output/tables/refine_H_strict_sym.csv")[list == 16 & version == "main"]; hsc <- fread("output/tables/refine_H_strict_causes_sym.csv")[list == 16]
m <- rbind(fread("output/tables/methods_contrast.csv")[!method %in% c("H", "H_quad")], hs[, .(country, sex, method = "H", est = H, se = H_se, conv = TRUE)], hs[, .(country, sex, method = "H_quad", est = strict, se = strict_se, conv = TRUE)], fill = TRUE)[, est := 100 * est]; mc <- rbind(fread("output/tables/methods_causes.csv")[!method %in% c("H", "H_quad")], hsc[, .(country, sex, method = "H", cause, est = H)], fill = TRUE)[, est := 100 * est]; pl <- c(usa_m = "US men", spain_m = "Spanish men", france_f = "French women"); kl <- c(H = "H", G = "G", fixed_age = "Fixed-age G", joint = "Joint model", age_cohort = "Age \u00d7 cohort", improvement = "Improvement rates*", apci = "APC-I", allcause = "All-cause model")
to <- function(k) { z <- cause_grp[k]; fcase(z %in% c("Suicide", "Homicide", "Transport & other external"), "Other external causes", z %like% "^Other \\(|infectious", "Other", z %like% "^Liver", "Liver cirrhosis", rep(TRUE, length(z)), z) }
pal <- c("Circulatory & diabetes" = "#257de0", "Lung cancer" = "#f47230", "Other neoplasms" = "#00b894", "Liver cirrhosis" = "#6a4ce2", "Drug overdose" = "#ec4647", "Other external causes" = "#26b5e8", "HIV/AIDS" = "#ee7fac", "Other" = "#999999")
b <- mc[paste(country, sex, sep = "_") %in% names(pl) & method %in% names(kl), .(est = sum(est)), by = .(country, sex, method, group = factor(to(cause), names(pal)))]; stopifnot(!anyNA(b)); b[, `:=`(pop = factor(pl[paste(country, sex, sep = "_")], pl), yy = length(kl) + 1 - match(method, names(kl)))]; setorder(b, pop, yy, group); b[, x1 := cumsum(est), by = .(pop, yy, est > 0)][, x0 := x1 - est]
tt <- m[paste(country, sex, sep = "_") %in% names(pl) & method %in% names(kl)][, `:=`(pop = factor(pl[paste(country, sex, sep = "_")], pl), yy = length(kl) + 1 - match(method, names(kl)))]; tt <- merge(tt, b[, .(right = max(x1, 0)), by = .(pop, yy)], by = c("pop", "yy"), all.x = TRUE)[, xl := pmax(right, est, 0, na.rm = TRUE) + 1]
p <- ggplot(b) + geom_rect(aes(xmin = x0, xmax = x1, ymin = yy - .34, ymax = yy + .34, fill = group), colour = "white", linewidth = .25) + geom_vline(xintercept = 0, colour = ink2, linewidth = .4) + geom_point(data = tt, aes(est, yy), shape = 21, size = 2.4, fill = ink, colour = "white", stroke = .6) + geom_text(data = tt, aes(xl, yy, label = sg(est)), hjust = 0, size = 3.5, colour = ink) + facet_wrap(~pop) +
  scale_fill_manual(values = pal, name = NULL) + scale_y_continuous(breaks = length(kl):1, labels = kl, expand = expansion(add = .3)) + scale_x_continuous(expand = expansion(mult = c(.05, .24))) + labs(x = "Mortality of cohorts 1946\u20131964 relative to their neighbours (log points \u00d7 100)", y = NULL) + th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink, size = 10.5), legend.text = element_text(size = 9.5), legend.key.size = unit(11, "pt"), legend.location = "plot", panel.spacing.x = unit(14, "pt")) + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
save_png("methods", p, 10, 5.2)
print(dcast(tt, factor(method, names(kl)) ~ pop, value.var = "est", fun.aggregate = function(v) round(v[1], 1)))
# agreement with H over the 24 populations; the fixed-age G of Hungarian women is not estimable
key <- c("country", "sex"); s <- merge(m[!method %in% c("H", "H_quad")], m[method %in% c("H", "H_quad"), .(country, sex, hm = method, h = est)], by = key, allow.cartesian = TRUE)[hm == ifelse(method == "improvement", "H_quad", "H") & se < .1]
say("against H, 24 populations"); print(s[, .(n = .N, mean_diff = round(mean(est - h), 1), r = round(cor(est, h), 2), opposite_sign = sum(est * h < 0)), by = method])
ag <- fread("output/tables/symmetric_agreement.csv"); print(ag[!(method == "fixed_age" & country == "hungary" & sex == "f"), .(n = .N, moved = round(mean(moved), 1), of = round(mean(moved_of), 1), top_partition = sum(top_partition)), by = method]); say("scores of H and of always zero with symmetric weights (new) and with those of 1946-1964 (old)"); print(dcast(fread("output/tables/symmetric_scores.csv"), world + method ~ weights, value.var = "score")[, .(world, method, old = round(old), new = round(new))]); print(dcast(fread("output/tables/symmetric_cells.csv")[part == "false"], world ~ weights, value.var = "est")[, .(world, old = r1(old), new = r1(new))])
# simulations of 33, finer causes: contrast
sm <- fread("output/tables/refine_H_sim_fine_sym.csv")[what == "contrast"]; bad <- sm[conv == FALSE, unique(paste(pop, scen, sim))]; say("simulated data sets left out (a fit did not converge):", length(bad), "of", uniqueN(sm[, paste(pop, scen, sim)])); sm <- sm[!paste(pop, scen, sim) %in% bad]
print(sm[method != "H, knots of 14", .(truth = round(100 * mean(truth), 1), bias = round(100 * mean(est - truth), 1), rmse = round(100 * sqrt(mean((est - truth)^2)), 1), cover = round(100 * mean(abs(est - truth) < 1.96 * se))), by = .(scen, method)][order(method)])
print(sm[method == "H" & scen %like% "shared", .(truth = round(100 * mean(truth), 1), mean = round(100 * mean(est), 1), rmse = round(100 * sqrt(mean((est - truth)^2)), 1), cover = round(100 * mean(abs(est - truth) < 1.96 * se))), by = .(pop, scen)]); say("mean coverage", round(sm[method == "H", 100 * mean(abs(est - truth) < 1.96 * se)], 1))

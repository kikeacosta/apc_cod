# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 43b. Five artificial causes: scores, tables and figures
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# rules of the score: header of 43, fixed before the run. world 0 (drawn by
# hand) is only for the figure and never enters a score
# intervals: worlds drawn again 2000 times (bootstrap), the same for every method
# run     Rscript code/43b_artificial_scores.R [folder of finished worlds]
#         with a folder: a look at an unfinished run, nothing is written to output/
# weights H_WEIGHTS=symmetric (00_setup.R): H, CoDA and the truth of H with symmetric
#         weights (43 weights): effect = contribution / old weight. the other methods do
#         not use them. tables get the suffix _sym; without it, the figures of scores and
#         penalty get _1946_64
# output  output/tables/artificial_score.csv     scores by reading of the trends
#         output/tables/artificial_penalty.csv   error, bias and slope of the penalty
#         output/tables/artificial_curves.csv    share of the planted curves recovered
#         output/tables/artificial_slopes.csv    linear trends
#         output/tables/artificial_extra.csv     looked at after the run, not in the rules:
#                        error where the true penalty is small; false penalties over
#                        2 points with linear trends only; the two truths of G
#         figures/report_artificial_{example,scores}.png, figures/artificial_penalty.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); options(width = 200); args <- commandArgs(TRUE); trial <- length(args) > 0
o <- if (trial) { z <- lapply(list.files(args[1], full.names = TRUE), readRDS); lapply(setNames(nm = names(z[[1]])), function(n) rbindlist(lapply(z, `[[`, n))) } else readRDS("data_inter/artificial_sim.rds")
dir_t <- if (trial) tempdir() else "output/tables"; dir_f <- if (trial) args[2] else "figures"
ml <- c(H = "H (main measure)", G = "G", fixed_age = "Fixed-age G", joint = "Joint model (Camarda)", joint_ap = "Joint, age x period", age_cohort = "Age x cohort spline", improvement = "Improvement rates (Villegas)", allcause = "All-cause APC model", apci = "APC-I (Luo & Hodges)", coda = "CoDA", coda_clr = "CoDA, classical", zero = "Reference: always zero")
full <- names(ml)[1:7]; own <- c(H = "H", G = "G", fixed_age = "fixed_age", joint = "G", joint_ap = "G", age_cohort = "G", improvement = "improvement", allcause = "G", apci = "G", coda = "H", coda_clr = "H", zero = "H")
if (h_sym) {
  W <- fread("output/tables/artificial_weights.csv"); id <- c("world", "size", "step", "cause"); o$truth <- W[, c(id, "true"), with = FALSE][o$truth, on = id][, `:=`(H = true * H / w, w_H = true)][, true := NULL]; o$causes <- W[, c(id, "est"), with = FALSE][o$causes, on = id][, w_H := est][, est := NULL]
  o$causes[method == "H", part := w_H * part / w]; o$causes[method %in% c("coda", "coda_clr"), part := { e <- part / w; w_H * (e - sum(w_H * e)) }, by = .(world, size, step, method)]
  o$total[o$causes[method == "H", .(est = sum(part)), by = .(world, size, step, method)], on = .(world, size, step, method), est := i.est]; stopifnot(!anyNA(o$truth), !anyNA(o$causes), !anyNA(o$total))
} else { o$truth[, w_H := w]; o$causes[, w_H := w] }
file_of <- function(n) file.path(dir_t, paste0("artificial_", n, h_sfx, ".csv")); png_of <- function(n) file.path(dir_f, paste0(n, if (!h_sym && !trial) "_1946_64", ".png"))
ex <- o$example; ok <- o$total[world > 0, .(n = uniqueN(paste(size, step))), by = world][n == 6, world]; say("worlds with both sizes and the three steps:", length(ok), "| data sets with a fit not converged:", nrow(unique(o$total[world %in% ok & conv == FALSE, .(world, size, step)])), "of", 6 * length(ok))
for (n in c("truth", "total", "causes", "curves", "slopes")) o[[n]] <- o[[n]][world %in% ok]

# ---- errors of each method, by world -------------------------------------------------------
id <- c("world", "size", "step")
tr <- melt(o$truth, id.vars = c(id, "reading", "cause", "w", "w_H"), variable.name = "target", value.name = "t", variable.factor = FALSE)[, t := 100 * t]; tr[, `:=`(tot = sum(t), pt = t - (if (target[1] == "H") w_H else w) * sum(t)), by = c(id, "reading", "target")]      # weights of the split as in 35d
T0 <- unique(tr[, c(id, "reading", "target", "tot"), with = FALSE]); setnames(T0, "tot", "truth")
tot <- o$total[, .(world, size, step, method, est = 100 * est)]; cau <- o$causes[step == "full", .(world, size, step, method, cause, w, w_H, part = 100 * part)]
tot <- rbind(tot, tot[method == "H"][, `:=`(method = "zero", est = 0)]); cau <- rbind(cau, cau[method == "H"][, `:=`(method = "zero", part = 0)])
stopifnot(!anyNA(tot$est), !anyNA(cau$part))
split_of <- function(d) d[, p := if (method[1] %in% c("coda", "coda_clr")) part else part - (if (target[1] == "H") w_H else w) * sum(part), by = c(id, "method")]
judged <- function(rd, target) list(
  a = merge(copy(tot)[, target := target[method]], T0[reading == rd], by = c(id, "target"))[, .(world, size, step, method, est, truth)],
  b = merge(split_of(copy(cau)[, target := target[method]]), tr[reading == rd & step == "full", .(world, size, step, target, cause, pt)], by = c(id, "target", "cause"))[, .(moved = sum(abs(p - pt)) / 2, msize = sum(abs(pt)) / 2, hit = max(abs(p)) > 1e-9 && cause[which.max(abs(p))] == cause[which.max(abs(pt))]), by = c(id, "method")])
# scores from means over worlds; Wt: draws x worlds, how often each world counts
parts <- c("size", "false", "split")
scores <- function(j, Wt = matrix(1, 1, length(ok))) {
  g <- rbind(j$a[, .(world, key = paste(method, size, step, "e2"), v = (est - truth)^2)], j$a[step == "full", .(world, key = paste(method, size, "typ"), v = abs(truth))], j$b[, .(world, key = paste(method, size, "moved"), v = moved)], j$b[, .(world, key = paste(method, size, "msize"), v = msize)])
  X <- dcast(g, world ~ key, value.var = "v"); stopifnot(identical(X$world, sort(ok)), !anyNA(X)); M <- Wt %*% as.matrix(X[, -1]) / rowSums(Wt); s <- function(e, t) pmax(0, 100 * (1 - e / t)); sz <- unique(j$a$size)
  mean_of <- function(f) Reduce(`+`, lapply(sz, f)) / length(sz); has <- function(m, k) paste(m, sz[1], k) %in% colnames(M)
  rbindlist(lapply(names(ml), function(m) { na <- rep(NA_real_, nrow(M)); d <- data.table(draw = seq_len(nrow(M)), method = m,
    size = if (has(m, "typ")) mean_of(function(z) s(sqrt(M[, paste(m, z, "full e2")]), M[, paste(m, z, "typ")])) else na,
    false = if (has(m, "typ")) mean_of(function(z) (s(sqrt(M[, paste(m, z, "linear e2")]), M[, paste(m, z, "typ")]) + s(sqrt(M[, paste(m, z, "ageper e2")]), M[, paste(m, z, "typ")])) / 2) else na,
    split = if (has(m, "msize")) mean_of(function(z) s(M[, paste(m, z, "moved")], M[, paste(m, z, "msize")])) else na); d[, overall := (size + false + split) / 3][] }))
}
J <- list(planted = judged("planted", own), period = judged("period", own), truth_H = judged("period", replace(own, TRUE, "H")))
set.seed(1946); nb <- 2000; Wt <- t(rmultinom(nb, length(ok), rep(1, length(ok)))); P <- rbindlist(lapply(J, scores), idcol = "reading"); B <- rbindlist(lapply(J, scores, Wt = Wt), idcol = "reading")
ci <- B[, .(lo = quantile(overall, .025, na.rm = TRUE), hi = quantile(overall, .975, na.rm = TRUE)), by = .(reading, method)]
lead <- B[method %in% full, .(method = method[which.max(overall)]), by = .(reading, draw)][, .(first = .N / nb), by = .(reading, method)]
vsH <- merge(B[method %in% full, .(reading, draw, method, overall)], B[method == "H", .(reading, draw, h = overall)], by = c("reading", "draw"))[method != "H", .(H_minus = mean(h - overall), d_lo = quantile(h - overall, .025), d_hi = quantile(h - overall, .975)), by = .(reading, method)]
S <- Reduce(function(x, y) merge(x, y, by = c("reading", "method"), all.x = TRUE), list(P[, !"draw"], ci, lead, vsH)); S[method %in% full & is.na(first), first := 0]; S <- S[order(match(reading, names(J)), -overall, -split)]; fwrite(S, file_of("score"))

# ---- the penalty, the curves and the linear trends ------------------------------------------
pen <- rbindlist(lapply(c("planted", "period"), function(r) J[[r]]$a[method != "zero", .(rmse = sqrt(mean((est - truth)^2)), bias = mean(est - truth), typical = mean(abs(truth)), slope = if (step[1] == "full") coef(lm(est ~ truth))[2] else NA_real_, cor = if (step[1] == "full") cor(est, truth) else NA_real_), by = .(method, size, step)][, reading := r]))
hit <- J$period$b[method != "zero", .(lead_cause = mean(hit)), by = .(method, size)]; pen <- merge(pen, hit[, step := "full"], by = c("method", "size", "step"), all = TRUE); fwrite(pen[order(reading, step, size, rmse)], file_of("penalty"))
cu <- o$curves[, .(recovered = if (sum(sst) > 0) 1 - sum(sse) / sum(sst) else NA_real_, median = if (sum(sst) > 0) median(1 - sse / sst) else NA_real_, rms_error = 100 * sqrt(mean(sse / n))), by = .(step, size, model, dim)]; fwrite(cu, file_of("curves"))
sl <- o$slopes[, .(age_sum = 100 * sqrt(mean((age_est - age_true)^2)), period_sum = 100 * sqrt(mean((drift_est - drift_true)^2)), if_all_period = 100 * sqrt(mean((drift_est - pi)^2)), spread_period_sum = 100 * sd(drift_true)), by = .(step, size, model)]; fwrite(sl, file_of("slopes"))

small <- unique(J$period$a[step == "full" & method == "H" & abs(truth) < 5, .(world, size)]); g2 <- dcast(T0[step == "full" & target == "G"], world + size ~ reading, value.var = "truth")
xt <- rbind(J$period$a[step == "full" & method != "zero"][small, on = c("world", "size")][, .(what = "rmse, true H under 5", value = sqrt(mean((est - truth)^2))), by = method], J$period$a[step == "linear" & method != "zero", .(what = "share over 2, linear", value = mean(abs(est) > 2)), by = method],
  data.table(method = "G", what = c("worlds, true H under 5", "difference between the two truths", "share with other sign"), value = c(uniqueN(small$world), g2[, sqrt(mean((planted - period)^2))], g2[, mean(sign(planted) != sign(period))]))); fwrite(xt, file_of("extra")); say("extra"); print(xt)
rd <- function(x, k = 1) x[, lapply(.SD, function(z) if (is.numeric(z)) round(z, k) else z)]
for (r in names(J)) { say("scores, reading:", r); print(rd(S[reading == r, !"reading"], 2)) }
say("penalty, full step"); print(rd(pen[step == "full"][order(reading, size, rmse), !"step"], 2), nrows = 100); say("no cohort curvature: RMSE (reading period)"); print(dcast(pen[reading == "period" & step != "full"], factor(method, names(ml)) ~ size + step, value.var = "rmse", fun.aggregate = function(v) round(v, 2)))
say("share of the planted curves recovered, full step"); print(dcast(cu[step == "full"], model ~ size + dim, value.var = "recovered", fun.aggregate = function(v) round(v, 2))); say("median curve"); print(dcast(cu[step == "full"], model ~ size + dim, value.var = "median", fun.aggregate = function(v) round(v, 2))); say("cohort curve when there is none, RMS x 100"); print(rd(dcast(cu[step != "full" & dim == "C"], model ~ size + step, value.var = "rms_error"), 2)); say("linear trends, typical error, % a year"); print(rd(sl[step == "full"], 3))

# ---- figures -------------------------------------------------------------------------------------
ink <- "#191919"; ink2 <- "#666666"; blue <- "#257de0"; orange <- "#f47230"; ramp <- c("#f4f7fb", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#1c5cab")
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = .3), axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), strip.text = element_text(face = "bold", colour = ink, hjust = 0), plot.title = element_text(face = "bold", colour = ink), plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot", legend.position = "top", legend.justification = "left")
# 1 the example: planted and recovered curves
if (nrow(ex)) {
  e <- ex[step == "full" & size == "large" & model %in% c("separate", "joint")]; lv <- c("Planted", "Separate fits (H, G)", "Joint model"); dl <- c(A = "Age", P = "Period", C = "Cohort")
  e <- rbind(unique(e[, .(dim, cause, x, y = true)])[, s := lv[1]], e[, .(dim, cause, x, y = est, s = lv[2 + (model == "joint")])]); e[, `:=`(s = factor(s, lv), dim = factor(dl[dim], dl), cause = paste("Cause", cause))]
  # rows are facets with free x, so each dimension is a plot of its own
  one <- function(q) ggplot(e[dim == q], aes(x, 100 * y, colour = s, linewidth = s, linetype = s)) + geom_hline(yintercept = 0, colour = "#cfcfcf", linewidth = .3) + geom_line() + facet_wrap(~ cause, nrow = 1) + scale_colour_manual(values = setNames(c("#b9b9b9", blue, orange), lv), name = NULL) + scale_linewidth_manual(values = setNames(c(2.2, .8, .8), lv), name = NULL) + scale_linetype_manual(values = setNames(c("solid", "solid", "22"), lv), name = NULL) + scale_x_continuous(breaks = list(Age = c(30, 50, 70), Period = c(1980, 1995, 2010), Cohort = c(1920, 1950, 1980))[[q]]) + labs(x = NULL, y = q) + th + (if (q != "Age") theme(strip.text = element_blank()))
  g <- one("Age") / one("Period") / one("Cohort") + plot_layout(guides = "collect") + plot_annotation(caption = "Simulated data, log points x 100. Straight lines are taken out of every curve: the data cannot say which dimension a linear trend belongs to.\nThe two models give almost the same curves, so their lines overlap.", theme = th) & theme(legend.position = "top", legend.justification = "left")
  ggsave(file.path(dir_f, "report_artificial_example.png"), g, width = 11, height = 7.2, dpi = 170, bg = "white")
}
# 2 the penalty: truth against estimate, one point a world
a <- J$period$a[step == "full" & method %in% names(ml)[1:9]][, m := factor(ml[method], ml)]; lb <- a[, .(l = sprintf("typical error %.1f", sqrt(mean((est - truth)^2)))), by = m]; r <- range(a$est, a$truth)
g <- ggplot(a, aes(truth, est)) + geom_abline(colour = "#b9b9b9", linewidth = .5) + geom_point(aes(colour = size), size = 1.7, alpha = .75) + geom_text(data = lb, aes(x = r[1], y = r[2], label = l), hjust = 0, vjust = 1, size = 3.1, colour = ink2) + facet_wrap(~ m, nrow = 3) + coord_equal(xlim = r, ylim = r) + scale_colour_manual(values = c(large = blue, small = orange), labels = c(large = "50 million people", small = "5 million"), name = NULL) +
  labs(x = "True penalty of cohorts 1946-1964 (log points x 100)", y = "Estimate", title = "How well each method recovers the planted cohort penalty", subtitle = "One point per simulated world. On the line, the estimate is exact.\nEach method is judged by its own target, with trends read as period.", caption = "Simulated data, five artificial causes.") + th
ggsave(png_of("artificial_penalty"), g, width = 8.6, height = 9.4, dpi = 170, bg = "white")
# 3 scorecard, both readings of the linear trends
al <- c(overall = "Overall", size = "Size", false = "No cohort\ncurve put in", split = "Right\ncauses"); gl <- c(planted = "TRENDS AS PLANTED", period = "ALL TRENDS IN PERIOD")
d <- melt(S[reading %in% names(gl), c("reading", "method", names(al)), with = FALSE], id.vars = c("reading", "method"), variable.name = "col", value.name = "score", variable.factor = FALSE)[!is.na(score)]; od <- S[reading == "planted"][order(!method %in% full, method == "zero", -overall, -split, -size), method]
d[, `:=`(row = factor(ml[method], rev(ml[od])), g = factor(gl[reading], gl), lab = factor(al[col], al), blk = ifelse(method %in% full, "a", ifelse(method == "zero", "c", "b")))]
g <- ggplot(d, aes(lab, row, fill = score)) + geom_tile(colour = "white", linewidth = 1.1) + geom_text(aes(label = round(score), colour = score > 74, fontface = ifelse(col == "overall", "bold", "plain")), size = 3.2) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") + scale_fill_gradientn(colours = ramp, limits = c(0, 100), guide = "none") + facet_grid(blk ~ g, scales = "free", space = "free") + scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = "100 = exact in every world. 0 = error as large as a typical true effect. Each method is judged by the quantity it aims at.\nThe deaths are the same in both halves; only the true value changes, and only for the methods that refer to all-cause deaths.\nMiddle block: methods that cannot give all three parts. CoDA gives no total; the all-cause model and APC-I give no split by cause.") +
  th + theme(panel.grid.major = element_blank(), strip.placement = "outside", strip.text.y = element_blank(), axis.text.x.top = element_text(colour = ink, size = 9), axis.text.y = element_text(colour = ink, size = 9.5), panel.spacing.x = unit(14, "pt"), panel.spacing.y = unit(10, "pt"))
ggsave(png_of("report_artificial_scores"), g, width = 9.6, height = 5.6, dpi = 170, bg = "white")

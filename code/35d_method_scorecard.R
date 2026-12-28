# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35d. Scorecard of the methods on simulated data
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# situations, truths and rules of the score: header of 35c, fixed before the run
#   split: typical size over the 7 situations scored (in shared it is about 0)
# checks of the ranking
#   other truths   all methods judged by the truth of H, and by that of G
#   leave one out  one situation (typical size taken again) or population dropped
#   yardstick      the typical size of H used for every method
#   convergence    only data sets in which every fit converged
#   weights        random weights (Dirichlet, all 1) for parts, situations and
#                  populations: how often each method is first
#   draws          data sets drawn again within situation and population
# the split takes the causes apart from their share of deaths: weights of H when judged by the truth of H, of cohorts 1946-1964 otherwise
# run     Rscript code/35d_method_scorecard.R   (after 35c sim)
#         env H_WEIGHTS=symmetric: the main version since 2026-12-26 (after 47 weights): tables with suffix "_sym". without it the figure gets the suffix "_1946_64"
# output  figures/report_method_scores.png
#         output/tables/methods_score.csv          scores by method and truth
#         output/tables/methods_score_cells.csv    by situation, means of populations
#         output/tables/methods_score_checks.csv   ranking under each check
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/method_functions.R"); options(width = 230); args <- commandArgs(TRUE); out <- function(n) paste0("output/tables/methods_score", n, h_sfx, ".csv")
o <- if (length(args)) { z <- lapply(list.files(args[1], full.names = TRUE), readRDS); lapply(setNames(nm = names(z[[1]])), function(n) rbindlist(lapply(z, `[[`, n))) } else readRDS("data_inter/methods_sim.rds"); o <- sim_weights(o)
ml <- c(H = "H (main measure)", G = "G", fixed_age = "Fixed-age G", joint = "Joint model (Camarda)", joint_ap = "Joint, age x period", age_cohort = "Age x cohort spline", improvement = "Improvement rates (Villegas)", allcause = "All-cause APC model", apci = "APC-I (Luo & Hodges)", coda = "CoDA", coda_clr = "CoDA, classical", zero = "Reference: always zero")
sl <- c(shared = "Same effect in every cause", lung = "Lung cancer only", mixed = "Mixed, partly offsetting", ages = "Only at some ages", buildup = "Builds up with age", sharp = "Sharp cohort block", mixed_icd = "Mixed + coding change", mixed_trend = "Mixed + cohort trends", none = "Nothing", none_icd = "Coding change only", shock = "Overdose rise, under 50", crisis = "Mortality crisis, 40-64")
eff <- names(sl)[1:8]; nul <- names(sl)[9:12]; dif <- setdiff(eff, "shared"); full <- names(ml)[1:7]
own <- c(H = "H", G = "G", fixed_age = "fixed_age", joint = "G", joint_ap = "G", age_cohort = "G", improvement = "improvement", allcause = "G", apci = "G", coda = "H", coda_clr = "H", zero = "H")

# ---- one row per data set: error in the penalty, error in the split -----------------
again <- function(d) rbind(d, copy(d[scen == "mixed"])[, scen := "mixed_trend"])                # same deaths, other truth
tr <- melt(o$truth, id.vars = c("pop", "scen", "cause", "w", "w_H"), variable.name = "target", value.name = "t", variable.factor = FALSE)[, t := 100 * t]; tr[, `:=`(tot = sum(t), pt = t - (if (target[1] == "H") w_H else w) * sum(t)), by = .(pop, scen, target)]
T0 <- unique(tr[, .(pop, scen, target, truth = tot)]); tot <- again(o$total)[, .(pop, scen, sim, method, est = 100 * est, conv)]; cau <- again(o$causes)[, .(pop, scen, sim, method, cause, w, w_H, part = 100 * part)]
tot <- rbind(tot, tot[method == "H"][, `:=`(method = "zero", est = 0)]); cau <- rbind(cau, cau[method == "H"][, `:=`(method = "zero", part = 0)])      # reference: always answer zero
split_of <- function(d) { d[, p := if (method[1] %in% share_methods) part else part - (if (target[1] == "H") w_H else w) * sum(part), by = .(pop, scen, sim, method)]; stopifnot(d[, sum(p), by = .(pop, scen, sim, method)][, max(abs(V1))] < 1e-6, !anyNA(d$p)); d }; stopifnot(!anyNA(tot$est), !anyNA(cau$part))
judged <- function(target, drop = character()) {                                                              # target: named vector, method -> truth
  a <- merge(copy(tot)[, target := target[method]], T0, by = c("pop", "scen", "target"))[, .(pop, scen, sim, method, est, truth, e2 = (est - truth)^2)]
  b <- merge(split_of(copy(cau)[, target := target[method]]), tr[, .(pop, scen, target, cause, pt)], by = c("pop", "scen", "target", "cause"))[, .(moved = sum(abs(p - pt)) / 2, size = sum(abs(pt)) / 2, hit = max(abs(p)) > 1e-9 && cause[which.max(abs(p))] == cause[which.max(abs(pt))]), by = .(pop, scen, sim, method)]
  a <- a[!scen %in% drop]; b <- b[!scen %in% drop]; ta <- unique(a[scen %in% eff, .(pop, scen, method, truth)])[, .(typ = mean(abs(truth))), by = .(pop, method)]; tb <- unique(b[scen %in% dif, .(pop, scen, method, size)])[, .(typ = mean(size)), by = .(pop, method)]
  list(a = merge(a, ta, by = c("pop", "method")), b = merge(b, tb, by = c("pop", "method")))
}
# scores by population and situation; i: weights of the data sets (bootstrap counts)
cells <- function(j, wt = NULL) {
  a <- j$a; b <- j$b; if (!is.null(wt)) { a <- merge(a, wt, by = c("pop", "scen", "sim")); b <- merge(b, wt, by = c("pop", "scen", "sim")) } else { a <- copy(a)[, n := 1]; b <- copy(b)[, n := 1] }
  r <- rbind(a[, .(err = sqrt(sum(n * e2) / sum(n)), typ = typ[1]), by = .(pop, scen, method)][, part := ifelse(scen %in% eff, "size", "false")], b[scen %in% dif, .(err = sum(n * moved) / sum(n), typ = typ[1], part = "split"), by = .(pop, scen, method)])
  r[, score := pmax(0, 100 * (1 - err / typ))][]
}
overall <- function(r) { z <- dcast(r[, .(score = mean(score)), by = .(method, part)], method ~ part, value.var = "score")[, overall := (size + false + split) / 3]; z[order(-overall, -split, -size)] }
J <- list(own = judged(own), H = judged(replace(own, TRUE, "H")), G = judged(replace(own, TRUE, "G"))); C1 <- lapply(J, cells); O <- lapply(C1, overall)
fwrite(rbindlist(O, idcol = "truth")[, .(truth, method, size, false, split, overall)], out(""))
ce <- C1$own[, .(score = mean(score), error = mean(err)), by = .(part, scen, method)]
ce <- merge(ce, J$own$a[, .(truth = mean(truth), est = mean(est)), by = .(scen, method)], by = c("scen", "method"), all.x = TRUE)
ce <- merge(ce, J$own$b[scen %in% setdiff(dif, "sharp"), .(hit = mean(hit)), by = .(scen, method)][, part := "split"], by = c("part", "scen", "method"), all.x = TRUE); ce[part == "split", `:=`(truth = NA, est = NA)]
fa <- J$own$a[scen %in% nul, .(alarm = mean(abs(est) > 1.96 * sd(est))), by = .(pop, scen, method)][, .(alarm = mean(alarm)), by = .(scen, method)][, part := "false"]; ce <- merge(ce, fa, by = c("part", "scen", "method"), all.x = TRUE)
fwrite(ce, out("_cells"))

# ---- does the ranking hold? --------------------------------------------------------------
rk <- function(z) z[method %in% full][order(-overall), .(first = method[1], second = method[2], lead = overall[1] - overall[2], H = overall[method == "H"], rank_H = which(method == "H"))]
same <- function(r) merge(r[, !"typ"], r[method == "H", .(pop, scen, part, typ)], by = c("pop", "scen", "part"))[, score := pmax(0, 100 * (1 - err / typ))]
r1 <- C1$own[method %in% full]; pp <- unique(r1$pop); ok <- unique(tot[conv == TRUE, .(pop, scen, sim)])
ck <- rbind(rbindlist(lapply(names(O), function(n) cbind(check = paste("truth:", n), rk(O[[n]])))), rbindlist(lapply(names(sl), function(s) cbind(check = paste("without", s), rk(overall(cells(judged(own, s))[method %in% full]))))), rbindlist(lapply(pp, function(p) cbind(check = paste("without", p), rk(overall(r1[pop != p]))))),
            cbind(check = "without data sets with a fit not converged", rk(overall(cells(lapply(J$own, function(z) z[ok, on = c("pop", "scen", "sim"), nomatch = NULL]))[method %in% full]))),
            cbind(check = "one yardstick: typical size of H for all", rk(overall(same(r1)))), cbind(check = "one yardstick, without mixed_trend", rk(overall(same(cells(judged(own, "mixed_trend"))[method %in% full])))),
            rbindlist(lapply(pp, function(p) cbind(check = paste("only", p), rk(overall(r1[pop == p]))))), rbindlist(lapply(c("size", "false", "split"), function(q) cbind(check = paste("only", q), rk(r1[part == q, .(overall = mean(score)), by = method])))))
set.seed(1946); q <- dcast(r1, part + pop + scen ~ method, value.var = "score"); X <- as.matrix(q[, full, with = FALSE]); ex <- function(k) setNames(rexp(length(k)), k); nb <- 5000
W <- vapply(seq_len(nb), function(i) { a <- ex(unique(q$part)); b <- ex(pp); g <- ex(unique(q$scen)); v <- b[q$pop] * g[q$scen]; v <- v / ave(v, q$part, FUN = sum) * a[q$part]; full[which.max(colSums(v * X))] }, "")
ids <- unique(J$own$a[, .(pop, scen, sim)]); nz <- max(ids$sim); base <- unique(ids[scen != "mixed_trend", .(pop, scen)]); jj <- lapply(J$own, function(z) z[method %in% full])
B <- rbindlist(lapply(seq_len(300), function(i) { wt <- base[, .(sim = seq_len(nz), n = tabulate(sample.int(nz, nz, TRUE), nz)), by = .(pop, scen)]; cbind(draw = i, overall(cells(jj, again(wt)))) }))
fr <- rbind(data.table(check = "random weights", first = W), data.table(check = "data sets drawn again", first = B[, method[which.max(overall)], by = draw]$V1))[, .(n = .N), by = .(check, first)][, .(first, share = n / sum(n)), by = check]
fwrite(rbind(ck, fr[, .(check, first, share)], fill = TRUE), out("_checks"))
ci <- B[, .(lo = quantile(overall, .025), hi = quantile(overall, .975)), by = method]
nt <- overall(same(cells(judged(own, "mixed_trend"))[method %in% full]))            # the methods without the situation that only H and CoDA cannot lose
fwrite(nt[, .(truth = "own, yardstick of H, without mixed_trend", method, size, false, split, overall)], out(""), append = TRUE)

# ---- printed summary --------------------------------------------------------------------------
rd <- function(x, k = 0) x[, lapply(.SD, function(z) if (is.numeric(z)) round(z, k) else z)]; mt <- function(z) factor(z, names(ml))
say("data sets:", nrow(unique(o$total[, .(pop, scen, sim)])), "| not converged:", nrow(unique(o$total[conv == FALSE, .(pop, scen, sim)]))); say("scores, own truth"); print(rd(merge(O$own, ci, by = "method", all.x = TRUE)[order(-overall)]))
for (n in c("H", "G")) { say("scores, all judged by the truth of", n); print(rd(O[[n]])) }
w <- function(p, v, k = 1) { z <- dcast(ce[part == p], mt(method) ~ factor(scen, names(sl)), value.var = v); print(rd(z, k)) }
say("size: RMSE"); w("size", "error"); say("size: mean estimate"); w("size", "est"); say("size: truth"); w("size", "truth"); say("no effect: RMSE"); w("false", "error"); say("no effect: mean estimate"); w("false", "est"); say("no effect: share of data sets with a false alarm"); w("false", "alarm", 2)
say("split: log points given to the wrong cause"); w("split", "error"); say("split: share of data sets with the right leading cause"); w("split", "hit", 2); say("one yardstick, without mixed_trend"); print(rd(nt, 1)); say("checks"); print(ck[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)], nrows = 100); print(fr[order(check, -share)])

# ---- scorecard ------------------------------------------------------------------------------------
gl <- c(score = "SCORE", size = "SIZE OF THE PENALTY", false = "NO COHORT EFFECT", split = "SPLIT BY CAUSE")
al <- c(overall = "Overall", size = "Size", false = "No false alarm", split = "Right causes"); s0 <- melt(O$own, id.vars = "method", variable.name = "col", value.name = "score", variable.factor = FALSE)[, `:=`(g = "score", lab = al[col])]
d <- rbind(s0[, .(method, g, lab, score)], ce[, .(method, g = part, lab = sl[scen], score)])[!is.na(score)]; ordm <- c(O$own[method %in% full, method], setdiff(O$own[!method %in% full, method], "zero"), "zero")
d[, `:=`(row = factor(ml[method], rev(ml[ordm])), g = factor(gl[g], gl), lab = factor(lab, unique(c(al, sl))), top = method %in% full)]
ink <- "#191919"; ink2 <- "#666666"; ramp <- c("#f4f7fb", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#1c5cab")
p <- ggplot(d, aes(lab, row, fill = score)) + geom_tile(colour = "white", linewidth = 1.1) + geom_text(aes(label = round(score), colour = score > 74, fontface = ifelse(lab == "Overall", "bold", "plain")), size = 3.1) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") + scale_fill_gradientn(colours = ramp, limits = c(0, 100), guide = "none") + facet_grid(ifelse(top, "a", ifelse(method == "zero", "c", "b")) ~ g, scales = "free", space = "free") + scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = "100 = the true value in every data set. 0 = error as large as a typical true effect. Each method is judged by the quantity it aims at.\nMiddle block: methods that cannot give all three parts, so they have no overall score. CoDA gives no total; the all-cause model and APC-I give no split by cause.\nThe first six methods are close. H differs mainly because it does not depend on whether cause trends are period or cohort trends (columns 'Mixed + cohort trends').") +
  theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), strip.placement = "outside", strip.text.x = element_text(face = "bold", hjust = 0, size = 9, colour = ink), strip.text.y = element_blank(), strip.clip = "off", axis.text.x.top = element_text(angle = 40, hjust = 0, vjust = 0, size = 8.5, colour = ink), axis.text.y = element_text(size = 9.5, colour = ink),
    panel.spacing.x = unit(14, "pt"), panel.spacing.y = unit(10, "pt"), plot.margin = margin(8, 60, 6, 6), plot.caption = element_text(colour = ink2, size = 9, hjust = 0, margin = margin(t = 10)), plot.caption.position = "plot")
ggsave(paste0("figures/report_method_scores", if (!h_sym) "_1946_64", ".png"), p, width = 13, height = 6.4, dpi = 170, bg = "white")

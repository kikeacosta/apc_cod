# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35f. Scores of the methods on real deaths and on rival backgrounds
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# tests, truths, homes and rules: header of 35e, fixed before the run. scores as
# in 35d. additive: the five shared situations of 35c. typical size: mean over the
# situations with an effect of the same test (split: without shared)
# overall = mean of the parts that exist: size, false, split (spike: size, split)
# intervals: populations drawn again (bootstrap), as populations differ most
# run     Rscript code/35f_neutral_scores.R [folder with parts]   (after 35e)
#         env H_WEIGHTS=symmetric: the main version since 2026-12-26 (after 47 weights), suffix "_sym"
# output  output/tables/methods_neutral_{scores,cells,away}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/method_functions.R"); options(width = 230); args <- commandArgs(TRUE); rp <- function(f) { z <- lapply(list.files(f, full.names = TRUE), readRDS); lapply(setNames(nm = names(z[[1]])), function(n) rbindlist(lapply(z, `[[`, n))) }
src <- if (length(args)) lapply(args, rp) else lapply(c("data_inter/methods_spike.rds", "data_inter/methods_worlds.rds"), readRDS); a <- readRDS("data_inter/methods_sim.rds"); k5 <- c("none", "shared", "lung", "mixed", "buildup"); src[[length(src) + 1]] <- lapply(a[c("truth", "total", "causes")], function(z) cbind(world = "additive", z[scen %in% k5])); src <- lapply(src, sim_weights); out <- function(n) paste0("output/tables/methods_neutral_", n, h_sfx, ".csv")
g <- function(n) rbindlist(lapply(src, `[[`, n), use.names = TRUE, fill = TRUE); full <- c("H", "G", "fixed_age", "joint", "joint_ap", "age_cohort", "improvement"); wn <- c("spike", "leecarter", "inter", "improve", "shares", "additive"); by <- c("world", "pop", "scen")
own <- c(H = "H", G = "G", fixed_age = "fixed_age", joint = "G", joint_ap = "G", age_cohort = "G", improvement = "improvement", allcause = "G", apci = "G", coda = "H", coda_clr = "H", zero = "H")
home <- list(H = "additive", G = "additive", fixed_age = "additive", joint = "additive", joint_ap = "additive", age_cohort = "additive", improvement = "improve", allcause = "shares", apci = c("inter", "shares"), coda = c("inter", "improve", "shares"), coda_clr = c("inter", "improve", "shares"), zero = character())
tr <- melt(g("truth"), id.vars = c(by, "cause", "w", "w_H"), variable.name = "target", value.name = "t", variable.factor = FALSE)[, t := 100 * t]; tr[, `:=`(tot = sum(t), pt = t - (if (target[1] == "H") w_H else w) * sum(t)), by = c(by, "target")]; T0 <- unique(tr[, c(by, "target", "tot"), with = FALSE])
tot <- g("total")[, .(world, pop, scen, sim, method, est = 100 * est, conv)]; cau <- g("causes")[, .(world, pop, scen, sim, method, cause, w, w_H, part = 100 * part)]; tot <- rbind(tot, tot[method == "H"][, `:=`(method = "zero", est = 0)]); cau <- rbind(cau, cau[method == "H"][, `:=`(method = "zero", part = 0)])
split_of <- function(d) d[, p := if (method[1] %in% share_methods) part else part - (if (target[1] == "H") w_H else w) * sum(part), by = c(by, "sim", "method")]; stopifnot(!anyNA(tot$est), !anyNA(cau$part), !anyNA(tr$t))      # as 35d
cells <- function(target) {
  a <- merge(copy(tot)[, target := target[method]], T0, by = c(by, "target"))[, .(err = sqrt(mean((est - tot)^2)), est = mean(est), truth = tot[1]), by = c(by, "method")][, part := ifelse(scen == "none", "false", "size")]
  b <- merge(split_of(copy(cau)[, target := target[method]]), tr[, c(by, "target", "cause", "pt"), with = FALSE], by = c(by, "target", "cause"))[, .(e = sum(abs(p - pt)) / 2, size = sum(abs(pt)) / 2, hit = max(abs(p)) > 1e-9 && cause[which.max(abs(p))] == cause[which.max(abs(pt))]), by = c(by, "sim", "method")]
  b <- b[!scen %in% c("none", "shared"), .(err = mean(e), size = size[1], hit = mean(hit)), by = c(by, "method")][, part := "split"]
  a <- merge(a, a[part == "size", .(typ = mean(abs(truth))), by = .(world, pop, method)], by = c("world", "pop", "method")); b <- merge(b, b[, .(typ = mean(size)), by = .(world, pop, method)], by = c("world", "pop", "method"))
  rbind(a, b[, !"size"], fill = TRUE)[, score := pmax(0, 100 * (1 - err / typ))][]
}
sums <- function(r) { z <- dcast(r[, .(score = mean(score)), by = .(world, method, part)], world + method ~ part, value.var = "score"); z[, overall := rowMeans(cbind(size, false, split), na.rm = TRUE)][!(method %in% c(full, "zero")), overall := NA][] }
C <- list(own = cells(own), H = cells(replace(own, TRUE, "H")), G = cells(replace(own, TRUE, "G"))); S <- lapply(C, sums)
fwrite(rbindlist(S, idcol = "truth"), out("scores")); fwrite(C$own[, .(score = mean(score), error = mean(err), est = mean(est), truth = mean(truth), hit = mean(hit)), by = .(world, scen, method, part)], out("cells"))
# home and away: over the backgrounds; the spike test is on its own
aw <- rbindlist(lapply(names(S), function(n) melt(S[[n]][world != "spike"], id.vars = c("world", "method"), variable.name = "part", value.name = "score", na.rm = TRUE)[, .(home = mean(score[world %in% home[[method[1]]]]), away = mean(score[!world %in% home[[method[1]]]])), by = .(method, part)][, truth := n])); fwrite(aw, out("away"))
# is the lead real? populations drawn again
set.seed(1946); bs <- function(v, m) { r <- C$own[world == v & method %in% c(full, "zero")]; r <- dcast(r[, .(score = mean(score)), by = .(pop, method, part)], pop + part ~ method, value.var = "score"); ps <- unique(r$pop); q <- lapply(split(r, r$part), function(z) as.matrix(z[match(ps, pop), c(full, "zero"), with = FALSE])); M <- Reduce(`+`, q) / length(q); t(replicate(2000, colMeans(M[sample.int(nrow(M), replace = TRUE), , drop = FALSE]))) }
B <- lapply(setNames(nm = intersect(wn, unique(tot$world))), bs); bt <- rbindlist(lapply(names(B), function(v) data.table(world = v, method = colnames(B[[v]]), lo = apply(B[[v]], 2, quantile, .025), hi = apply(B[[v]], 2, quantile, .975), first = tabulate(max.col(B[[v]][, full]), length(full))[match(colnames(B[[v]]), full)] / nrow(B[[v]]), beats_zero = colMeans(B[[v]] > B[[v]][, "zero"]))))

rd <- function(x, k = 0) x[, lapply(.SD, function(z) if (is.numeric(z)) round(z, k) else z)]; wf <- function(w) factor(w, wn); mf <- function(m) factor(m, names(own))
say("data sets by test"); print(unique(tot[, c(by, "sim", "conv"), with = FALSE])[, .(n = .N, not_converged = sum(!conv), pops = uniqueN(pop)), by = .(world = wf(world))]); for (n in names(S)) { say("overall score, judged by:", n); print(rd(dcast(S[[n]], mf(method) ~ wf(world), value.var = "overall"))) }
for (p in c("size", "false", "split")) { say("own target:", p); print(rd(dcast(S$own, mf(method) ~ wf(world), value.var = p))) }; say("home and away"); print(rd(dcast(aw, truth + mf(method) ~ part, value.var = c("home", "away"))))
ce <- C$own[, .(err = mean(err), est = mean(est), truth = mean(truth), hit = mean(hit)), by = .(world, scen, method, part)]; say("none: mean estimate"); print(rd(dcast(ce[part == "false"], mf(method) ~ wf(world), value.var = "est"), 1)); say("size: error"); print(rd(dcast(ce[part == "size"], mf(method) ~ wf(world) + scen, value.var = "err"), 1)); say("size: estimate"); print(rd(dcast(ce[part == "size"], mf(method) ~ wf(world) + scen, value.var = "est"), 1)); say("size: truth"); print(rd(dcast(ce[part == "size"], mf(method) ~ wf(world) + scen, value.var = "truth"), 1)); say("split: error"); print(rd(dcast(ce[part == "split"], mf(method) ~ wf(world) + scen, value.var = "err"), 1))
say("populations drawn again"); print(rd(bt, 2))

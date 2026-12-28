# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 47. The method tests again for H with symmetric weights, without new fits
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35c and 35e saved the contribution of each cause, weight x effect, under the
# weights of cohorts 1946-1964. dividing by the weight gives back the effect, and any
# other weights can be put on it. only H changes: the other methods do not use
# these weights. truth and estimate get the same new weights
# weights  from the expected deaths of each situation (the same for its 10-20 data
#          sets), as H would take them. noise moves them very little: check "old"
#          uses the expected weights of 1946-1964 and must give the old scores
# scores   rules and formulas of 35d and 35f, for H and for "always zero"
# real     agreement of the other methods with H, 24 populations (as 35): the
#          partition of every method is taken with the new weights
# mixed_trend has the deaths of mixed (35c)
# the five artificial causes of 43 are done in 43 (weights) and 43b
# run      Rscript code/47_symmetric_scores.R weights [workers, 2]   (once, after 35c, 35e)
#          Rscript code/47_symmetric_scores.R                        (seconds; after 33 and 45 with H_WEIGHTS=symmetric)
# output   output/tables/symmetric_{weights,scores,cells,agreement}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); source("code/refine_functions.R"); options(width = 200); args <- commandArgs(TRUE); stopifnot(!who_fine, h_sym); key <- c("country", "sex")
cs <- setdiff(who_causes, "covid"); icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; by <- c("world", "pop", "scen"); src <- lapply(c("spike", "worlds", "sim"), function(n) readRDS(paste0("data_inter/methods_", n, ".rds")))
src[[3]] <- lapply(src[[3]][c("truth", "total", "causes")], function(z) cbind(world = "additive", z)); g <- function(n) rbindlist(lapply(src, `[[`, n), use.names = TRUE, fill = TRUE); tr <- g("truth")

if (length(args) && args[1] == "weights") {
  jobs <- unique(tr[, ..by]); jobs <- unique(jobs[, .(country = sub("_.*", "", pop), sex = paste(sub(".*_", "", pop), world, sep = "_"))])
  one <- function(ct, job) {
    for (f in c("joint", "index", "method")) source(paste0("code/", f, "_functions.R")); sx <- sub("_.*", "", job); wl <- sub("^._", "", job); sc <- unique(tr[world == wl & pop == paste(ct, sx, sep = "_"), scen])
    b <- if (wl == "spike") { fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; list(d = d, co = d$year - d$age, grid = fk[[1]]$spec$cohort_grid, base = round(sapply(fk, function(f) f$data$deaths)) + 1e-6) } else if (wl != "additive") background(ct, sx, wl)
    rbindlist(lapply(sc, function(s) { p <- if (wl == "additive") plant(ct, sx, sub("_trend", "", s)) else with_effect(b, s); data.table(world = wl, pop = paste(ct, sx, sep = "_"), scen = s, cause = cs, w_old = index_weights(p$M, p$co %in% 1946:1964), w_new = h_weights(p$M, p$co)) }))
  }
  z <- rbindlist(par_pops(jobs, one, nw = if (length(args) > 1) as.integer(args[2]) else 2L, export = c("cs", "icd10", "tr"))); chk <- z[tr, on = c(by, "cause")]; say("weights of 1946-1964 against those saved with the truths, largest difference:", signif(chk[, max(abs(w_old - w))], 2))
  print(chk[, .(largest = signif(max(abs(w_old - w)), 2)), by = .(world, scen)]); fwrite(z, "output/tables/symmetric_weights.csv"); stopifnot(!anyNA(chk$w_old), chk[, max(abs(w_old - w))] < 1e-6); quit("no")
}

# ---- H and "always zero" under both weights ----------------------------------------------------
W <- fread("output/tables/symmetric_weights.csv"); u <- function(v, w) ifelse(w > 0, v / w, 0); full <- c("H", "zero")
T1 <- tr[W, on = c(by, "cause")][, effect := 100 * u(H, w)]; cau <- g("causes")[method == "H"][W, on = c(by, "cause"), nomatch = NULL][, effect := 100 * u(part, w)]
say("largest new weight of a cause without deaths in cohorts 1946-1964 (its effect is lost):", signif(max(0, cau[w <= 0, max(c(0, w_new))]), 2))
scored <- function(v) {                                                       # v: column with the weights
  t <- copy(T1)[, t := get(v) * effect][, `:=`(tot = sum(t), pt = t - get(v) * sum(t)), by = by]; e <- copy(cau)[, part := get(v) * effect]; e <- rbind(e, copy(e)[, `:=`(method = "zero", part = 0)])[, p := part - get(v) * sum(part), by = c(by, "sim", "method")]
  a <- merge(e[, .(est = sum(part)), by = c(by, "sim", "method")], unique(t[, c(by, "tot"), with = FALSE]), by = by); b <- merge(e, t[, c(by, "cause", "pt"), with = FALSE], by = c(by, "cause"))[, .(moved = sum(abs(p - pt)) / 2, size = sum(abs(pt)) / 2), by = c(by, "sim", "method")]; list(a = a, b = b)
}
nul <- c("none", "none_icd", "shock", "crisis")
f35 <- function(j) {                                                          # 35f: spike and rival backgrounds
  j <- lapply(j, function(x) x[world != "additive" | scen %in% c("none", "shared", "lung", "mixed", "buildup")]); a <- j$a[, .(err = sqrt(mean((est - tot)^2)), est = mean(est), truth = tot[1]), by = c(by, "method")][, part := ifelse(scen == "none", "false", "size")]; b <- j$b[!scen %in% c("none", "shared"), .(err = mean(moved), size = size[1]), by = c(by, "method")][, part := "split"]
  k <- c("world", "pop", "method"); r <- rbind(a[a[part == "size", .(typ = mean(abs(truth))), by = k], on = k], b[b[, .(typ = mean(size)), by = k], on = k], fill = TRUE)[, score := pmax(0, 100 * (1 - err / typ))]; list(cells = r, score = r[, .(score = mean(score)), by = .(world, method, part)][, .(score = mean(score)), by = .(world, method)])
}
f35d <- function(j, drop = character()) {                                     # 35d: twelve situations, mixed_trend apart (same deaths and, for H, the same truth as mixed)
  a <- j$a[world == "additive"]; b <- j$b[world == "additive"]; if (!"mixed_trend" %in% drop) { a <- rbind(a, copy(a[scen == "mixed"])[, scen := "mixed_trend"]); b <- rbind(b, copy(b[scen == "mixed"])[, scen := "mixed_trend"]) }; k <- c("pop", "method")
  ta <- unique(a[!scen %in% nul, .(pop, scen, method, tot)])[, .(typ = mean(abs(tot))), by = k]; b <- b[!scen %in% c(nul, "shared")]; tb <- unique(b[, .(pop, scen, method, size)])[, .(typ = mean(size)), by = k]; s <- function(e, t) pmax(0, 100 * (1 - e / t))
  r <- rbind(a[, .(err = sqrt(mean((est - tot)^2))), by = .(pop, scen, method)][ta, on = k][, part := ifelse(scen %in% nul, "false", "size")], b[, .(err = mean(moved)), by = .(pop, scen, method)][tb, on = k][, part := "split"]); r[, .(s = mean(s(err, typ))), by = .(method, part)][, .(score = mean(s)), by = method]
}
J <- lapply(c(old = "w_old", new = "w_new"), scored); S <- lapply(J, f35); D <- lapply(J, f35d); D2 <- lapply(J, f35d, drop = "mixed_trend")
o35 <- fread("output/tables/methods_neutral_scores.csv")[truth == "own" & method %in% full]; o35d <- fread("output/tables/methods_score.csv"); chk <- S$old$score[o35, on = .(world, method)]; print(chk[, .(world, method, again = round(score, 1), was = round(overall, 1))])
say("35d, score of H again:", round(D$old[method == "H", score], 1), "without mixed_trend", round(D2$old[method == "H", score], 1), "| was:"); print(o35d[method == "H"]); stopifnot(chk[, max(abs(score - overall))] < 1)
yard <- function(v) {                                                          # G and fixed-age G, own truth, without mixed_trend, errors against the typical size of H with weights v
  ty <- unique(J[[v]]$a[world == "additive" & method == "H" & !scen %in% nul, .(pop, scen, tot)])[, .(size = mean(abs(tot))), by = pop][unique(J[[v]]$b[world == "additive" & method == "H" & !scen %in% c(nul, "shared", "mixed_trend"), .(pop, scen, size)])[, .(split = mean(size)), by = pop], on = "pop"]
  rbindlist(lapply(c("G", "fixed_age"), function(m) {
    t <- copy(tr[world == "additive"])[, t := 100 * get(m)][, `:=`(tot = sum(t), pt = t - w * sum(t)), by = .(pop, scen)]; e <- g("causes")[world == "additive" & method == m & scen != "mixed_trend"][, part := 100 * part][t[, .(pop, scen, cause, w, tot, pt)], on = c("pop", "scen", "cause"), nomatch = NULL]
    s <- e[, .(d = sum(part) - tot[1], moved = sum(abs(part - w * sum(part) - pt)) / 2), by = .(pop, scen, sim)][, .(err = sqrt(mean(d^2)), moved = mean(moved)), by = .(pop, scen)][ty, on = "pop"]; p <- function(x, y) mean(pmax(0, 100 * (1 - x / y)))
    data.table(method = m, score = (s[scen %in% nul, p(err, size)] + s[!scen %in% nul, p(err, size)] + s[!scen %in% c(nul, "shared"), p(moved, split)]) / 3) }))
}
Y <- lapply(c(old = "old", new = "new"), yard); y0 <- Y$old[o35d[truth %like% "yardstick"], on = "method", nomatch = NULL]; say("without mixed_trend, yardstick of H, against those of 35d:"); print(y0[, .(method, again = round(score, 1), was = round(overall, 1), new = round(Y$new$score[match(method, Y$new$method)], 1))]); stopifnot(nrow(y0) == 2, y0[, max(abs(score - overall))] < .1)
fwrite(rbind(rbindlist(lapply(S, `[[`, "score"), idcol = "weights"), rbindlist(D, idcol = "weights")[, world := "own model, 13 situations"], rbindlist(Map(rbind, D2, Y), idcol = "weights")[, world := "own model, without mixed_trend"], use.names = TRUE), "output/tables/symmetric_scores.csv")
ce <- rbindlist(lapply(S, `[[`, "cells"), idcol = "weights")[method == "H", .(score = mean(score), est = mean(est), truth = mean(truth)), by = .(weights, world, scen, part)]; fwrite(ce, "output/tables/symmetric_cells.csv")
say("scores"); print(dcast(fread("output/tables/symmetric_scores.csv"), world + method ~ weights, value.var = "score")[, .(world, method, old = round(old, 1), new = round(new, 1))]); say("mean estimate of H on deaths without a cohort effect"); print(dcast(ce[part == "false"], world ~ weights, value.var = "est")[, .(world, old = round(old, 1), new = round(new, 1))])

# ---- the other methods against H on the real deaths ---------------------------------------------
if (!file.exists("output/tables/refine_H_strict_causes_sym.csv")) quit("no")
h <- fread("output/tables/refine_H_strict_causes_sym.csv")[list == 16, .(country, sex, cause, w, H = 100 * H, H_quad = 100 * strict)]; m <- fread("output/tables/methods_causes.csv")[!method %in% c("H", "H_quad")][, est := 100 * est]; cd <- fread("output/tables/methods_coda.csv")
agree <- function(h) {
  z <- m[h, on = c(key, "cause"), allow.cartesian = TRUE][, rel := est - w * sum(est), by = c(key, "method")]; q <- cd[, .(country, sex, cause, coda)][h, on = c(key, "cause")][, `:=`(method = "coda", est = NA_real_, rel = 100 * w * (coda - sum(w * coda))), by = key]; z <- rbind(z, q[, !"coda"], use.names = TRUE); stopifnot(!anyNA(z$rel))
  z[, h := ifelse(method == "improvement", H_quad, H)][, hrel := h - w * sum(h), by = c(key, "method")]; z[, .(moved = sum(abs(rel - hrel)) / 2, moved_of = sum(abs(hrel)) / 2, top_partition = cause[which.max(rel)] == cause[which.max(hrel)]), by = c(key, "method")]
}
h0 <- fread("output/tables/refine_H_strict_causes.csv")[list == 16, .(country, sex, cause, w, H = 100 * H, H_quad = 100 * strict)]; was <- fread("output/tables/methods_agreement.csv"); a0 <- agree(h0)[was, on = c(key, "method")]; say("agreement with the old weights, largest difference from 35:", signif(a0[, max(abs(moved - 100 * i.moved), abs(moved_of - 100 * i.moved_of))], 2)); stopifnot(a0[, max(abs(moved - 100 * i.moved))] < .01, a0[, all(top_partition == i.top_partition)])
ag <- agree(h); fwrite(ag, "output/tables/symmetric_agreement.csv"); print(ag[!(method == "fixed_age" & country == "hungary" & sex == "f"), .(n = .N, moved = round(mean(moved), 1), of = round(mean(moved_of), 1), top_partition = sum(top_partition)), by = method])

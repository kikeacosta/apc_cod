# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 46. H for any group of cohorts, advantaged or penalised
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# question 1 of the project (user, 2026-12-26): which causes are behind the
# differences in cohort effects, for advantaged and for penalised cohorts. until
# 45, H was one contrast (1946-1964) with the weights of those cohorts. here the
# cohorts are free and the weights symmetric. definitions in index_functions.R
# fit      the main cause models of 33 (even knots, REML, ICD-10 step), once per
#          population, with the joint covariance of the cohort coefficients of all
#          causes. every contrast of tables is a linear function of them, so new
#          cohorts need no new fits: index_general(m, index_groups(centre, n, gap))
#          42 causes; Colombia 16
# tables   stops if H, strict H or their se with the old weights differ from 45
#   postwar  1946-1964 against 1925-1943 and 1967-1985: symmetric weights, and
#            those of the target or of the neighbours alone
#   scan     every group of 13 cohorts (centres 1934 to 1976) against the 13 on
#            each side, weights symmetric at each centre. the band is simultaneous
#            over the 43 centres: `crit` replaces 1.96 (95% quantile of the largest
#            |z|, 20000 draws). runs: centres in a row with the band off zero.
#            13: the widest group that still reaches the cohorts of the 1930s and 1970s
#            the first and last centres rest on cohorts seen at few ages
#            (1915-1927 above age 52, 1983-1995 below age 37)
# checks   mirror: a lone hump gives a false advantage beside it, half its size, so an
#          advantage next to a penalty needs to be larger than that to mean something
#          width: do the peaks move with groups of 9 to 17 cohorts?
#          golden: British cohorts 1925-1945, known for fast improvement (pace, not level)
# run     Rscript code/46_general_H.R fit [workers, 6] [countries file]   (after 33 and 43)
#         Rscript code/46_general_H.R tables              (seconds)
#         Rscript code/46_general_H.R checks              (seconds; prints only)
# output  data_inter/H_models.rds
#         output/tables/general_H_{postwar,postwar_causes,scan,runs}.csv
#         figures/general_H_scan.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); source("code/index_functions.R"); options(width = 200)
args <- commandArgs(TRUE); stopifnot(Sys.getenv("WHO_CAUSES") == "", length(args) >= 1, args[1] %in% c("fit", "tables", "checks")); mod_file <- "data_inter/H_models.rds"

if (args[1] == "fit") {
  icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
  one_input <- function(F, ct, sx) {
    cs <- setdiff(unique(tstrsplit(names(F), "|", fixed = TRUE)[[3]]), c("all", "covid")); fk <- lapply(setNames(nm = cs), function(k) F[[paste(ct, sx, k, sep = "|")]]); fk <- Filter(is_live, fk); d <- fk[[1]]$data
    stopifnot(vapply(fk, function(f) identical(f$data$year, d$year) && identical(f$data$age, d$age) && identical(f$spec$cohort_grid, fk[[1]]$spec$cohort_grid), TRUE))
    list(ct = ct, sx = sx, d = d[, .(age, year, pop)], grid = fk[[1]]$spec$cohort_grid, y0 = icd10[country == ct, y0], Y = sapply(fk, function(f) f$data$deaths))
  }
  F <- readRDS("data_inter/fits_who_mech.rds"); inp <- list(); for (ct in setdiff(who_index_ctrys, "colombia")) for (sx in c("m", "f")) inp[[paste(ct, sx)]] <- one_input(F, ct, sx)
  F <- readRDS("data_inter/fits_who.rds"); for (sx in c("m", "f")) inp[[paste("colombia", sx)]] <- one_input(F, "colombia", sx); rm(F); invisible(gc())
  one_pop <- function(z) {
    ds <- index_design(z$d, z$grid, z$y0); cs <- colnames(z$Y); M <- lapply(setNames(nm = cs), function(k) { r <- reml_fit(z$Y[, k], z$d$pop, ds); index_fit(z$Y[, k], z$d, ds, r$sp, r$b) }); names(M) <- paste(z$ct, z$sx, cs, sep = "|")
    V <- joint_cohort_vcov(M, z$ct, z$sx, cs); q <- ncol(ds$UC); stopifnot(V$idx == rep(seq_along(cs), each = q)); b <- sapply(M, function(f) f$coef[f$block == "C"]); colnames(b) <- cs
    list(country = z$ct, sex = z$sx, xs = index_xs, UC = ds$UC[match(index_xs, z$grid), ], b = b, V = V$V, D = rowsum(z$Y, z$d$year - z$d$age), bad = sum(!vapply(M, `[[`, TRUE, "converged")))
  }
  if (length(args) > 3) { inp <- Filter(function(z) z$ct %in% strsplit(args[3], ",")[[1]], inp); mod_file <- args[4] }   # a trial with some countries, saved elsewhere
  t0 <- proc.time()[3]; cl <- parallel::makeCluster(if (length(args) > 1) as.integer(args[2]) else 6L); invisible(parallel::clusterEvalQ(cl, { source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index")) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL }))
  out <- parallel::clusterApplyLB(cl, inp, one_pop); parallel::stopCluster(cl); names(out) <- names(inp); saveRDS(out, mod_file); say("fits not converged:", sum(vapply(out, `[[`, 1L, "bad")), "|", round((proc.time()[3] - t0) / 60, 1), "min |", round(file.size(mod_file) / 1e6), "MB"); quit(status = 0)
}

# ---- checks: mirror, width of the groups, the British golden generation ---------------------
if (args[1] == "checks") {
  m <- readRDS(mod_file); xs <- index_xs; f <- function(e, s) sprintf("%.1f (%.1f to %.1f)", 100 * e, 100 * (e - 1.96 * s), 100 * (e + 1.96 * s)); at <- function(C, c0, n = 13L) { g <- index_groups(c0, n); sum(index_contrast(xs, g$lo, g$mid, g$hi) * C) }
  say("mirror: a curve that is flat but for one hump or dip"); mi <- rbindlist(lapply(list(c(1955, 10), c(1955, 15), c(1960, 15)), function(h) rbindlist(lapply(c(hump = 1, dip = -1), function(s) { C <- s * ifelse(abs(xs - h[1]) < h[2], (1 + cos(pi * (xs - h[1]) / h[2])) / 2, 0); H <- sapply(1934:1976, function(c0) at(C, c0)); data.table(centre = h[1], half_width = h[2], max = max(H), at_max = (1934:1976)[which.max(H)], min = min(H), at_min = (1934:1976)[which.min(H)], smaller_to_larger = min(abs(range(H))) / max(abs(H))) }), idcol = "shape"))); print(mi[, lapply(.SD, function(v) if (is.double(v)) round(v, 2) else v)]); stopifnot(mi[, abs(smaller_to_larger - .5) < .02])
  s <- fread("output/tables/general_H_scan.csv")[, .(high = max(H[centre >= 1948]), high_at = centre[centre >= 1948][which.max(H[centre >= 1948])], low = min(H[centre <= 1950]), low_at = centre[centre <= 1950][which.min(H[centre <= 1950])]), by = .(country, sex)][, ratio := -low / high]; say("largest advantage around 1940 against the largest later penalty (mirror alone: 0.5)"); print(s[high > 0][order(ratio), .(country, sex, high = round(100 * high, 1), high_at, low = round(100 * low, 1), low_at, ratio = round(ratio, 2))])
  wd <- rbindlist(lapply(m, function(z) { C <- z$UC %*% z$b; rbindlist(lapply(c(9L, 13L, 17L), function(n) { h <- (n - 1) / 2; cc <- max(1950, 1915 + n + h):min(1976, 1995 - n - h); H <- sapply(cc, function(c0) { g <- index_groups(c0, n); 100 * sum(index_contrast(xs, g$lo, g$mid, g$hi) %*% C * index_group_weights(z$D, g)) }); data.table(country = z$country, sex = z$sex, n, peak = cc[which.max(H)], H = max(H)) })) }))
  say("peak after 1950 by width of the groups"); print(dcast(wd, country + sex ~ n, value.var = c("peak", "H"))[, lapply(.SD, function(v) if (is.double(v)) round(v, 1) else v)]); say("peak moves by two years or less in", wd[, max(peak) - min(peak), by = .(country, sex)][, sum(V1 <= 2)], "of", length(m), "populations")
  gold <- list(lo = 1915:1924, mid = 1925:1945, hi = 1946:1955); g <- rbindlist(lapply(m, function(z) { x <- index_general(z, gold); k <- names(sort(x$part["pace", ]))[1:3]; data.table(country = z$country, sex = z$sex, level = f(x$total["H"], x$se["H"]), pace = f(x$total["pace"], x$se["pace"]), below = x$total["pace"] + 1.96 * x$se["pace"] < 0, first_causes = paste(sprintf("%s %.1f", k, 100 * x$part["pace", k]), collapse = ", ")) }))
  say("cohorts 1925-1945 against 1915-1924 and 1946-1955; pace per 10 cohorts below zero in", g[, sum(below)], "of", nrow(g)); print(g[, !"below"]); quit("no")
}

# ---- tables --------------------------------------------------------------------------------
mods <- readRDS(mod_file); id <- function(m, x) cbind(country = m$country, sex = m$sex, x); xs <- index_xs
pw <- rbindlist(lapply(mods, function(m) { e <- lapply(setNames(nm = c("symmetric", "target", "neighbours")), function(t) index_general(m, index_postwar, t)); s <- e$symmetric
  id(m, data.table(causes = ncol(m$b), H = s$total["H"], H_se = s$se["H"], strict = s$total["strict"], strict_se = s$se["strict"], H_target = e$target$total["H"], H_target_se = e$target$se["H"], strict_target = e$target$total["strict"], strict_target_se = e$target$se["strict"], H_neighbours = e$neighbours$total["H"], strict_neighbours = e$neighbours$total["strict"], pace = s$total["pace"], pace_se = s$se["pace"])) }))
cau <- rbindlist(lapply(mods, function(m) { s <- index_general(m, index_postwar); id(m, data.table(cause = colnames(m$b), w = s$w, H = s$part["H", ], H_se = s$part_se["H", ], strict = s$part["strict", ], strict_se = s$part_se["strict", ])) }))
# with the old weights: the same as 45
o <- fread("output/tables/refine_H_strict.csv")[version == "main" & list == ifelse(country == "colombia", 16, 42)][pw, on = .(country, sex)]; dif <- o[, max(abs(H - H_target), abs(H_se - H_target_se), abs(strict - strict_target), abs(strict_se - strict_target_se))]; say("largest difference from 45 with the old weights, log points x 100:", signif(100 * dif, 2)); stopifnot(!anyNA(o$H), dif < 1e-6)
# properties: parts add up; symmetric = mean of the two; lines in the causes, and quadratics for strict H and pace, change nothing; swapped roles change the sign
set.seed(46); chk <- vapply(mods, function(m) { s <- index_general(m, index_postwar); g <- index_postwar; con <- index_contrast(xs, g$lo, g$mid, g$hi); st <- index_strict(con, xs); pc <- index_pace(xs, g); K <- ncol(m$b); C <- m$UC %*% m$b; ln <- outer(xs - 1955, rnorm(K, 0, .05)) + rep(rnorm(K), each = length(xs)); qd <- outer((xs - 1955)^2, rnorm(K, 0, .002))
  sh <- function(z) index_weights(m$D, as.integer(rownames(m$D)) %in% z); w_swap <- ((sh(g$lo) + sh(g$hi)) / 2 + sh(g$mid)) / 2      # target and neighbours swapped: the contrast is -con
  max(abs(rowSums(s$part) - s$total), abs(sum(con %*% (C + ln) %*% s$w) - s$total["H"]), abs(sum(st %*% (C + ln + qd) %*% s$w) - s$total["strict"]), abs(sum(pc %*% (C + ln + qd) %*% s$w) - s$total["pace"]), abs(sum(-con %*% C %*% w_swap) + s$total["H"])) }, 1); stopifnot(chk < 1e-8, pw[, max(abs(H - (H_target + H_neighbours) / 2))] < 1e-12); say("properties hold in all the populations")
fwrite(pw, "output/tables/general_H_postwar.csv"); fwrite(cau, "output/tables/general_H_postwar_causes.csv")

# every group of 13 cohorts, with a simultaneous band
centres <- 1934:1976; n_scan <- 13L
scan <- rbindlist(lapply(mods, function(m) { e <- lapply(centres, function(c0) index_general(m, index_groups(c0, n_scan))); tg <- vapply(centres, function(c0) index_general(m, index_groups(c0, n_scan), "target")$total["H"], 1); g <- function(f, k) vapply(e, function(z) z[[f]][[k]], 1)
  crit <- function(k) { L <- t(sapply(e, function(z) z$L[k, ])); S <- L %*% m$V %*% t(L); r <- psd_root(S / outer(sqrt(diag(S)), sqrt(diag(S)))); set.seed(46); unname(quantile(apply(abs(r %*% matrix(rnorm(nrow(r) * 2e4), nrow(r))), 2, max), .95)) }
  id(m, data.table(centre = centres, H = g("total", 1), H_se = g("se", 1), crit = crit(1), strict = g("total", 2), strict_se = g("se", 2), strict_crit = crit(2), H_target = tg)) }))
fwrite(scan, "output/tables/general_H_scan.csv")
runs <- scan[, .(centre, H, strict, state = fcase(H - crit * H_se > 0, "penalised", H + crit * H_se < 0, "advantaged", default = "neither"), strict_ok = abs(strict) > strict_crit * strict_se & sign(strict) == sign(H)), by = .(country, sex)][, run := rleid(state), by = .(country, sex)][state != "neither", .(from = min(centre), to = max(centre), peak = centre[which.max(abs(H))], H_peak = H[which.max(abs(H))], strict_peak = strict[which.max(abs(H))], strict_share = mean(strict_ok)), by = .(country, sex, state, run)][, !"run"]
fwrite(runs, "output/tables/general_H_runs.csv")

r1 <- function(x) x[, lapply(.SD, function(v) if (is.double(v)) round(100 * v, 1) else v)]; f <- function(e, s) sprintf("%.1f (%.1f to %.1f)", 100 * e, 100 * (e - 1.96 * s), 100 * (e + 1.96 * s))
say("post-war cohorts, log points x 100"); print(pw[order(-H), .(country, sex, H = f(H, H_se), strict = f(strict, strict_se), target = round(100 * H_target, 1), neighbours = round(100 * H_neighbours, 1), pace = f(pace, pace_se))])
say("runs of centres with the simultaneous band off zero"); print(runs[, .(country, sex, state, from, to, peak, H = round(100 * H_peak, 1), strict = round(100 * strict_peak, 1), strict_share = round(strict_share, 2))], nrows = 200)

# ---- figure: H of every group of 13 cohorts, one panel per population ------------------------
nm <- c(spain = "Spain", france = "France", belgium = "Belgium", netherlands = "Netherlands", italy = "Italy", uk = "UK", usa = "USA", canada = "Canada", australia = "Australia", hungary = "Hungary", japan = "Japan", colombia = "Colombia")
g <- scan[, .(country, sex, centre, H = 100 * H, lo = 100 * (H - crit * H_se), hi = 100 * (H + crit * H_se))][, state := fcase(lo > 0, "Penalised", hi < 0, "Advantaged", default = NA_character_)]
g <- g[country %in% names(nm)][, pop := factor(paste(country, sex), as.vector(outer(c("m", "f"), names(nm), function(s, k) paste(k, s))), as.vector(outer(c("men", "women"), nm, function(s, k) paste0(k, ", ", s))))][, seg := rleid(state), by = pop]
p <- ggplot(g, aes(centre, H)) + annotate("rect", xmin = 1946, xmax = 1964, ymin = -Inf, ymax = Inf, fill = "#f1efe9") + geom_hline(yintercept = 0, linewidth = .3, colour = "#666666") + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#c9c9c9", alpha = .7) + geom_line(linewidth = .35, colour = "#191919") +
  geom_line(data = g[!is.na(state)], aes(colour = state, group = seg), linewidth = 1.1) + scale_colour_manual(values = c(Penalised = "#d0453e", Advantaged = "#2a78d6"), breaks = c("Penalised", "Advantaged")) + facet_wrap(~pop, ncol = 6) + scale_x_continuous(breaks = c(1940, 1955, 1970), expand = expansion(mult = .02)) +
  labs(x = "Birth cohort at the centre of each group of 13 (shaded: 1946-1964)", y = "H (log points x 100), against the 13 cohorts on each side", colour = NULL) + theme_minimal(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(linewidth = .25, colour = "#e6e6e6"), strip.text = element_text(face = "bold", hjust = 0, size = 7.4, colour = "#191919"), axis.text = element_text(colour = "#666666", size = 6.6), axis.title = element_text(colour = "#666666", size = 7.4), legend.position = "top", legend.justification = "left", legend.text = element_text(size = 7.6, colour = "#191919"), legend.margin = margin(0, 0, 0, 0))
ggsave("figures/general_H_scan.png", p, width = 19, height = 13.5, units = "cm", dpi = 300, bg = "white"); say("figures/general_H_scan.png written")

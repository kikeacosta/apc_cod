# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 71. How large are the cohort effects next to the long-term trend?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31: a yardstick for the nonlinear effects
# trend    the linear trend of a cause cannot be divided between period and cohort, but its sum d_k can
#          be estimated: the yearly change at a given age, from one year to the next and from one
#          cohort to the next alike. T = sum_k w_k d_k / sum_k w_k, with the weights of H, so trend and H are the
#          linear and the nonlinear part of the same average of causes. negative: progress
#          one T per population, with the weights of its main rise (UK women: of their fall), so that years compare
#          H and nothing else. with the weights of each group T differs: near zero for the youngest US
#          groups, where overdose weighs most, and their years explode
# years    H / -T: how many years of average progress a penalty (advantage) is worth. a change of unit
# progress between the two ends of a fall or a rise, gap = distance of their centres in cohorts, same age:
#            expected   gap x T
#            realised   gap x T + C(second group) - C(first group), means of the 9 cohorts, C the weighted cohort curve
#          moving a line from trend to cohorts changes neither the sum nor its meaning. it leaves out the period
#          bends: it is what the cohorts would show if the period had followed its straight line. so the
#          expected part depends on where the line of the bends is set (no line over the years and
#          cohorts of the data); the realised part does so only for the period bends.
#          difference of levels, not of H: H compares with the neighbours on each side
# HIV/AIDS left out of T and of progress: its deaths start from none and its line has no meaning. H keeps it
# errors   joint for trends and cohort curves of all causes (24), x se_scale, plus the error in the population: of H
#          (59), of the trend and of the difference of level between two groups (61), taken as independent. ratios: 4000
#          draws. *_deaths: without the population. zero: the band of H with the population (59) includes zero
# run      H_WEIGHTS=symmetric Rscript code/71_trend_yardstick.R fit [workers, 6]    (3 min)
#          H_WEIGHTS=symmetric Rscript code/71_trend_yardstick.R tables              (after 53, 59 and 61)
# output   data_inter/trend_models.rds (not in git)
#          output/tables/trend_{groups,progress,causes,scan}.csv, figures/trend_yardstick.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); fs <- c("apc", "decomp", "refine", "joint", "index", "dynamic"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); options(width = 200)
args <- commandArgs(TRUE); stopifnot(h_sym, length(args) >= 1, args[1] %in% c("fit", "tables")); mod_file <- "data_inter/trend_models.rds"
if (args[1] == "fit") {
  icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; F <- readRDS("data_inter/fits_who_mech.rds"); inp <- list(); for (ct in setdiff(who_index_ctrys, "colombia")) for (sx in c("m", "f")) inp[[paste(ct, sx)]] <- dyn_input(F, ct, sx, icd10[country == ct, y0]); rm(F)
  one <- function(z) { ds <- index_design(z$d, z$grid, z$y0); cs <- colnames(z$Y); M <- lapply(setNames(nm = cs), function(k) { d1 <- if (k == "hiv") dyn_window(ds, z$d, hiv_end) else ds; r <- reml_fit(z$Y[, k], z$d$pop, d1); index_fit(z$Y[, k], z$d, d1, r$sp, r$b) })
    ok <- all(vapply(M, `[[`, TRUE, "converged")); b <- sapply(M, function(f) f$coef[f$block %in% c("d", "C")]); M <- lapply(M, function(f) { stopifnot(which(f$block == "d") < min(which(f$block == "C"))); f$block[f$block == "d"] <- "C"; f }); names(M) <- paste(z$ct, z$sx, cs, sep = "|")
    list(country = z$ct, sex = z$sx, xs = z$grid, UC = ds$UC, b = b, V = joint_cohort_vcov(M, z$ct, z$sx, cs)$V * se_scale^2, D = rowsum(z$Y, z$d$year - z$d$age), ok = ok) }       # b, V: trend first, then the cohort curve
  nw <- if (length(args) > 1) as.integer(args[2]) else 6L; cl <- parallel::makeCluster(nw); parallel::clusterExport(cl, "fs"); invisible(parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL }))
  o <- parallel::parLapplyLB(cl, inp, one, chunk.size = 1); parallel::stopCluster(cl); saveRDS(o, mod_file); say("not converged:", sum(!vapply(o, `[[`, TRUE, "ok"))); quit("no")
}
mods <- readRDS(mod_file); stopifnot(vapply(mods, `[[`, TRUE, "ok")); G <- fread("output/tables/turns_groups.csv")[country != "colombia"]; S <- fread("output/tables/turns_stretches.csv")[country != "colombia"]; r1 <- function(x) round(100 * x, 1); set.seed(73); pn <- matrix(rnorm(8000), 2); set.seed(55)
PH <- fread("output/tables/poperr_sigma.csv")[set == "others"]; PX <- fread("output/tables/poperr_supplement.csv"); PG <- fread("output/tables/poperr_groups.csv")[set == "others"]; PC <- fread("output/tables/poperr_scan.csv")[set == "others"]
pop_sd <- function(ct, sx, what, g = NA) { v <- if (what == "H") PH[country == ct & sex == sx, sigma] else PX[kind == what & country == ct & sex == sx & (what != "level" | gap %in% g), sigma]; stopifnot(length(v) == 1); v }
w_at <- function(m, c0) setNames(as.vector(index_group_weights(m$D, index_groups(c0, n_grp))), colnames(m$D)); q95 <- function(v) unname(quantile(v, c(.025, .975)))
w_pop <- function(ct, sx, m) { s <- S[country == ct & sex == sx][order(-main)][1]; (w_at(m, s$from) + w_at(m, s$to)) / 2 }
# estimate and draws of linear functions. A: functions x (trend, cohort coefficients) of one cause; W: functions x causes
draws <- function(m, A, W) { L <- t(sapply(seq_len(nrow(A)), function(i) as.vector(outer(A[i, ], W[i, ])))); e <- as.vector(L %*% as.vector(m$b)); list(e = e, z = e + psd_root(L %*% m$V %*% t(L)) %*% matrix(rnorm(nrow(L) * 4000), nrow(L)), part = (A %*% m$b) * W) }
out <- lapply(mods, function(m) {
  id <- data.table(country = m$country, sex = m$sex); cs <- colnames(m$b); nh <- cs != "hiv"; no_hiv <- function(w) w * nh / sum(w[nh]); q <- ncol(m$UC); tr <- c(1, numeric(q)); mean9 <- function(c0) c(0, colMeans(m$UC[match((c0 - h):(c0 + h), m$xs), ]))
  w0 <- no_hiv(w_pop(m$country, m$sex, m)); g <- G[country == m$country & sex == m$sex]; gr <- rbindlist(lapply(seq_len(nrow(g)), function(i) { w <- w_at(m, g$centre[i]); x <- index_groups(g$centre[i], n_grp); a <- c(0, as.vector(index_contrast(m$xs, x$lo, x$mid, x$hi) %*% m$UC)); o <- draws(m, rbind(tr, a), rbind(w0, w)); stopifnot(abs(o$e[2] - g$H[i]) < 1e-4); yd <- q95(-o$z[2, ] / o$z[1, ]); z <- o$z + c(pop_sd(m$country, m$sex, "trend"), pop_sd(m$country, m$sex, "H")) * pn; y <- q95(-z[2, ] / z[1, ]); b <- PG[country == m$country & sex == m$sex & centre == g$centre[i]]; stopifnot(nrow(b) == 1)
    cbind(id, data.table(sign = g$sign[i], centre = g$centre[i], complete = g$complete[i], H = o$e[2], trend = o$e[1], trend_se = sd(z[1, ]), years = -o$e[2] / o$e[1], years_lo = y[1], years_hi = y[2], years_lo_deaths = yd[1], years_hi_deaths = yd[2], zero = b$lo <= 0 & b$hi >= 0)) }))
  s <- S[country == m$country & sex == m$sex]; if (!nrow(s)) return(list(gr = gr)); st <- lapply(seq_len(nrow(s)), function(i) { w <- no_hiv((w_at(m, s$from[i]) + w_at(m, s$to[i])) / 2); gap <- s$to[i] - s$from[i]; dC <- mean9(s$to[i]) - mean9(s$from[i]); o <- draws(m, rbind(gap * tr, dC), rbind(w, w)); shd <- q95(1 + o$z[2, ] / o$z[1, ]); z <- o$z + c(gap * pop_sd(m$country, m$sex, "trend"), pop_sd(m$country, m$sex, "level", gap)) * pn; sh <- q95(1 + z[2, ] / z[1, ]); re <- q95(colSums(z)); k <- cbind(id, s[i, .(type, from, to, main)])
    list(p = cbind(k, data.table(complete = s$complete[i], swing = s$swing[i], gap, trend = o$e[1] / gap, expected = o$e[1], bend = o$e[2], realised = sum(o$e), realised_lo = re[1], realised_hi = re[2], share = 1 + o$e[2] / o$e[1], share_lo = sh[1], share_hi = sh[2], share_lo_deaths = shd[1], share_hi_deaths = shd[2])), k = cbind(k, data.table(cause = cs, w, expected = o$part[1, ], bend = o$part[2, ]))) })
  list(gr = gr, p = rbindlist(lapply(st, `[[`, "p")), k = rbindlist(lapply(st, `[[`, "k")))
})
f <- function(n) rbindlist(lapply(out, `[[`, n)); gr <- f("gr"); p <- f("p"); k <- f("k"); stopifnot(k[, .(e = sum(expected), b = sum(bend)), by = .(country, sex, from, to)][p, on = .(country, sex, from, to), max(abs(e - expected), abs(b - bend))] < 1e-10); fwrite(gr, "output/tables/trend_groups.csv"); fwrite(p, "output/tables/trend_progress.csv"); fwrite(k, "output/tables/trend_causes.csv")
say("groups: H, yearly trend (%), years of progress"); print(gr[, .(country, sex, sign, centre, H = r1(H), trend = round(100 * trend, 2), se = round(100 * trend_se, 2), years = round(years, 1), lo = round(years_lo, 1), hi = round(years_hi, 1))], nrows = 100)
say("progress between the two ends"); print(p[, .(country, sex, type, from, to, main, trend = round(100 * trend, 2), swing = r1(swing), expected = r1(expected), bend = r1(bend), realised = r1(realised), lo = r1(realised_lo), hi = r1(realised_hi), share = round(100 * share), s_lo = round(100 * share_lo), s_hi = round(100 * share_hi))], nrows = 100)
say("main rises by cause, sum over populations"); print(k[main == TRUE, .(expected = r1(sum(expected)), bend = r1(sum(bend)), realised = r1(sum(expected + bend))), by = cause][order(-abs(bend))][1:15])

# ---- every group of nine cohorts in years of progress, for the map ------------------------------
sc <- fread("output/tables/dynamic_scan.csv")[country != "colombia"]; sc <- PC[, .(country, sex, centre, H59 = H, half = crit_pop * se_pop)][sc, on = .(country, sex, centre)]; stopifnot(sc[, max(abs(H - H59))] < 1e-6); sc[, clear := abs(H) > half]      # state: noise of deaths only; clear: with the population too
sc[, trend := { m <- mods[[paste(country[1], sex[1])]]; stopifnot(!is.null(m)); w <- w_pop(country[1], sex[1], m) * (colnames(m$b) != "hiv"); sum(w * m$b[1, ]) / sum(w) }, by = .(country, sex)][, years := -H / trend]; stopifnot(sc$trend < 0)      # years > 0: penalised, progress lost
fwrite(sc[, .(country, sex, centre, H, state, clear, trend, years)], "output/tables/trend_scan.csv"); say("map, years:", paste(round(range(sc$years), 1), collapse = " to "))
nm <- c(usa = "USA", canada = "Canada", australia = "Australia", uk = "UK", france = "France", belgium = "Belgium", netherlands = "Netherlands", italy = "Italy", spain = "Spain", hungary = "Hungary", japan = "Japan"); ink <- "#191919"; ink2 <- "#666666"; sxl <- c(m = "Men", f = "Women")
th <- theme_minimal(base_size = 8) + theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8, colour = ink), axis.text = element_text(colour = ink2, size = 7), axis.text.y = element_text(colour = ink, size = 7.4), axis.title = element_text(colour = ink2, size = 7.4), legend.text = element_text(size = 7, colour = ink), legend.title = element_text(size = 7.2, colour = ink), legend.position = "top", legend.justification = "left", plot.title = element_text(size = 8.6, face = "bold", colour = ink), plot.title.position = "plot")
d <- sc[, .(row = factor(nm[country], rev(nm)), sx = factor(sxl[sex], sxl), centre, years, found = state != "neither", clear)]; lim <- 10; tx <- sc[, .(t = mean(trend)), by = .(country, sex)][, .(row = factor(nm[country], rev(nm)), sx = factor(sxl[sex], sxl), lab = sprintf("%.1f%%", 100 * t))]
pk <- d[found == TRUE][, seg := rleid(sign(years), centre - seq_len(.N)), by = .(row, sx)][, .SD[which.max(abs(years))], by = .(row, sx, seg)]      # the strongest cohort of each clear stretch gets its number; dagger if it is no longer clear with the population
p1 <- ggplot(d, aes(centre, row)) + geom_tile(aes(fill = pmax(pmin(years, lim), -lim), alpha = clear), height = .82, width = 1) + geom_text(data = pk, aes(x = pmin(pmax(centre, 1931), 1968), label = paste0(sub("-", "\u2212", sprintf("%+.0f", years)), ifelse(clear, "", "\u2020")), colour = abs(years) > 5 & clear), size = 2.1, show.legend = FALSE) + geom_text(data = tx, aes(x = 1971.2, label = sub("-", "\u2212", lab)), hjust = 0, size = 2.3, colour = ink2) + scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "white")) +
  scale_fill_gradient2(low = "#1c5cab", mid = "#f0efec", high = "#c0322d", limits = c(-lim, lim), breaks = c(-10, -5, 0, 5, 10), labels = c("10+ gained", "5", "0", "5", "10+ lost"), name = "Years of average progress") + scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .35), guide = "none") + facet_wrap(~sx, nrow = 1) + scale_x_continuous(breaks = seq(1930, 1970, 10), expand = expansion(add = c(.5, 6))) +
  guides(fill = guide_colourbar(barwidth = unit(6.5, "cm"), barheight = unit(.25, "cm"), title.position = "top")) + labs(title = "A. Relative advantage and disadvantage of each group of nine cohorts, in years of progress", x = "Birth cohort at the centre of the group. Right: average change of mortality per year. Pale: not clearly different from zero", y = NULL) + th
e <- p[, .(row = factor(nm[country], rev(nm)), sx = factor(sxl[sex], sxl), type, main, complete, share, share_lo, share_hi, share_lo_deaths, share_hi_deaths)][type == "fall" | main][, .SD[if (type[1] == "fall") 1L else seq_len(.N)], by = .(row, sx, ty = type)]     # first fall and main rise
cl <- c(fall = "#2a78d6", rise = "#c0322d"); p2 <- ggplot(e, aes(100 * share, row, colour = ty)) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) + geom_vline(xintercept = 100, linewidth = .3, colour = ink2, linetype = "dashed") + geom_linerange(aes(xmin = 100 * share_lo, xmax = 100 * share_hi), linewidth = .35, position = position_dodge(width = .5)) + geom_linerange(aes(xmin = 100 * share_lo_deaths, xmax = 100 * share_hi_deaths), linewidth = 1, position = position_dodge(width = .5)) + geom_point(size = 1.8, position = position_dodge(width = .5)) + facet_wrap(~sx, nrow = 1) +
  scale_colour_manual(values = cl, labels = c("Fall: from penalised to advantaged cohorts", "Rise: from advantaged to penalised cohorts"), name = NULL) + labs(title = "B. Progress between the two ends of a fall or a rise, as a share of what the trend alone would give", x = "Share of the expected progress (%). Dashed: exactly the trend. Below zero: mortality went up", y = NULL) + th + theme(panel.grid.major.y = element_line(colour = "#eeeeee", linewidth = .25))
ggsave("figures/trend_yardstick.png", p1 / p2 + plot_layout(heights = c(1.05, 1)), width = 19, height = 19, units = "cm", dpi = 300, bg = "white"); say("tables and figure written")

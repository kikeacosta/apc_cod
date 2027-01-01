# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 70. Period effects beside the cohort effects, by cause; HIV and overdose by age
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31: a supplement to the cohort results, not a second result
#
# A. curves  the models of 49 have a period curve P_k(p) next to the cohort curve C_k(c), both
#            without their straight line. here both are averaged with the SAME fixed weights w_k:
#            sum_k w_k P_k(p) and sum_k w_k C_k(c). lines cancel in any contrast of the first as
#            they do in H, and causes add up. weights: those of the main rise of 53 (mean of
#            the symmetric weights of its two groups), so the cohort curves give that rise back
#   not in it the straight line: most of the change over time, and no data can share it out between
#            period and cohort. nor the jump at ICD-10, which also takes any real sudden change of
#            that year. HIV/AIDS has a further age x period term until 2001 (49): part of its
#            epidemic is in neither curve
#   HIV/AIDS is left out of the period side and of both totals (total). its deaths go from none to thousands, so on a
#            log scale the years without deaths make the curve: 35 points in US men, for 2 % of the
#            weight. its cohort curve is shown, and B treats it. with_hiv: totals with it, for the check only
#   size     root mean square of the contrast of H (9 years against the 9 on each side) over all
#            centres, the same ruler for years and cohorts. noise adds to both. years allow 15 centres
#            only (1992-2006; Spain 14). size_sd: a second ruler, the sd of the curve inside windows of the
#            length of the period, each without its own line
# B. ages    a period effect shared by all ages is already out of H. what can pass for a cohort
#            effect is a period effect that differs by age. so for HIV/AIDS and overdose, where
#            they add at least 0.5 points to the main rise or to the penalised group at its end:
#            same    one period curve for all ages, no cohort effect
#            same_C  + cohort effect
#            band    own trend and period curve in ages 20-34, 35-49, 50-64, 65-79, no cohort effect
#            band_C  + cohort effect: only what is seen between the 5-year groups inside a band, or
#                    lasts from one band to the next, can go to the cohorts
#            band10, band10_C  the same with six bands of ten years: a harder test, less is left to the cohorts
#            quantity: contribution to the main rise. a rise is the difference of two contrasts with the same
#            spacing, so quadratics of cohort cancel in it as lines do: strict and plain version are equal
#            (checked), and a period trend that gets steadily steeper with age cannot make it
#   se_pop   se with the error in the population too: that of the rise (59) times the weight of the cause (figures mode)
#   check    deaths simulated from `band` (truth: no cohort effect) and from `same_C` (truth: its
#            own), noise with the dispersion of band_C: what same_C and band_C report on them. it covers
#            differences between bands; those between the ages of one band are not covered
# run      H_WEIGHTS=symmetric Rscript code/70_period_beside_cohort.R fit [workers, 6]    (8 min)
#          H_WEIGHTS=symmetric Rscript code/70_period_beside_cohort.R ages [workers, 6] [sims, 50]    (8 min; sims 0: refits only, keeps the simulations, 1 min)
#          H_WEIGHTS=symmetric Rscript code/70_period_beside_cohort.R figures      (after 43, 49, 53, 59; again after ages)
# output   data_inter/period_models.rds, period_ages.rds (not in git)
#          output/tables/period_{curves,size,ages,ages_fit,ages_check}.csv
#          figures/period_cohort_causes.png, period_size.png, period_ages_hiv.png, period_ages_overdose.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); fs <- c("apc", "decomp", "refine", "joint", "index", "dynamic"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); options(width = 200)
args <- commandArgs(TRUE); stopifnot(h_sym, length(args) >= 1, args[1] %in% c("fit", "ages", "figures")); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 6L; nsim <- if (length(args) > 2) as.integer(args[3]) else 50L
mod_file <- "data_inter/period_models.rds"; age_file <- "data_inter/period_ages.rds"
rise <- fread("output/tables/turns_stretches.csv")[main == TRUE & country != "colombia"]
con_at <- function(xs, c0) { g <- index_groups(c0, n_grp); index_contrast(xs, g$lo, g$mid, g$hi) }
w_rise <- function(D, low, high) { w <- (index_group_weights(D, index_groups(low, n_grp)) + index_group_weights(D, index_groups(high, n_grp))) / 2; setNames(as.vector(w), colnames(D)) }
inputs <- function() { icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; F <- readRDS("data_inter/fits_who_mech.rds")
  setNames(lapply(seq_len(nrow(rise)), function(i) dyn_input(F, rise$country[i], rise$sex[i], icd10[country == rise$country[i], y0])), rise[, paste(country, sex)]) }
run_par <- function(x, f, export = character()) { cl <- parallel::makeCluster(nw); on.exit(parallel::stopCluster(cl)); parallel::clusterExport(cl, c("fs", export), envir = globalenv())
  invisible(parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL })); parallel::parLapplyLB(cl, x, f, chunk.size = 1) }

# covariance of any block of the coefficients, with the error model of the cohort effects (24): the
# functions of 24 take the block called C, so the wanted one is given that name
block_vcov <- function(M, z, cs, block, sol = NULL) { M <- lapply(M, function(f) { f$block <- ifelse(f$block == block, "C", ifelse(f$block == "C", "was_C", f$block)); f }); names(M) <- paste(z$ct, z$sx, cs, sep = "|"); joint_cohort_vcov(M, z$ct, z$sx, cs, sol = sol) }

# ---- A. models of 49, keeping the period curves ------------------------------------------------
fit_both <- function(z) {
  ds <- index_design(z$d, z$grid, z$y0); cs <- colnames(z$Y); one_fit <- function(k, ds) { r <- reml_fit(z$Y[, k], z$d$pop, ds); index_fit(z$Y[, k], z$d, ds, r$sp, r$b) }
  M <- lapply(setNames(nm = cs), function(k) one_fit(k, if (k == "hiv") dyn_window(ds, z$d, hiv_end) else ds))
  VC <- block_vcov(M, z, cs, "C"); VP <- block_vcov(M, z, cs, "P", sol = VC$sol); g <- function(b) { r <- sapply(M, function(f) f$coef[f$block == b]); colnames(r) <- cs; r }
  yr <- sort(unique(z$d$year)); UP <- ds$X$P[match(yr, z$d$year), ]; dimnames(UP) <- NULL
  list(country = z$ct, sex = z$sx, xs = z$grid, yr = yr, UC = ds$UC, UP = UP, bC = g("C"), bP = g("P"), VC = VC$V * se_scale^2, VP = VP$V * se_scale^2, D = rowsum(z$Y, z$d$year - z$d$age), y0 = z$y0, bad = sum(!vapply(M, `[[`, TRUE, "converged")))
}
if (mode == "fit") { t0 <- proc.time()[3]; o <- run_par(inputs(), fit_both, "block_vcov"); saveRDS(o, mod_file); say("fits not converged:", sum(vapply(o, `[[`, 1L, "bad")), "|", round((proc.time()[3] - t0) / 60, 1), "min"); quit("no") }

# ---- B. HIV/AIDS and overdose: period curves by age --------------------------------------------
bands <- c("20-34" = 20, "35-49" = 35, "50-64" = 50, "65-79" = 65); bands10 <- seq(20, 70, 10);
items <- { tc <- fread("output/tables/turns_causes.csv")[cause %in% c("hiv", "overdose")]; a <- tc[what == "rise"][rise, on = .(country, sex, from, to), nomatch = NULL][, .(country, sex, cause, low, high, H_53 = H)]
  a <- tc[what == "penalised", .(country, sex, cause, high = from, penalty_53 = H)][a, on = .(country, sex, cause, high)]; a[H_53 >= .005 | penalty_53 >= .005][order(cause, -H_53)] }
six <- c("same", "same_C", "band", "band_C", "band10", "band10_C")
age_design <- function(d, grid, y0, model) {
  ds <- index_design(d, grid, y0); if (!grepl("_C$", model)) { ds$X$C <- NULL; ds$pen$C <- NULL }
  if (grepl("^band", model)) { bb <- if (grepl("^band10", model)) bands10 else bands; b <- findInterval(d$age, bb); P <- ds$X$P; pP <- ds$pen$P; dr <- as.vector(ds$X$d); ds$X$P <- NULL; ds$pen$P <- NULL; ds$X$d <- outer(b, seq_along(bb), "==") * dr; for (j in seq_along(bb)) { n <- paste0("P", j); ds$X[[n]] <- P * (b == j); ds$pen[[n]] <- pP } }
  ds$Xm <- unname(do.call(cbind, ds$X)); ds$blk <- rep(names(ds$X), vapply(ds$X, ncol, 1)); ds
}
dev_of <- function(y, mu) 2 * sum(ifelse(y > 0, y * log(y / mu), 0) - (y - mu))
fit_ages <- function(it) {
  z <- it$z; d <- z$d; y <- z$Y[, it$cause]; mods <- if (it$chunk == 1) six else c("same_C", "band", "band_C"); ds <- lapply(setNames(nm = mods), function(m) age_design(d, z$grid, z$y0, m)); fit1 <- function(y, m, light = FALSE) { r <- reml_fit(y, d$pop, ds[[m]]); index_fit(y, d, ds[[m]], r$sp, r$b, light) }
  M <- lapply(setNames(nm = mods), function(m) fit1(y, m)); a <- con_at(z$grid, it$high) - con_at(z$grid, it$low); stopifnot(max(abs(a - index_strict(a, z$grid))) < 1e-9); A <- t(a) %*% ds$same_C$UC; w <- w_rise(rowsum(z$Y, d$year - d$age), it$low, it$high)[[it$cause]]
  est <- function(f) as.vector(w * A %*% f$coef[f$block == "C"]); id <- data.table(country = z$ct, sex = z$sx, cause = it$cause)
  part <- fit <- cu <- NULL; if (it$chunk == 1) {
  part <- rbindlist(lapply(c("same_C", "band_C", "band10_C"), function(m) { V <- block_vcov(M[m], z, it$cause, "C")$V * se_scale^2; cbind(id, data.table(model = m, est = est(M[[m]]), se = w * sqrt(pmax(0, rowSums((A %*% V) * A))))) }))
  fit <- rbindlist(lapply(six, function(m) cbind(id, data.table(model = m, deaths = sum(y), deviance = dev_of(y, M[[m]]$data$fitted), edf = M[[m]]$edf, phi = M[[m]]$phi, cells = length(y), converged = M[[m]]$converged))))
  yr <- sort(unique(d$year)); UP <- ds$same$X$P[match(yr, d$year), ]; cu <- rbindlist(lapply(c("band", "band_C", "band10", "band10_C"), function(m) { bb <- if (grepl("^band10", m)) bands10 else bands; rbindlist(lapply(seq_along(bb), function(j) { b <- paste0("P", j); V <- block_vcov(M[m], z, it$cause, b)$V * se_scale^2; cbind(id, data.table(model = m, from = bb[j], year = yr, P = as.vector(UP %*% M[[m]]$coef[M[[m]]$block == b]), se = sqrt(pmax(0, rowSums((UP %*% V) * UP))), trend = M[[m]]$coef[M[[m]]$block == "d"][j], deaths = sum(y[findInterval(d$age, bb) == j]))) })) })) }
  set.seed(5400 + it$chunk); phi <- max(1.0001, M$band_C$phi); sim <- rbindlist(lapply(c("band", "same_C"), function(truth) { mu <- M[[truth]]$data$fitted; t0 <- if (truth == "band") 0 else est(M$same_C)
    rbindlist(lapply(seq_len(it$nsim), function(s) { ys <- rpois(length(mu), mu * rgamma(length(mu), mu / (phi - 1), mu / (phi - 1))); ys[!is.finite(ys)] <- 0; rbindlist(lapply(c("same_C", "band_C"), function(m) { f <- fit1(ys, m, TRUE); cbind(id, data.table(truth, sim = s, model = m, true = t0, est = est(f), conv = f$converged)) })) })) }))
  list(part = part, fit = fit, curves = cu, sim = sim, rates = if (it$chunk == 1) cbind(id, data.table(age = d$age, year = d$year, deaths = y, pop = d$pop)))
}
if (mode == "ages") {
  inp <- inputs(); x <- unlist(lapply(if (nsim) 1:5 else 1, function(k) lapply(seq_len(nrow(items)), function(i) c(as.list(items[i]), list(z = inp[[items[i, paste(country, sex)]]], nsim = ceiling(nsim / 5), chunk = k)))), FALSE); t0 <- proc.time()[3]
  o <- run_par(x, fit_ages, c("block_vcov", "bands", "bands10", "six", "age_design", "dev_of", "con_at", "w_rise")); f <- function(n) rbindlist(lapply(o, `[[`, n)); out <- lapply(setNames(nm = c("curves", "rates", "sim")), f); if (!nsim) out$sim <- readRDS(age_file)$sim; saveRDS(out, age_file)
  part <- items[f("part"), on = .(country, sex, cause)]; fwrite(part, "output/tables/period_ages.csv"); fwrite(f("fit"), "output/tables/period_ages_fit.csv")
  ck <- out$sim[, .(sims = .N, true = true[1], mean = mean(est), sd = sd(est), rmse = sqrt(mean((est - true)^2)), p95 = quantile(est, .95), not_converged = sum(!conv)), by = .(country, sex, cause, truth, model)]; fwrite(ck, "output/tables/period_ages_check.csv")
  r2 <- function(x) round(100 * x, 2); say("contribution to the main rise, log points x 100"); print(part[, .(country, sex, cause, model, H_53 = r2(H_53), est = r2(est), lo = r2(est - 1.96 * se), hi = r2(est + 1.96 * se))], nrows = 200)
  say("fit"); print(f("fit")[, .(country, sex, cause, model, deaths, deviance = round(deviance), edf = round(edf, 1), phi = round(phi, 2), converged)], nrows = 200)
  say("simulated deaths"); print(ck[, .(country, sex, cause, truth, model, true = r2(true), mean = r2(mean), sd = r2(sd), p95 = r2(p95), not_converged)], nrows = 200); say(round((proc.time()[3] - t0) / 60, 1), "min"); quit("no")
}

# ---- tables ------------------------------------------------------------------------------------
mods <- readRDS(mod_file); stopifnot(vapply(mods, `[[`, 1L, "bad") == 0, names(mods) == rise[, paste(country, sex)]); gr <- fread("output/tables/grouping_map_sym.csv");
pa <- fread("output/tables/period_ages.csv")[, setdiff(names(fread("output/tables/period_ages.csv", nrows = 0)), c("w", "se_pop")), with = FALSE]; ps <- fread("output/tables/poperr_stretches.csv")[set == "others" & type == "rise"][rise, on = .(country, sex, from, to), .(country, sex, from, to, v = se_same^2 - i.swing_se^2)]
pa[, w := w_rise(mods[[paste(country, sex)]]$D, low, high)[[cause]], by = .(country, sex, cause)]; pa <- ps[pa, on = .(country, sex, from = low, to = high)]; stopifnot(!anyNA(pa$v), pa$v > 0); setnames(pa, c("from", "to"), c("low", "high")); pa[, se_pop := sqrt(se^2 + w^2 * v)][, v := NULL]; fwrite(pa, "output/tables/period_ages.csv"); say("interval of the contributions, wider by at most", pa[, round(100 * (max(se_pop / se) - 1), 1)], "%")
 lb <- gr[, setNames(label, cause)]; r1 <- function(x) round(100 * x, 1)
# contrasts of 9 years or cohorts at every centre. missing years: straight line between their neighbours
all_con <- function(xs) { full <- min(xs):max(xs); I <- sapply(xs, function(x) approx(xs, as.numeric(xs == x), full)$y); cc <- (min(xs) + n_grp + h):(max(xs) - n_grp - h); list(cc = cc, A = t(sapply(cc, function(c0) con_at(full, c0))) %*% I) }
# mean sd inside windows of n consecutive values, each without its own line
win_sd <- function(v, n) { Q <- diag(n) - { L <- cbind(1, seq_len(n)); L %*% solve(crossprod(L), t(L)) }; sqrt(mean(vapply(seq_len(length(v) - n + 1), function(i) mean((Q %*% v[i - 1 + seq_len(n)])^2), 1))) }
one <- function(m, r) {
  w <- w_rise(m$D, r$low, r$high); K <- length(w); cs <- colnames(m$bC); stopifnot(names(w) == cs); id <- data.table(country = m$country, sex = m$sex)
  side <- function(x, U, b, V) { q <- ncol(U); cu <- rbind(sapply(seq_len(K), function(k) w[k] * as.vector(U %*% b[, k]))); L <- kronecker(t(w), U); full <- min(x):max(x); a <- all_con(x)
    part <- a$A %*% cu; tot <- rowSums(part); La <- kronecker(t(w), a$A %*% U); se_t <- sqrt(pmax(0, rowSums((La %*% V) * La))); se_k <- sapply(seq_len(K), function(k) { i <- (k - 1) * q + seq_len(q); B <- a$A %*% U; w[k] * sqrt(pmax(0, rowSums((B %*% V[i, i]) * B))) })
    fi <- function(v) approx(x, v, full)$y; ny <- diff(range(m$yr)) + 1
    nh <- cs != "hiv"; tot_nh <- rowSums(part[, nh]); wn <- w * nh; L <- kronecker(t(wn), U); Ln <- kronecker(t(wn), a$A %*% U); se_n <- sqrt(pmax(0, rowSums((Ln %*% V) * Ln)))
    list(curve = rbind(data.table(cause = "with_hiv", x = x, est = rowSums(cu), se = NA_real_), data.table(cause = "total", x = x, est = rowSums(cu[, nh]), se = sqrt(pmax(0, rowSums((L %*% V) * L)))), data.table(cause = rep(cs, each = length(x)), x = rep(x, K), est = as.vector(cu), se = NA_real_)),
         size = data.table(cause = c("with_hiv", "total", cs), rms = sqrt(c(mean(tot^2), mean(tot_nh^2), colMeans(part^2))), noise = sqrt(c(mean(se_t^2), mean(se_n^2), colMeans(se_k^2))), size_sd = c(win_sd(fi(rowSums(cu)), ny), win_sd(fi(rowSums(cu[, nh])), ny), apply(cu, 2, function(v) win_sd(fi(v), ny))), centres = length(a$cc))) }
  P <- side(m$yr, m$UP, m$bP, m$VP); C <- side(m$xs, m$UC, m$bC, m$VC); back <- sum((con_at(m$xs, r$high) - con_at(m$xs, r$low)) * C$curve[cause == "with_hiv", est]); stopifnot(abs(back - r$swing) < 1e-4)
  list(curve = cbind(id, rbind(cbind(dim = "period", P$curve), cbind(dim = "cohort", C$curve))), size = cbind(id, merge(P$size, C$size, by = "cause", suffixes = c("_period", "_cohort"))))
}
o <- lapply(seq_along(mods), function(i) one(mods[[i]], rise[i])); cur <- rbindlist(lapply(o, `[[`, "curve")); siz <- rbindlist(lapply(o, `[[`, "size")); fwrite(cur, "output/tables/period_curves.csv"); fwrite(siz, "output/tables/period_size.csv")
say("size of the bends of all causes but HIV/AIDS together, log points x 100"); print(siz[cause == "total", .(country, sex, period = r1(rms_period), noise_p = r1(noise_period), cohort = r1(rms_cohort), noise_c = r1(noise_cohort), ratio = round(rms_cohort / rms_period, 2), sd_period = r1(size_sd_period), sd_cohort = r1(size_sd_cohort))])
say("largest period and cohort bends by cause"); print(siz[!cause %in% c("total", "with_hiv", "hiv"), { a <- order(-rms_period)[1:4]; b <- order(-rms_cohort)[1:4]; .(period = paste(lb[cause[a]], r1(rms_period[a]), collapse = ", "), cohort = paste(lb[cause[b]], r1(rms_cohort[b]), collapse = ", ")) }, by = .(country, sex)], nrows = 50)
say("mean over populations, by cause"); print(siz[!cause %in% c("total", "with_hiv"), .(period = round(100 * mean(rms_period), 2), cohort = round(100 * mean(rms_cohort), 2), more_cohort = sum(rms_cohort > rms_period)), by = cause][order(-pmax(period, cohort))][1:16])

# ---- figures -----------------------------------------------------------------------------------
nm <- c(usa = "USA", canada = "Canada", australia = "Australia", uk = "UK", france = "France", belgium = "Belgium", netherlands = "Netherlands", italy = "Italy", spain = "Spain", hungary = "Hungary", japan = "Japan"); ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = .25), strip.text = element_text(face = "bold", hjust = 0, size = 7.4, colour = ink), axis.text = element_text(colour = ink2, size = 6.4), axis.title = element_text(colour = ink2, size = 7.2), legend.text = element_text(size = 7.2, colour = ink), legend.position = "top", legend.justification = "left", plot.title = element_text(size = 8.4, face = "bold", colour = ink), plot.margin = margin(2, 5, 2, 2))
# A. the same weights and the same scale on both sides. totals in the second figure: they would flatten the causes
pal <- c(lung_cancer = "#d9480f", ihd = "#2a78d6", liver = "#4a3aa7", suicide = "#1baf7a", overdose = "#eda100", hiv = "#a3195b"); lim <- 7
q <- cur[!cause %in% c("with_hiv", "total") & !(cause == "hiv" & dim == "period") & (dim == "period" | x %between% c(1925, 1975))][, `:=`(ctry = factor(nm[country], nm), est = 100 * est)]
side <- function(sx, dm, ttl) { d <- q[sex == sx & dim == dm]; no <- data.table(ctry = factor(nm[setdiff(names(nm), d$country)], nm), x = mean(range(d$x)))
  p <- ggplot(d, aes(x, est)) + geom_hline(yintercept = 0, linewidth = .25, colour = ink2) + geom_line(data = d[!cause %in% names(pal)], aes(group = cause), colour = "#c4c4c4", linewidth = .2) + geom_line(data = d[cause %in% names(pal)], aes(colour = factor(cause, names(pal))), linewidth = .55, show.legend = TRUE) +
    facet_wrap(~ctry, ncol = 1, drop = FALSE) + scale_colour_manual(values = pal, limits = names(pal), labels = c("Lung cancer", "Ischaemic heart disease", "Liver cirrhosis", "Suicide", "Drug overdose", "HIV/AIDS (cohorts only)"), name = NULL) + guides(colour = guide_legend(nrow = 1)) +
    scale_x_continuous(breaks = if (dm == "period") c(1980, 2000, 2019) else c(1930, 1950, 1970)) + scale_y_continuous(breaks = c(-5, 0, 5)) + coord_cartesian(ylim = c(-lim, lim)) + labs(title = ttl, x = if (dm == "period") "Year" else "Birth cohort", y = if (sx == "m" && dm == "period") "Weighted effect without its straight line (log points x 100). Grey: the other causes") + th
  if (nrow(no)) p <- p + geom_text(data = no, aes(x, 3.5), label = "no main rise", size = 2.1, colour = ink2); p }
out_of <- q[abs(est) > lim, .(points = .N, largest = round(est[which.max(abs(est))], 1)), by = .(country, sex, dim, cause)]; say("outside the axis:", nrow(out_of)); if (nrow(out_of)) print(out_of)
p <- wrap_plots(side("m", "period", "Men, by year"), side("m", "cohort", "Men, by cohort"), side("f", "period", "Women, by year"), side("f", "cohort", "Women, by cohort"), nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0))
ggsave("figures/period_cohort_causes.png", p, width = 19, height = 25, units = "cm", dpi = 300, bg = "white")
# size of the bends: all causes but HIV/AIDS by population, and each cause averaged over populations
two <- c(rms_period = "#2a78d6", rms_cohort = "#eb6834"); bell <- function(d, ttl, xl) { d[, lab := reorder(lab, rms_cohort)]; m <- melt(d, id.vars = "lab", measure.vars = names(two)); ggplot(m, aes(100 * value, lab)) + geom_segment(data = d, aes(x = 100 * rms_period, xend = 100 * rms_cohort, y = lab, yend = lab), inherit.aes = FALSE, colour = "#c4c4c4", linewidth = .6) + geom_point(aes(colour = variable), size = 1.9) + scale_colour_manual(values = two, labels = c("Period", "Cohort"), name = NULL) + scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .05))) + labs(title = ttl, x = xl, y = NULL) + th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink)) }
b <- siz[!cause %in% c("total", "with_hiv", "hiv"), .(rms_period = mean(rms_period), rms_cohort = mean(rms_cohort)), by = cause][order(-pmax(rms_period, rms_cohort))][1:15][, lab := lb[cause]]
p <- wrap_plots(bell(siz[cause == "total"][, lab := paste0(nm[country], ", ", c(m = "men", f = "women")[sex])], "All causes but HIV/AIDS", "Typical bend (log points x 100)"), bell(b, "By cause, mean of 21 populations", "Typical bend (log points x 100)"), nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "top", legend.justification = "left")
ggsave("figures/period_size.png", p, width = 19, height = 10.5, units = "cm", dpi = 300, bg = "white")

# B. rates by year and by cohort, and the period curves of the ages once the cohorts are taken out
a <- readRDS(age_file); ages <- setNames(c("#86b6ef", "#5598e7", "#2a78d6", "#184f95", "#0d366b"), c("20\u201329", "30\u201339", "40\u201349", "50\u201359", "60\u201369")); lab_age <- function(from) factor(names(ages)[match(from, bands10)], names(ages)); pop <- function(d, k) factor(paste0(nm[d$country], ", ", c(m = "men", f = "women")[d$sex]), items[cause == k, paste0(nm[country], ", ", c(m = "men", f = "women")[sex])])
fig_age <- function(k, y1, file) {
  r <- a$rates[cause == k & age < 70 & year >= y1][, from := age %/% 10 * 10][, .(deaths = sum(deaths), pop = sum(pop), n = .N), by = .(country, sex, from, year)][n == 2][order(year)]      # both 5-year groups: young cohorts are cut in 49
  r[, `:=`(D = frollsum(deaths, 3, align = "center"), N = frollsum(pop, 3, align = "center")), by = .(country, sex, from)]; r <- r[!is.na(D) & D >= 15][, seg := cumsum(c(1, diff(year)) > 1.5), by = .(country, sex, from)]; r <- r[r[, .N, by = .(country, sex, from, seg)][N > 2], on = .(country, sex, from, seg)]; r[, `:=`(rate = 1e5 * D / N, cohort = year - from - 5, age = lab_age(from))]; r[, pop := pop(r, k)]
  u <- a$curves[cause == k & model == "band10_C"][r[, .(country, sex, from, year, seg)], on = .(country, sex, from, year)][, v := P + trend * (year - 1999)][, v := if (any(year == 1995)) v - v[year == 1995] else NA, by = .(country, sex, from)]; u <- u[!is.na(v)]; u[, age := lab_age(from)]; u[, pop := pop(u, k)]
  col <- scale_colour_manual(values = ages, drop = FALSE, name = "Age"); f <- facet_wrap(~pop, ncol = 1, scales = "free_y"); ly <- scale_y_log10(labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE, scientific = FALSE))
  g <- function(d, m, ttl, x, y) ggplot(d, m) + geom_line(aes(group = interaction(age, seg)), linewidth = .55) + col + f + ly + th + labs(title = ttl, x = x, y = y)
  p <- wrap_plots(g(r, aes(year, rate, colour = age), "Observed rate by year", "Year", "Deaths per 100,000 (log scale)"), g(r, aes(cohort, rate, colour = age), "The same rate by birth cohort", "Birth cohort", NULL), g(u, aes(year, exp(v), colour = age), "Period curve of each age, cohorts out", "Year", "Relative to 1995 (log scale)"), nrow = 1) + plot_layout(guides = "collect") & theme(legend.position = "top", legend.justification = "left")
  ggsave(file, p, width = 19, height = 2.2 + 3 * length(unique(r$pop)), units = "cm", dpi = 300, bg = "white")
}
fig_age("hiv", 1987, "figures/period_ages_hiv.png"); fig_age("overdose", 1979, "figures/period_ages_overdose.png"); say("tables and figures written")

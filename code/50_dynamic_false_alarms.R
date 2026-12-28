# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 50. How often does the selection of cohorts (49) find a penalty that is not there?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# simulated deaths WITHOUT a cohort effect, all populations of 49, same causes and
# cells. each data set goes through the whole procedure of 49 (dynamic_functions.R):
# smoothing by REML, HIV/AIDS with its interaction, joint errors, scan, simultaneous
# band, runs above zero. any penalised cohort it selects is false
# worlds   additive   our own models by cause with the cohort curves taken out. tests
#                     noise and search, not the model. causes under 400 deaths: a model
#                     without cohorts is fitted instead. their cohort curves reach far beyond
#                     the data (Hungarian women: 36 HIV/AIDS deaths became 61762)
#          fitted     NOT a world without effects: our models as fitted, cohorts included. are
#                     the band and the selected cohorts right when there is an effect? added
#                     after the first run, where the standard errors came out too small in additive
#          leecarter  each cause a(age) + b(age) k(year): risks change at their own speed
#                     at each age. improve, inter, shares: all-cause rates with a trend by
#                     age, with an age x year surface, or age + year; logit shares of the
#                     causes. as 35e, fitted to the real deaths, which may contain part of
#                     a real cohort effect
# noise    errors shared by causes, years and ages, estimated on the fits of 49
# sim 0    the expected deaths, without noise: what the world alone produces (not for
#          additive, where it is zero by construction and REML does not settle)
# speed    the corrections of the error model for what the fit absorbs (comp_setup) come from
#          data set 1 of the same population and world, in the others. against the exact ones,
#          3 trials: H the same, standard errors within 3 %, no selection changed
# compare  real    the largest post-war penalty of 49 against the largest false one of
#                  the same population
# RULES, written before the first run (2026-12-28)
#   false alarm   a selected group centred after 1940 (the post-war penalties of 49), complete
#                 or not. early ones are counted apart
#   calibrated    additive world: about 5 % of data sets with a false group (penalty or
#                 advantage, any centre), the level of the band
#   widened       (after the first run) the bands were too narrow, so 49 now multiplies the
#                 standard errors by se_scale; the same is done here when the tables are made.
#                 the stored parts keep the original ones
#   firm          a real penalty above the 95 % quantile of the largest false H of its own
#                 population in EVERY world; otherwise tentative. the same for strict H
# run      Rscript code/50_dynamic_false_alarms.R back [workers]              (after 49)
#          Rscript code/50_dynamic_false_alarms.R sim [workers] [sets] [worlds]    (resumes)
#          Rscript code/50_dynamic_false_alarms.R tables
# output   data_inter/dynamic_null/ (backgrounds and parts, not in git)
#          output/tables/dynamic_false_{rates,sets,firm,bands,recovery}.csv, figures/dynamic_false_alarms.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "method", "dynamic")) source(paste0("code/", f, "_functions.R")); options(width = 200)
args <- commandArgs(TRUE); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 6L; stopifnot(mode %in% c("back", "sim", "tables")); dir0 <- "data_inter/dynamic_null"; dir.create(dir0, FALSE)
worlds <- c("additive", "leecarter", "improve", "inter", "shares", "fitted"); pops <- CJ(country = who_index_ctrys, sex = c("m", "f"), sorted = FALSE); bfile <- function(ct, sx) file.path(dir0, paste0("back_", ct, "_", sx, ".rds"))
cluster <- function(ex) { cl <- parallel::makeCluster(nw); parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "method", "dynamic")) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL }); parallel::clusterExport(cl, ex, envir = globalenv()); cl }

if (mode == "back") {
  icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; inp <- list()
  for (g in c("_mech", "")) { F <- readRDS(paste0("data_inter/fits_who", g, ".rds")); for (i in which((pops$country == "colombia") == (g == ""))) { ct <- pops$country[i]; sx <- pops$sex[i]; z <- dyn_input(F, ct, sx, icd10[country == ct, y0]); f <- F[[paste(ct, sx, "lung_cancer", sep = "|")]]
    inp[[paste(ct, sx)]] <- list(z = z, d = f$data[, .(age, year, pop)], grid = f$spec$cohort_grid, Y = sapply(colnames(z$Y), function(k) F[[paste(ct, sx, k, sep = "|")]]$data$deaths)) } }
  rm(F); invisible(gc())
  one_back <- function(p) {
    z <- p$z; cs <- colnames(z$Y); keep <- (p$d$year - p$d$age) %in% z$grid; stopifnot(p$Y[keep, ] == z$Y); ds <- index_design(z$d, z$grid, z$y0); dh <- dyn_window(ds, z$d, hiv_end)
    M <- lapply(setNames(nm = cs), function(k) { D <- if (k == "hiv") dh else ds; r <- reml_fit(z$Y[, k], z$d$pop, D); index_fit(z$Y[, k], z$d, D, r$sp, r$b) }); names(M) <- paste(z$ct, z$sx, cs, sep = "|"); W <- joint_cohort_vcov(M, z$ct, z$sx, cs)$W; ya <- rowSums(p$Y); S <- share_model(p$Y, p$d, p$grid)
    B <- list(additive = sapply(M, function(f) f$data$fitted * exp(-as.vector(ds$X$C %*% f$coef[f$block == "C"]))), leecarter = sapply(cs, function(k) lee_carter(p$Y[, k], p$d$pop, p$d$age, p$d$year)$mu)[keep, ])
    no_c <- function(D) { D$X$C <- NULL; D$pen$C <- NULL; D$Xm <- unname(do.call(cbind, D$X)); D$blk <- rep(names(D$X), vapply(D$X, ncol, 1)); D }
    for (j in which(colSums(z$Y) < 400)) { D <- no_c(if (cs[j] == "hiv") dh else ds); r <- reml_fit(z$Y[, j], z$d$pop, D); B$additive[, j] <- index_fit(z$Y[, j], z$d, D, r$sp, r$b, light = TRUE)$data$fitted }
    B$fitted <- sapply(M, function(f) f$data$fitted)
    for (w in c("improve", "inter", "shares")) B[[w]] <- (total_model(ya, p$d, w) * S)[keep, ]
    B <- lapply(B, function(b) { colnames(b) <- cs; stopifnot(is.finite(b), b >= 0, abs(sum(b) / sum(z$Y) - 1) < .1); b }); saveRDS(list(z = z, W = W, B = B), bfile(z$ct, z$sx)); data.table(country = z$ct, sex = z$sx, world = names(B), deaths = vapply(B, sum, 1) / sum(z$Y))
  }
  t0 <- Sys.time(); cl <- cluster(c("bfile", "dir0")); o <- rbindlist(parallel::clusterApplyLB(cl, inp, one_back)); parallel::stopCluster(cl); print(dcast(o, country + sex ~ world, value.var = "deaths")); say("backgrounds saved, minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)); quit("no")
}

# one data set through the procedure of 49. sim 0: without noise
one_set <- function(ct, sx, w, i) {
  part <- file.path(dir0, paste("set", ct, sx, w, i, sep = "_")); part <- paste0(part, ".rds"); if (file.exists(part)) return(NULL); t0 <- proc.time()[3]; p <- readRDS(bfile(ct, sx)); z <- p$z; B <- p$B[[w]]
  if (i > 0) { set.seed(50000 + 1000 * match(w, worlds) + 20 * match(paste(ct, sx), paste(pops$country, pops$sex)) + 7919 * i); E <- draw_errors(p$W, z$d$year, z$d$age, 1)[, , 1]; Y <- pmax(round(B + sqrt(B) * E), 0) } else Y <- B
  colnames(Y) <- colnames(B); z$Y <- Y[, colSums(Y) > 0]; id <- data.table(country = ct, sex = sx, world = w, sim = i)
  sf <- file.path(dir0, paste0("sol_", ct, "_", sx, "_", w, ".rds")); if (i == 1) z$keep_sol <- TRUE else if (file.exists(sf)) { q <- readRDS(sf); if (identical(q$cs, colnames(z$Y))) z$sol <- q$sol }
  setTimeLimit(elapsed = 400, transient = TRUE); m <- tryCatch(dyn_fit(z), error = function(e) conditionMessage(e)); setTimeLimit(); if (is.character(m)) { o <- list(id = cbind(id, ok = FALSE, note = m)); saveRDS(o, part); return(NULL) }; if (i == 1) saveRDS(list(cs = colnames(z$Y), sol = m$sol), sf)
  s <- dyn_scan(m); allc <- function(c0) { g <- index_groups(c0, n_grp); a <- as.vector(index_contrast(m$xs, g$lo, g$mid, g$hi) %*% m$UC); c(sum(a * m$all$b), sqrt(sum(a * (m$all$V %*% a)))) }
  r <- if (nrow(s$r)) rbindlist(lapply(seq_len(nrow(s$r)), function(q) { j <- which(s$cc >= s$r$from[q] & s$cc <= s$r$to[q]); k <- j[which.max(s$H[j])]; e <- s$e[[k]]; a <- allc(s$cc[k]); data.table(id, peak = s$cc[k], H = s$H[k], H_se = s$s[k], crit = s$crit, strict = e$total[["strict"]], strict_se = e$se[2], allcause = a[1], allcause_se = a[2], complete = !s$cc[k] %in% range(s$cc), top = names(e$w)[which.max(e$part["H", ])]) }))
  saveRDS(list(id = cbind(id, ok = TRUE, bad = m$bad + !m$all$conv, secs = proc.time()[3] - t0), runs = r, scan = cbind(id, s$sc[, .(centre, H, H_se, crit, strict, state)])), part); NULL
}
if (mode == "sim") {
  n <- if (length(args) > 2) as.integer(args[3]) else 10L; ws <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else worlds; only <- if (length(args) > 4) strsplit(args[5], ",")[[1]] else pops[, paste(country, sex)]
  jobs <- CJ(sim = 0:n, world = ws, k = seq_len(nrow(pops)), sorted = FALSE)[, `:=`(country = pops$country[k], sex = pops$sex[k])][paste(country, sex) %in% only]; jobs <- jobs[!(sim == 0 & world %in% c("additive", "fitted"))]; jobs <- jobs[!file.exists(file.path(dir0, paste0(paste("set", country, sex, world, sim, sep = "_"), ".rds")))]
  t0 <- Sys.time(); say("data sets to run:", nrow(jobs)); if (nrow(jobs)) { cl <- cluster(c("bfile", "dir0", "worlds", "pops", "one_set")); for (first in c(TRUE, FALSE)) { j <- jobs[(sim == 1) == first]; if (nrow(j)) parallel::clusterMap(cl, function(...) one_set(...), j$country, j$sex, j$world, j$sim, .scheduling = "dynamic"); say("data set 1 only:", first, "| minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)) }; parallel::stopCluster(cl) }; say("done, minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)); quit("no")
}

# ---- tables: rates, sizes, and which real penalties stand out ---------------------------------
f <- list.files(dir0, "^set_", full.names = TRUE); L <- lapply(f, readRDS); id <- rbindlist(lapply(L, `[[`, "id"), fill = TRUE); runs <- rbindlist(lapply(L, `[[`, "runs")); scan <- rbindlist(lapply(L, `[[`, "scan")); wl <- c(additive = "Our own model", shares = "Total: age + period", improve = "Total: a trend for each age", inter = "Total: age x period surface", leecarter = "Lee-Carter by cause")
say("data sets:", nrow(id), "| stopped:", id[ok == FALSE, .N], "| with a fit not converged:", id[bad > 0, .N]); if (id[ok == FALSE, .N]) print(id[ok == FALSE, .N, by = .(country, sex, world, note)]); print(id[, .N, by = .(world, noise = sim > 0)]); id <- id[ok == TRUE]
# are the bands right? truth: H of 49 (fitted), 0 (additive).
tr <- fread("output/tables/dynamic_scan.csv")[, .(country, sex, centre, truth = H)]; cv <- tr[scan[world %in% c("additive", "fitted") & sim > 0], on = .(country, sex, centre)]; cv[world == "additive", truth := 0]; cv[, z := (H - truth) / H_se]; stopifnot(!anyNA(cv$z))
band <- cv[, .(sets = uniqueN(paste(country, sex, sim)), ratio = sqrt(mean(z^2)), bias = mean(z), cover95 = mean(abs(z) < 1.96)), by = world]; bm <- cv[, .(m = max(abs(z) / crit)), by = .(world, country, sex, sim)]; band <- bm[, .(band_covers_all = mean(m < 1), widened_covers_all = mean(m < se_scale), needed = quantile(m, .95)), by = world][band, on = "world"]; say("bands against the truth"); print(band, digits = 3)
# from here on the selection as in 49, with the widened standard errors
scan[, H_se := se_scale * H_se][, state := fcase(H - crit * H_se > 0, "penalised", H + crit * H_se < 0, "advantaged", default = "neither")]; setorder(scan, world, country, sex, sim, centre)
runs <- scan[, run := rleid(state), by = .(world, country, sex, sim)][state == "penalised", .SD[which.max(H), .(peak = centre, H, strict)], by = .(world, country, sex, sim, run)]
dsel <- fread("output/tables/dynamic_selected.csv")[peak > 1940]; fr <- runs[world == "fitted" & peak > 1940][order(-H)][, .SD[1], by = .(country, sex, sim)]; fr <- fr[dsel[, .(country, sex, real = peak, real_H = H)], on = .(country, sex), nomatch = NULL]
nf <- nrow(id[world == "fitted"][dsel[, .(country, sex)], on = .(country, sex), nomatch = NULL]); back <- fr[, .(sets = nf, found = .N / nf, same_peak = mean(peak == real), within2 = mean(abs(peak - real) <= 2), H_bias = 100 * mean(H - real_H), H_rmse = 100 * sqrt(mean((H - real_H)^2)))]; say("penalties of 49 found again in simulated deaths that contain them"); print(back, digits = 3)
fwrite(band, "output/tables/dynamic_false_bands.csv"); fwrite(back, "output/tables/dynamic_false_recovery.csv")
id <- id[world != "fitted"]; runs <- runs[world != "fitted"]; scan <- scan[world != "fitted"]
post <- runs[peak > 1940]; mx <- post[, .(H = max(H), strict = strict[which.max(H)], n = .N), by = .(country, sex, world, sim)]
sets <- mx[id[, .(country, sex, world, sim)], on = .(country, sex, world, sim)]; sets[is.na(H), `:=`(H = 0, strict = 0, n = 0L)]
st <- scan[, .(any = any(state != "neither"), pen = any(state == "penalised")), by = .(country, sex, world, sim)]; sets <- st[sets, on = .(country, sex, world, sim)]; stopifnot(nrow(sets) == nrow(id))
wil <- function(x, n) { p <- x / n; z <- 1.96; m <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); list(m - h, m + h) }
rates <- sets[sim > 0, .(sets = .N, any_group = mean(any), post_war = mean(H > 0), mean_H = 100 * mean(H[H > 0]), q95_H = 100 * quantile(H, .95), max_H = 100 * max(H)), by = world][match(names(wl), world)]; rates[, c("lo", "hi") := wil(post_war * sets, sets)]; say("false penalties by world"); print(rates, digits = 3)
say("without noise: H of the largest false post-war penalty"); print(dcast(sets[sim == 0], country + sex ~ world, value.var = "H", fun.aggregate = function(v) round(100 * v[1], 1))); say("share of noisy data sets with a false post-war penalty"); print(dcast(sets[sim > 0], country + sex ~ world, value.var = "H", fun.aggregate = function(v) round(mean(v > 0), 2)))
sel <- fread("output/tables/dynamic_selected.csv")[peak > 1940]; q <- sets[sim > 0, .(q = quantile(H, .95), qs = quantile(strict, .95), mean = mean(H)), by = .(country, sex, world)]
firm <- merge(sel[, .(country, sex, first, last, H, strict)], q[, .(false_H = max(q), world_H = world[which.max(q)], false_strict = max(qs), false_mean = max(mean)), by = .(country, sex)], by = c("country", "sex"))[order(-H)]; firm[, `:=`(firm = H > false_H, firm_strict = strict > false_strict)]; firm <- merge(firm, dcast(q, country + sex ~ paste0("q95_", world), value.var = "q"), by = c("country", "sex"), sort = FALSE)
say("real penalties against the 95% quantile of false ones, worst world"); print(firm[, lapply(.SD, function(v) if (is.double(v)) round(100 * v, 1) else v)]); say("firm:", firm[, sum(firm)], "of", nrow(firm))
fwrite(rates, "output/tables/dynamic_false_rates.csv"); fwrite(sets, "output/tables/dynamic_false_sets.csv"); fwrite(firm, "output/tables/dynamic_false_firm.csv")
nm <- c(uk = "UK", usa = "US", netherlands = "Dutch", spain = "Spanish", france = "French", belgium = "Belgian", italy = "Italian", canada = "Canadian", australia = "Australian", hungary = "Hungarian", japan = "Japanese")
g <- sets[sim > 0][sel[, .(country, sex, real = H)], on = .(country, sex)][, `:=`(row = reorder(paste(nm[country], ifelse(sex == "m", "men", "women")), real), wd = factor(wl[world], wl))]
p <- ggplot(g, aes(100 * H, row)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .4) + geom_point(position = position_jitter(height = .22, width = 0, seed = 1), size = .9, alpha = .45, colour = "#777777") + geom_point(aes(100 * real), size = 2.2, colour = "#d0453e", data = unique(g[, .(row, real, wd)])) + facet_wrap(~wd, nrow = 1) +
  labs(x = "H of the penalty (log points x 100). Red: real deaths. Grey: largest false penalty in each simulated data set (0: none)", y = NULL) + theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", hjust = 0), axis.text.y = element_text(colour = "#191919"), panel.spacing.x = unit(12, "pt"))
ggsave("figures/dynamic_false_alarms.png", p, width = 11, height = 5.2, dpi = 170, bg = "white"); say("tables and figure written")

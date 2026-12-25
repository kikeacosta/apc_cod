# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35e. Do the scores of 35c-35d hold when the deaths do not come from our models?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# in 35c the deaths start from additive APC models by cause, the family of H, G
# and the joint models. two tests that do not, and one question
#
# spike   REAL DEATHS. the observed deaths of the 24 populations, no model under
#         them. a known effect is planted: deaths of a cell and cause are added
#         (Poisson) or taken out (binomial). each method is run on the deaths
#         before and after, and its CHANGE is compared with what was planted
#         effects: shared, lung, mixed, ages, buildup, sharp (as 35c)
#         weights w after planting, in both runs. true change: truth_of() with the
#         observed deaths as base. for G and the total models the total is exact.
#         their split, and fixed-age G, depend a little on the unknown cohort
#         effects already there; this is left out
#         no false alarms here: the effects already in real deaths are not known
#         no mixed_trend either, the situation that favours H by construction
# worlds  RIVAL BACKGROUNDS, fitted to the real deaths of the 6 populations of
#         35c, each WITHOUT a cohort term:
#           leecarter  each cause: a(age) + b(age) k(year), Lee-Carter. used by none
#                      of the methods
#           inter      all-cause rates: age + year + an age x year surface with
#                      zero mean along every cohort (no cohort effect for APC-I)
#           improve    all-cause rates: age, a trend per age, year (improvement
#                      rates are age + year, as in Villegas et al.)
#           shares     all-cause rates: age + year (no cohort effect for the
#                      all-cause APC model)
#         in the last three the total is split by a logit model of cause shares,
#         age + trend + smooth year (no cohort effect for CoDA)
#         situations: none, shared, lung, mixed, buildup. noise as 35c. 10 data sets
#         additive = the same five situations of 35c, not run again
# fit     which background is closer to the real deaths? deviance of the additive
#         models by cause against the all-cause APC model with CoDA shares, same
#         design and smoothing, 24 populations
#
# RULES, written before the first run (2026-12-24)
# truth   the effect planted, nothing else: 0 where nothing is planted. so what a
#         method reads into a background without a cohort term is its error
# score   as 35c: size, false, split, 0 to 100, by population and situation, own
#         target; overall = mean of the parts that exist (spike: size and split)
# home    additive: H, G, fixed_age, joint, joint_ap, age_cohort. inter: apci.
#         improve: improvement. shares: allcause, apci. CoDA: inter, improve, shares
#         (split). leecarter: nobody
#         away score = mean over the backgrounds that are not home
# main    1 spike; 2 leecarter; 3 away scores. a method is called robust if it beats
#         "always zero" in the spike test and in leecarter
# also    all judged by the truth of H, and all by that of G
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); options(width = 230)
args <- commandArgs(TRUE); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 2L; stopifnot(mode %in% c("spike", "worlds", "fit", "home"))
nsim <- 10L; parts <- if (length(args) > 2) args[3] else tempfile("parts"); dir.create(parts, FALSE, TRUE); few <- length(args) > 3                                # 4th argument: trial with a few jobs, not saved
cs <- setdiff(who_causes, "covid"); icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
pops6 <- data.table(country = c("usa", "usa", "spain", "spain", "hungary", "netherlands"), sex = c("m", "f", "m", "f", "m", "f")); pops24 <- CJ(country = who_index_ctrys, sex = c("m", "f"), sorted = FALSE)
effects <- c("shared", "lung", "mixed", "ages", "buildup", "sharp"); worlds <- c("leecarter", "inter", "improve", "shares"); situations <- c("none", "shared", "lung", "mixed", "buildup")
load_functions <- function() for (f in c("joint", "index", "method")) source(paste0("code/", f, "_functions.R"))
gather <- function(out) lapply(setNames(nm = names(out[[1]])), function(n) rbindlist(lapply(out, `[[`, n)))

# ---- jobs ---------------------------------------------------------------------------------------
tidy <- function(id, m) { pt <- cbind(m$part, m$share); list(total = cbind(id, method = names(m$total), est = m$total, conv = m$conv), causes = cbind(id, method = rep(colnames(pt), each = length(cs)), cause = cs, w = m$w, part = as.vector(pt))) }
world_job <- function(ct, job) {
  part <- file.path(parts, paste0(ct, "_", job, ".rds")); if (file.exists(part)) return(readRDS(part)); v <- strsplit(job, "_")[[1]]; sx <- v[1]; load_functions(); f0 <- fits[[paste(ct, sx, "all", sep = "|")]]
  set.seed(3500 + match(paste(ct, job), paste(jobs$country, jobs$sex))); p <- with_effect(background(ct, sx, v[2]), v[3]); id <- data.table(world = v[2], pop = paste(ct, sx, sep = "_"), scen = v[3]); E <- draw_errors(joint_cohort_vcov(fits, ct, sx, cs)$W, p$d$year, p$d$age, nsim); s <- NULL; m <- NULL; r <- list()
  for (i in seq_len(nsim)) { Y <- pmax(round(p$M + sqrt(p$M) * E[, , i]), 0); if (is.null(s)) s <- method_setup(Y, p$d, p$grid, p$y0, f0$bases$C, f0$spec$cohort_grid); m <- all_methods(Y, s, m, coda_tol = 2e-5); r[[i]] <- tidy(cbind(id, sim = i), m) }
  o <- c(list(truth = cbind(id, truth_of(p))), gather(r)); saveRDS(o, part); o
}
spike_job <- function(ct, sx) {
  part <- file.path(parts, paste0(ct, "_", sx, ".rds")); if (file.exists(part)) return(readRDS(part)); load_functions(); f0 <- fits[[paste(ct, sx, "all", sep = "|")]]; fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; grid <- fk[[1]]$spec$cohort_grid; y0 <- icd10[country == ct, y0]
  Y <- round(sapply(fk, function(f) f$data$deaths)); set.seed(3500 + match(paste(ct, sx), paste(pops24$country, pops24$sex))); run <- function(Y) all_methods(Y, method_setup(Y, d, grid, y0, f0$bases$C, f0$spec$cohort_grid), coda_tol = 2e-6); m0 <- run(Y)
  o <- lapply(effects, function(s) {
    p <- with_effect(list(d = d, co = d$year - d$age, grid = grid, base = Y + 1e-6), s); up <- p$Hc > 0; Y1 <- Y; Y1[up] <- Y[up] + rpois(sum(up), Y[up] * expm1(p$Hc[up])); Y1[!up] <- rbinom(sum(!up), Y[!up], exp(p$Hc[!up])); m <- run(Y1); w <- m$w; u <- function(v, w) ifelse(w > 0, v / w, 0)
    m$part <- m$part - m0$part; m$part[, "H"] <- w * (u(m$part[, "H"] + m0$part[, "H"], w) - u(m0$part[, "H"], m0$w)); m$share <- sapply(colnames(m$share), function(k) { e <- u(m$share[, k], w) - u(m0$share[, k], m0$w); w * (e - sum(w * e)) }); tot <- m$total - m0$total; tot[split_methods] <- colSums(m$part); m$total <- tot; m$conv <- m$conv && m0$conv
    id <- data.table(world = "spike", pop = paste(ct, sx, sep = "_"), scen = s); c(list(truth = cbind(id, truth_of(p))), tidy(cbind(id, sim = 1L), m))
  }); o <- gather(o); saveRDS(o, part); o
}
ex <- c("cs", "icd10", "nsim", "parts", "effects", "pops24", "load_functions", "gather", "tidy"); t0 <- Sys.time(); mins <- function() round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
done <- function(out, f) { force(out); say("minutes:", mins(), "| data sets:", nrow(unique(out$total[, .(world, pop, scen, sim)])), "| not converged:", nrow(unique(out$total[conv == FALSE, .(world, pop, scen, sim)]))); if (!few) saveRDS(out, f); out }
if (mode == "worlds") {
  jobs <- rbindlist(lapply(worlds, function(v) rbindlist(lapply(situations, function(s) pops6[, .(country, sex = paste(sex, v, s, sep = "_"))])))); if (few) { jobs <- jobs[country == "usa" & grepl("^m_.*_none$", sex)][1:2]; nsim <- 2L }
  out <- done(gather(par_pops(jobs, world_job, nw = nw, export = c(ex, "jobs"))), "data_inter/methods_worlds.rds")
}
if (mode == "spike") { u <- if (few) pops24[c(1, nrow(pops24) - 1)] else pops24; out <- done(gather(par_pops(u, spike_job, nw = nw, export = ex)), "data_inter/methods_spike.rds") }

# ---- home check: without noise or effect, the home method must see nothing ---------------
if (mode == "home") {
  one <- function(ct, job) { load_functions(); v <- strsplit(job, "_")[[1]]; p <- background(ct, v[1], v[2]); f0 <- fits[[paste(ct, v[1], "all", sep = "|")]]; s <- method_setup(p$base, p$d, p$grid, p$y0, f0$bases$C, f0$spec$cohort_grid); m <- all_methods(p$base, s, coda_tol = 1e-6); b <- p$co %in% 1946:1964
    data.table(pop = paste(ct, v[1], sep = "_"), world = v[2], home = switch(v[2], leecarter = "none", inter = "apci", improve = "improvement", shares = "allcause"), home_total = switch(v[2], leecarter = NA_real_, inter = m$total[["apci"]], improve = m$total[["improvement"]], shares = m$total[["allcause"]]) * 100, coda_split = 50 * sum(abs(m$share[, "coda"])),
               deaths = sum(p$base) / sum(p$Y), cause_mix = 50 * sum(abs(index_weights(p$base, b) - index_weights(p$Y, b))), dispersion = median(colSums((p$Y - p$base)^2 / p$base) / nrow(p$Y)), smallest = min(p$base)) }
  j <- rbindlist(lapply(worlds, function(v) pops6[if (few) 1 else 1:6, .(country, sex = paste(sex, v, sep = "_"))])); print(rbindlist(par_pops(j, one, nw = nw, export = ex))[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)]); say("minutes:", mins())
}

# ---- fit: additive by cause, or additive total with logit shares? -----------------------
if (mode == "fit") {
  one <- function(ct, sx) {
    load_functions(); fk <- fits[paste(ct, sx, cs, sep = "|")]; d <- fk[[1]]$data; grid <- fk[[1]]$spec$cohort_grid; Y <- sapply(fk, function(f) f$data$deaths); ya <- rowSums(Y); ds <- index_design(d, grid, icd10[country == ct, y0]); K <- length(cs)
    r <- lapply(seq_len(K), function(j) reml_fit(Y[, j], d$pop, ds)); F <- lapply(seq_len(K), function(j) index_fit(Y[, j], d, ds, r[[j]]$sp, r[[j]]$b)); M1 <- sapply(F, function(f) f$data$fitted); phi <- vapply(F, `[[`, 1, "phi"); ra <- reml_fit(ya, d$pop, ds); fa <- index_fit(ya, d, ds, ra$sp, ra$b)
    Fc <- F; dd <- copy(d); s <- 0; for (it in 1:300) { R <- sapply(Fc, function(f) f$data$fitted / f$data$pop); s1 <- R / rowSums(R); if (max(abs(s1 - s)) < 1e-6) break; s <- s1; dd[, pop := ya / rowSums(R)]; Fc <- lapply(seq_len(K), function(j) index_fit(Y[, j], dd, ds, r[[j]]$sp, Fc[[j]]$coef, light = TRUE)) }
    M2 <- fa$data$fitted * s1; dv <- function(M) colSums(2 * (ifelse(Y > 0, Y * log(pmax(Y, 1e-9) / M), 0) - Y + M)); tot <- function(M) sum(2 * (ya * log(ya / rowSums(M)) - ya + rowSums(M)))
    data.table(country = ct, sex = sx, by_cause = sum(dv(M1) / phi), total_shares = sum(dv(M2) / phi), total_by_cause = tot(M1) / fa$phi, total_total = tot(M2) / fa$phi, cells = length(Y), it = it)
  }
  f <- rbindlist(par_pops(if (few) pops24[c(1, 9)] else pops24, one, nw = nw, export = ex)); f[, closer := ifelse(by_cause < total_shares, "by cause", "total and shares")]; print(f[, lapply(.SD, function(z) if (is.numeric(z)) round(z) else z)]); say("minutes:", mins(), "| additive by cause fits better in", f[, sum(by_cause < total_shares)], "of", nrow(f)); if (!few) fwrite(f, "output/tables/methods_background_fit.csv")
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 52. H against the PCi model of Villegas, Bajekal & Haberman (2023)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# PCi      improvement rate (their eq. 5) = constant + period + cohort, no age term.
#          weighted least squares, weights D(t-1) + D(t). the contribution of a cause (eq. 8)
#          has the same design and weights, so causes add up to the all-cause coefficients
#          (Theorem 1). here no split of 30: that one is APCi, with an age term, and loses
#          the quadratic cohort trend. PCi keeps it, so it is compared with H itself
# scale    the cohort term of an improvement rate is minus the yearly change of a cohort
#          curve C in log mortality. C is known up to a line, which the contrast of H cancels
# versions
#   pci        cohort term = change of the cohort spline of H (as in 30), no penalty
#   pci_pen    the same + the penalty of H on C, one strength for all causes (REML on all
#              causes together). linear in the data, so the split stays exact
#   pci_hiv    pci_pen + the age x period terms before 2002 that 49 gives to HIV/AIDS. the
#              theorem asks for one design, so here every cause gets them
#   pci_free   one parameter per cohort, as published; cohorts with 5 cells or fewer get weight 0
#              (their note 4). with 5-year ages a 5-year cycle can move between period and
#              cohort: the shortest solution is taken. check only
#   all with the ICD-10 step of H as a jump in one year. their data: single ages, 1959-2019
# real     the selected cohorts of 49, and the peak of each method
# simulated   the SAME data sets as 50 and 51, drawn again from their seeds; H is read from there
#   effect   51: 8 situations x 21 populations x 5 sets, at the true cohorts
#   none     50: 5 worlds without a cohort effect x 24 populations x 10 sets, groups centred after 1940
#   exact    expected deaths, no noise: what the change in the cause mix alone does to PCi
# truth    of H: w x contrast of the planted curves. of the all-cause effect: contrast of
#          log(deaths with / without the effect), split as G (log-mean), trends in period.
#          H is judged by the first, PCi by BOTH: it aims at the second
# RULES, written before the first run (2026-12-29)
#   split    points given to the wrong cause = half the sum of |estimated - true|; as 51
#   total    |estimated - true|
#   false    root mean square of the contrast over the groups centred after 1940, truth 0
#   one method wins a situation if the mean paired difference, bootstrap over populations,
#   has a 95% interval without 0; otherwise it is a tie. PCi enters with pci_pen, and
#   each version is shown. the two rules of 51 that need no standard error (misplaced
#   <= 20%, first cause right >= 80%) are reported for both. the authors give no
#   standard errors, so coverage is not compared
# known bias in favour of H: in 'fitted', 'single', 'shared' and 'mixed' the deaths come
#   from the models of H, and the cohorts were selected with H
# run      Rscript code/52_pci_comparison.R check
#          Rscript code/52_pci_comparison.R sim [workers]
#          Rscript code/52_pci_comparison.R tables
#          env DYN_DIR: folder with H_models_min4.rds, dynamic_null/ and dynamic_split/ (49-51)
# output   data_inter/pci_sim.rds (not in git), output/tables/pci_{real,real_causes,effect,effect_exact,paired,false,exact}.csv (tables), pci_mix.csv (check)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); fs <- c("apc", "decomp", "refine", "joint", "index", "method", "dynamic"); for (f in fs) source(paste0("code/", f, "_functions.R")); options(width = 200)
# the same matrices come back in every data set of a population: keep their roots (same results, faster)
psd0 <- psd_root; memo <- new.env(); psd_root <- function(V) { k <- paste(nrow(V), sum(V), sum(V^2)); if (is.null(memo[[k]])) memo[[k]] <- psd0(V); memo[[k]] }
args <- commandArgs(TRUE); mode <- args[1]; stopifnot(mode %in% c("check", "sim", "tables")); dd <- Sys.getenv("DYN_DIR", "data_inter"); vers <- c("pci", "pci_pen", "pci_hiv", "pci_free")
sits <- c("fitted", "single", "shared", "mixed", "leecarter", "improve", "inter", "shares"); worlds <- c("additive", "leecarter", "improve", "inter", "shares", "fitted")
sel <- fread("output/tables/dynamic_selected.csv")[peak > 1940]; setorder(sel, country, sex); est <- fread("output/tables/dynamic_causes.csv")[sel[, .(country, sex, peak)], on = .(country, sex, peak)]
pops <- CJ(country = who_index_ctrys, sex = c("m", "f"), sorted = FALSE); back <- function(ct, sx) readRDS(file.path(dd, "dynamic_null", paste0("back_", ct, "_", sx, ".rds")))

# designs of one population: pairs of consecutive years of the same age
pci_setup <- function(z) {
  d <- z$d; ds <- index_design(d, z$grid, z$y0); j <- match(paste(d$age, d$year - 1), paste(d$age, d$year)); i <- which(!is.na(j)); j <- j[i]; co <- d$year[i] - d$age[i]; g <- z$grid
  A <- cbind(model.matrix(~ factor(d$year[i])), step_cols(d$age[i], d$year[i], z$y0) - step_cols(d$age[i], d$year[i] - 1, z$y0)); q <- qr(A); A <- A[, q$pivot[seq_len(q$rank)]]
  S <- dyn_window(ds, d, hiv_end)$X$S; dS <- -(S[i, ] - S[j, ]); q <- qr(cbind(A, dS)); AS <- cbind(A, dS)[, sort(q$pivot[seq_len(q$rank)])]
  n <- table(co); cf <- as.integer(names(n)[n > 5]); Z <- outer(co, cf, `==`) * 1
  list(d = d, i = i, j = j, co = co, grid = g, UC = ds$UC, pen = ds$pen$C, A = A, AS = AS, dB = -(ds$UC[match(co, g), ] - ds$UC[match(co - 1, g), ]), cf = cf, Z = Z, e = (d$pop[i] - d$pop[j]) / (d$pop[i] + d$pop[j]))
}
# cohort curves C in log mortality, cohorts x causes, by version
pci_curves <- function(Y, s, v = vers) {
  D <- rowSums(Y); i <- s$i; j <- s$j; w <- D[i] + D[j]; Yi <- Y[i, , drop = FALSE]; Yj <- Y[j, , drop = FALSE]; im <- 2 * ((Yj - Yi) / w + (Yj + Yi) / w * s$e); all <- rowSums(im)
  spl <- function(A, pen) {
    X <- cbind(A, s$dB); k <- ncol(A) + seq_len(ncol(s$dB)); sp <- 0
    if (pen) { m <- mgcv::gam(y ~ -1 + A + B, data = list(y = all, A = A, B = s$dB), weights = w / mean(w), paraPen = list(B = list(s$pen)), method = "REML"); sp <- m$sp[[1]] * mean(w) }
    P <- matrix(0, ncol(X), ncol(X)); P[k, k] <- sp * s$pen; M <- crossprod(X, w * X) + P; r <- 1 / sqrt(diag(M)); b <- r * solve(r * t(r * M), r * crossprod(X, w * im)); s$UC %*% b[k, , drop = FALSE]
  }
  free <- function() {
    ok <- s$co %in% s$cf; X <- cbind(s$A, s$Z)[ok, ]; r <- sqrt(w[ok]); z <- svd(r * X); u <- z$d > 1e-8 * z$d[1]; b <- z$v[, u] %*% (crossprod(z$u[, u], r * im[ok, , drop = FALSE]) / z$d[u]); gam <- matrix(0, length(s$grid), ncol(Y)); gam[match(s$cf, s$grid), ] <- b[ncol(s$A) + seq_along(s$cf), ]
    C <- -apply(gam, 2, cumsum); C[!s$grid %in% c(min(s$cf) - 1, s$cf), ] <- NA; C
  }
  o <- lapply(setNames(nm = v), function(n) { C <- switch(n, pci = spl(s$A, FALSE), pci_pen = spl(s$A, TRUE), pci_hiv = spl(s$AS, TRUE), pci_free = free()); colnames(C) <- colnames(Y); C }); o
}
con_of <- function(grid, c0) { g <- index_groups(c0, n_grp); as.vector(index_contrast(grid, g$lo, g$mid, g$hi)) }
con_on <- function(a, C) { u <- a != 0; colSums(a[u] * C[u, , drop = FALSE]) }                       # cohorts outside the groups may be missing (pci_free)
centres <- function(grid) seq(min(grid) + n_grp + h, max(grid) - n_grp - h)

# ---- the data sets of 50 and 51, drawn again ----------------------------------------------------
draw_effect <- function(p, ct, sx, sit, i, m0) {                                                       # one_set() of 51
  z <- p$z; cs <- colnames(z$Y); co <- z$d$year - z$d$age; pk <- sel[country == ct & sex == sx, peak]; C <- m0$UC %*% m0$b; colnames(C) <- cs
  bump <- ifelse(abs(z$grid - pk) < 9, (1 + cos(pi * (z$grid - pk) / 9)) / 2, 0); o <- est[country == ct & sex == sx][order(-H), cause]
  if (sit %in% c("single", "shared", "mixed")) { C[] <- 0; if (sit == "single") C[, o[1]] <- .3 * bump; if (sit == "shared") C[] <- .1 * bump; if (sit == "mixed") { C[, o[1:3]] <- .3 * bump; big <- setdiff(names(sort(-colSums(z$Y))), o[1:3])[1]; C[, big] <- -.2 * bump } }
  world <- if (sit %in% c("single", "shared", "mixed")) "additive" else sit; B <- p$B[[world]]; if (sit != "fitted") B <- B * exp(C[match(co, z$grid), ])
  if (i > 0) { set.seed(51000 + 1000 * match(sit, sits) + 20 * which(sel$country == ct & sel$sex == sx) + 7919 * i); E <- draw_errors(p$W, z$d$year, z$d$age, 1)[, , 1]; Y <- pmax(round(B + sqrt(B) * E), 0) } else Y <- B
  colnames(Y) <- cs; list(Y = Y, B = B, C = C, co = co, pk = pk)
}
draw_none <- function(p, ct, sx, w, i) {                                                               # one_set() of 50
  z <- p$z; B <- p$B[[w]]; if (i == 0) return(B); set.seed(50000 + 1000 * match(w, worlds) + 20 * match(paste(ct, sx), paste(pops$country, pops$sex)) + 7919 * i)
  E <- draw_errors(p$W, z$d$year, z$d$age, 1)[, , 1]; Y <- pmax(round(B + sqrt(B) * E), 0); colnames(Y) <- colnames(B); Y
}
one_pop <- function(ct, sx) {
  p <- back(ct, sx); z <- p$z; s <- pci_setup(z); cs <- colnames(z$Y); id <- data.table(country = ct, sex = sx); m0 <- mods[[paste(ct, sx)]]; cc <- centres(z$grid); eff <- none <- list()
  scan <- function(L) rbindlist(lapply(names(L), function(v) data.table(version = v, centre = cc, y = vapply(cc, function(c0) sum(con_on(con_of(z$grid, c0), L[[v]])), 1))))
  if (nrow(sel[country == ct & sex == sx])) for (sit in sits) for (i in 0:5) {
    q <- draw_effect(p, ct, sx, sit, i, m0); L <- pci_curves(q$Y, s); a <- con_of(z$grid, q$pk); D <- rowsum(q$B, q$co); stopifnot(as.integer(rownames(D)) == z$grid)
    tH <- index_group_weights(D, index_groups(q$pk, n_grp)) * as.vector(a %*% q$C); tG <- as.vector(a %*% kappa_of(D, q$C))
    eff[[length(eff) + 1]] <- rbindlist(lapply(names(L), function(v) cbind(id, data.table(sit = sit, sim = i, version = v, cause = cs, true_H = as.vector(tH), true_G = tG, est = con_on(a, L[[v]])))))
  }
  for (w in worlds[1:5]) for (i in 0:10) none[[length(none) + 1]] <- cbind(id, world = w, sim = i, scan(pci_curves(draw_none(p, ct, sx, w, i), s)))
  L <- pci_curves(z$Y, s); pk <- sel[country == ct & sex == sx, peak]
  real <- if (length(pk)) { a <- con_of(z$grid, pk); rbindlist(lapply(names(L), function(v) cbind(id, data.table(version = v, peak = pk, cause = cs, est = con_on(a, L[[v]]))))) }
  list(effect = rbindlist(eff), none = rbindlist(none), real = real, scan = cbind(id, scan(L)))
}

if (mode == "check") {                                                                                 # the theorem, a known curve, and the draws
  mods <- readRDS(file.path(dd, "H_models_min4.rds")); p <- back("usa", "m"); z <- p$z; s <- pci_setup(z); L <- pci_curves(z$Y, s); T1 <- pci_curves(cbind(all = rowSums(z$Y)), s); a <- con_of(z$grid, 1957)
  for (v in vers) say(v, "sum of causes", round(100 * sum(con_on(a, L[[v]])), 4), "| all causes together", round(100 * con_on(a, T1[[v]]), 4), "| largest gap over all centres", signif(max(vapply(centres(z$grid), function(c0) abs(sum(con_on(con_of(z$grid, c0), L[[v]])) - con_on(con_of(z$grid, c0), T1[[v]])), 1)), 2))
  # one cause, exact deaths, planted curve with a quadratic trend: PCi must give it back
  d <- z$d; co <- d$year - d$age; C <- .1 * exp(-(z$grid - 1957)^2 / 60) - .0002 * (z$grid - 1950)^2; y <- d$pop * exp(-9 + .08 * (d$age - 20) - .015 * (d$year - 1979) + .05 * sin(d$year / 3) + C[match(co, z$grid)]); q <- pci_curves(cbind(one = y), s)
  for (v in vers) say(v, "planted", round(100 * sum(a * C), 2), "found", round(100 * con_on(a, q[[v]]), 2))
  # why is the split of PCi off? the same planted effect in one cause, no noise: with our own background, and with one where every cause keeps
  # the same share of deaths at all ages and in all years (fixed_mix), or where the total is age + period (additive_total), or both
  mix <- rbindlist(lapply(seq_len(nrow(sel)), function(i) { ct <- sel$country[i]; sx <- sel$sex[i]; p <- back(ct, sx); s <- pci_setup(p$z); q <- draw_effect(p, ct, sx, "single", 0, mods[[paste(ct, sx)]]); E <- exp(q$C[match(q$co, p$z$grid), ]); a <- con_of(p$z$grid, q$pk)
    B0 <- p$B$additive; sh <- colSums(B0) / sum(B0); B2 <- p$B$shares; rbindlist(lapply(list(own = B0, fixed_mix = rowSums(B0) %o% sh, additive_total = B2, both = rowSums(B2) %o% sh), function(B) { t <- as.vector(a %*% kappa_of(rowsum(B * E, q$co), q$C)); e <- con_on(a, pci_curves(B * E, s, "pci")$pci); data.table(country = ct, sex = sx, wrong = 50 * sum(abs(e - t)), truth = 100 * sum(t)) }), idcol = "mix") }))
  say("one cause only, no noise, points given to the wrong cause by PCi:"); mix <- mix[, .(truth = mean(truth), wrong = mean(wrong), misplaced = median(wrong / truth), largest = max(wrong / truth)), by = mix]; print(mix, digits = 3); fwrite(mix, "output/tables/pci_mix.csv")
  # the same deaths as 51 and 50: fit H again on one set of each and compare with the stored results
  q <- draw_effect(p, "usa", "m", "mixed", 2, mods[["usa m"]]); st <- readRDS(file.path(dd, "dynamic_split", "usa_m_mixed_2.rds"))$parts[where == "true"]; D <- rowsum(q$B, q$co); tr <- index_group_weights(D, index_groups(q$pk, n_grp)) * as.vector(con_of(z$grid, q$pk) %*% q$C); say("51: largest gap in the stored truth", signif(max(abs(tr - st$true)), 2))
  z$Y <- q$Y[, colSums(q$Y) > 0]; m <- dyn_fit(z); e <- index_general(m, index_groups(q$pk, n_grp)); say("51: H again", round(100 * e$total[1], 3), "stored", round(100 * sum(st$est), 3))
  z$Y <- { Y <- draw_none(p, "usa", "m", "leecarter", 3); Y[, colSums(Y) > 0] }; m <- dyn_fit(z); st <- readRDS(file.path(dd, "dynamic_null", "set_usa_m_leecarter_3.rds"))$scan; say("50: largest gap in H over the scan", signif(100 * max(abs(dyn_scan(m)$H - st$H)), 2)); quit("no")
}
if (mode == "sim") {
  nw <- if (length(args) > 1) as.integer(args[2]) else 5L; t0 <- Sys.time(); cl <- parallel::makeCluster(nw); parallel::clusterExport(cl, setdiff(ls(), c("cl", "args", "mode", "nw", "t0")))
  invisible(parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); mods <- readRDS(file.path(dd, "H_models_min4.rds")); mods <- lapply(mods, function(m) m[c("UC", "b")]); gc(); NULL }))
  o <- parallel::clusterMap(cl, function(a, b) one_pop(a, b), pops$country, pops$sex, .scheduling = "dynamic"); parallel::stopCluster(cl)
  saveRDS(lapply(setNames(nm = names(o[[1]])), function(n) rbindlist(lapply(o, `[[`, n))), "data_inter/pci_sim.rds"); say("done, minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)); quit("no")
}

# ---- tables ------------------------------------------------------------------------------------------
o <- readRDS("data_inter/pci_sim.rds"); rd <- function(x, k = 1) x[, lapply(.SD, function(v) if (is.double(v)) round(v, k) else v)]; key <- c("country", "sex", "sit", "sim")
wm <- function(e, t) sum(abs(e - t)) / 2
# paired difference between methods: mean of the population means, bootstrap over populations
paired <- function(d) { m <- d[, .(d = mean(d)), by = .(country, sex)]$d; set.seed(52); b <- replicate(5000, mean(sample(m, replace = TRUE))); q <- quantile(b, c(.025, .975)); list(diff = mean(m), lo = q[[1]], hi = q[[2]], better = if (q[[1]] > 0) "H" else if (q[[2]] < 0) "PCi" else "tie") }

# known effects: H from the stored parts of 51, on the same deaths
Hs <- rbindlist(lapply(list.files(file.path(dd, "dynamic_split"), full.names = TRUE), function(f) readRDS(f)$parts))[where == "true", .(country, sex, sit, sim, cause, true, est)]; E <- o$effect; tr <- unique(E[version == "pci", .(country, sex, sit, sim, cause, true_H, true_G)])
Hs <- tr[Hs, on = c(key, "cause")]; stopifnot(!anyNA(Hs$true_H), Hs[, max(abs(true - true_H))] < 1e-10)
stopifnot(!anyNA(E[version != "pci_free", est])); say("pci_free cannot be computed for (cohorts too few cells):", E[sim > 0 & is.na(est), paste(unique(paste(country, sex)), collapse = ", ")]); E <- E[!is.na(est)]
A <- rbind(Hs[, .(country, sex, sit, sim, method = "H", truth = "H", cause, t = true_H, est)], E[sim > 0, .(country, sex, sit, sim, method = version, truth = "H", cause, t = true_H, est)], E[sim > 0, .(country, sex, sit, sim, method = version, truth = "all-cause", cause, t = true_G, est)])
S <- A[, .(T = 100 * sum(t), size = 100 * if (sit[1] %in% c("shared", "mixed")) sum(abs(t)) else sum(t), tot = 100 * sum(est), wrong = 100 * wm(est, t), first = cause[which.max(t)] == cause[which.max(est)]), by = c(key, "method", "truth")][, `:=`(err = abs(tot - T), mis = wrong / size)]
eff <- S[, .(sets = .N, truth_mean = mean(T), est_mean = mean(tot), rmse = sqrt(mean((tot - T)^2)), wrong = mean(wrong), misplaced = median(mis), first_right = mean(first)), by = .(sit, method, truth)][, rules := misplaced <= .2 & (first_right >= .8 | sit == "shared")][order(match(sit, sits), truth != "H", match(method, c("H", vers)))]
cmp <- S[method != "H"][S[method == "H", c(key, "wrong", "err"), with = FALSE], on = key, nomatch = NULL]; pr <- rbind(cmp[, paired(.SD[, .(country, sex, d = wrong - i.wrong)]), by = .(sit, version = method, truth)][, what := "split"], cmp[, paired(.SD[, .(country, sex, d = err - i.err)]), by = .(sit, version = method, truth)][, what := "total"])[order(what, truth != "H", match(version, vers), match(sit, sits))]
say("known effects"); print(rd(eff, 2), nrows = 100); say("PCi minus H, error in points; > 0: H is better"); print(rd(pr[version != "pci_free"], 2), nrows = 200); say("wins, versions and truths"); print(dcast(pr, what + truth + version ~ better, value.var = "sit", fun.aggregate = length))
fwrite(eff, "output/tables/pci_effect.csv"); fwrite(pr, "output/tables/pci_paired.csv")

# no effect: H from the stored scans of 50
Hn <- rbindlist(lapply(list.files(file.path(dd, "dynamic_null"), "^set_", full.names = TRUE), function(f) readRDS(f)$scan)); N <- rbind(Hn[world != "fitted", .(country, sex, world, sim, method = "H", centre, y = H)], o$none[, .(country, sex, world, sim, method = version, centre, y)])[centre > 1940]
F <- N[, .(rms = 100 * sqrt(mean(y^2, na.rm = TRUE)), top = 100 * max(y, na.rm = TRUE), mean = 100 * mean(y, na.rm = TRUE)), by = .(country, sex, world, sim, method)]; ok <- F[method == "H", .(country, sex, world, sim)]; F <- F[ok, on = .(country, sex, world, sim)]
fa <- F[sim > 0, .(sets = .N, rms = mean(rms), top = mean(top), top95 = quantile(top, .95)), by = .(world, method)][order(match(world, worlds), match(method, c("H", vers)))]; fc <- F[sim > 0 & method != "H"][F[method == "H" & sim > 0, .(country, sex, world, sim, H = rms)], on = .(country, sex, world, sim), nomatch = NULL][, paired(.SD[, .(country, sex, d = rms - H)]), by = .(world, version = method)]
say("no cohort effect: size of the false curve"); print(rd(fa, 2)); print(rd(fc, 2)); fwrite(merge(fa, fc[, .(world, method = version, diff, lo, hi, better)], by = c("world", "method"), all.x = TRUE), "output/tables/pci_false.csv")
ex <- F[sim == 0, .(rms = mean(rms), top = mean(top), worst = max(top)), by = .(world, method)]; ex <- rbind(ex, o$none[sim == 0 & world == "additive" & centre > 1940, .(rms = 100 * sqrt(mean(y^2, na.rm = TRUE)), top = 100 * max(y, na.rm = TRUE)), by = .(country, sex, version)][, .(world = "additive", rms = mean(rms), top = mean(top), worst = max(top)), by = .(method = version)], use.names = TRUE)
say("no cohort effect, no noise. additive: only the cause mix changes, H is 0 there"); print(rd(ex[order(world)], 2)); fwrite(ex, "output/tables/pci_exact.csv")

# real deaths
Hr <- est[, .(country, sex, cause, H)]; R <- o$real[Hr, on = .(country, sex, cause)]; stopifnot(!anyNA(R[version != "pci_free", est])); W <- est[, .(country, sex, cause, w)];
R <- W[R, on = .(country, sex, cause)]; tot <- R[, .(PCi = 100 * sum(est), H = 100 * sum(H), moved = 50 * sum(abs((est - sum(est) * w) - (H - sum(H) * w))), apart = 50 * sum(abs(H - sum(H) * w)), first_H = cause[which.max(H)], first_PCi = cause[which.max(est)], r = cor(H, est)), by = .(country, sex, version, peak)]
scH <- fread("output/tables/dynamic_scan.csv")[centre > 1940]; pk <- o$scan[centre > 1940 & !is.na(y), .(peak_PCi = centre[which.max(y)], top_PCi = 100 * max(y)), by = .(country, sex, version)]; tot <- pk[tot, on = .(country, sex, version)]
tot <- sel[, .(country, sex, allcause = 100 * allcause, H_apc = 100 * H_apc, strict = 100 * strict)][tot, on = .(country, sex)]; say("real deaths, selected cohorts"); for (v in vers) { say(v); print(rd(tot[version == v][order(-H)][, !"version"], 1)) }
print(rd(tot[, .(PCi_minus_H = mean(PCi - H), largest = max(abs(PCi - H)), opposite = sum(sign(PCi) != sign(H)), moved = mean(moved), apart = mean(apart), same_first = sum(first_H == first_PCi), peak_within2 = sum(abs(peak_PCi - peak) <= 2), r_total = cor(PCi, H)), by = version], 2))
say("causes that change most, pci_pen"); print(rd(R[version == "pci_pen", .(H = 100 * mean(H), PCi = 100 * mean(est), abs_diff = 100 * mean(abs(est - H))), by = cause][order(-abs_diff)][1:12], 2)); fwrite(tot, "output/tables/pci_real.csv"); fwrite(R, "output/tables/pci_real_causes.csv")
# is the split of PCi off because of noise? expected deaths, no noise, own truth of PCi
X <- E[sim == 0, .(T = 100 * sum(true_G), tot = 100 * sum(est), size = 100 * if (sit[1] %in% c("shared", "mixed")) sum(abs(true_G)) else sum(true_G), wrong = 100 * wm(est, true_G), first = cause[which.max(true_G)] == cause[which.max(est)]), by = .(country, sex, sit, version)][, .(truth = mean(T), est = mean(tot), wrong = mean(wrong), misplaced = median(wrong / size), first_right = mean(first)), by = .(sit, version)]
say("expected deaths without noise, truth of the all-cause effect"); print(rd(X[version %in% c("pci", "pci_pen")], 2)); fwrite(X, "output/tables/pci_effect_exact.csv")
q <- E[sim == 0 & version == "pci" & sit == "single", .(bias = 100 * mean(est - true_G), abs = 100 * mean(abs(est - true_G))), by = cause][order(-abs)][1:8]; say("one cause only, no noise: causes that get a false part"); print(rd(q, 2))

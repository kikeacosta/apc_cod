# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 40. Is there a shorter cause list that is as good as the finer one?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# two errors pull in opposite directions: joining causes with different trends
# distorts H (39); splitting leaves causes with few deaths, whose small effects
# the smoothing flattens (33 sim). four lists of the same deaths:
#   two    other_neoplasms, other (the 16-cause list)
#   seven, ten   shorter lists, below, made of the finer groups
#   fine   24 groups
# only the two residual groups are fitted: the other 14 causes are the same in
# every list
# quick  16 populations. noise-free distortion (as 39: no cohort effect in any
#        finer group; smoothing from the observed deaths) and H on the real data
# sim    six populations, 20 data sets each, errors of 24. base: fits of the real
#        data, coding jumps included, cohort curvature removed; then
#          shared  the same bump (0.1 at cohort 1956) in every cause
#          real    the estimated effect of each finer group
#        every list gets the SAME simulated deaths, and the smoothing is
#        estimated again in every data set (33 sim: once per job, and other
#        random numbers for each list). truth: sum of the finer groups
# run     WHO_CAUSES=fine Rscript code/40_shorter_list.R quick
#         WHO_CAUSES=fine Rscript code/40_shorter_list.R sim [workers, 3]          (after 37)
#         env H_WEIGHTS=symmetric: the main version since 2026-12-26, suffix "_sym" (00_setup.R)
# output  output/tables/shorter_list_{quick,sim}.csv (contribution of the two groups to H, log points x 100)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); stopifnot(who_fine); args <- commandArgs(TRUE); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 3L; stopifnot(mode %in% c("quick", "sim")); options(width = 200)
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; nsim <- 20
grp <- unique(fine_map[, .(cause = group, parent)]); mp <- function(v) unname(v[grp$cause])
grp[, `:=`(two = parent, fine = cause)]
grp[, ten := mp(c(upper_aerodig = "upper_aerodig", stomach = "stomach", colorectal = "colorectal", liver_biliary = "liver_pancreas", pancreas = "liver_pancreas", breast = "breast", uterus = "genital", ovary = "genital", prostate = "genital",
  bladder_kidney = "other_sites", melanoma = "other_sites", brain = "other_sites", lymph_leuk = "other_sites", neopl_rest = "other_sites", unknown_site = "unclear", benign_uncertain = "unclear",
  alcohol = "substance_mental", drugs_mental = "substance_mental", neurodegen = "other", nervous_rest = "other", endocrine_nutr = "other", genitourinary = "other", musc_skin = "other", other_rest = "other"))]
grp[, seven := fcase(ten %in% c("stomach", "colorectal", "liver_pancreas"), "digestive", ten %in% c("other_sites", "unclear"), "other_neoplasms", default = ten)]
lists <- c("two", "seven", "ten", "fine"); stopifnot(!anyNA(grp))
set_up <- function(ct, sx) {
  g <- grp[vapply(cause, function(k) is_live(fits[[paste(ct, sx, k, sep = "|")]]), TRUE)]; fk <- fits[paste(ct, sx, g$cause, sep = "|")]; d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid
  # every different group of the four lists once
  J <- unique(rbindlist(lapply(lists, function(l) g[, .(list = l, m = paste(sort(cause), collapse = "+")), by = .(grp = get(l))]))); u <- unique(J$m); A <- sapply(u, function(m) as.numeric(g$cause %in% strsplit(m, "+", fixed = TRUE)[[1]]))
  ds <- index_design(d, grid, icd10[country == ct, y0]); Y <- sapply(fk, function(f) f$data$deaths); M <- lapply(seq_len(ncol(Y)), function(j) { r <- reml_fit(Y[, j], d$pop, ds); index_fit(Y[, j], d, ds, r$sp, r$b) })
  real <- sapply(M, function(f) f$data$fitted); base <- sapply(seq_along(M), function(j) real[, j] * exp(-curv(M[[j]], grid)[match(co, grid)])); da <- fits[[paste(ct, sx, "all", sep = "|")]]$data$deaths
  list(g = g, d = d, co = co, grid = grid, J = J, u = u, A = A, ds = ds, Y = Y, real = real, base = base, all = lapply(index_postwar, function(z) sum(da[co %in% z])), con = index_contrast(index_xs))
}
# weights of these groups in H, as h_weights(): shares of the deaths from all causes
shares <- function(s, Q) { v <- Map(function(z, n) colSums(Q[s$co %in% z, , drop = FALSE]) / n, index_postwar, s$all); if (h_sym) (v$mid + (v$lo + v$hi) / 2) / 2 else v$mid }
est_lists <- function(s, Z, sp = NULL) {                 # contribution of the two groups to H under each list; Z cells x finer groups
  Q <- Z %*% s$A; r <- if (is.null(sp)) lapply(seq_along(s$u), function(j) reml_fit(Q[, j], s$d$pop, s$ds)) else sp; w <- shares(s, Q)
  f <- lapply(seq_along(s$u), function(j) index_fit(Q[, j], s$d, s$ds, r[[j]]$sp, r[[j]]$b)); v <- w * vapply(f, function(x) sum(s$con * curv(x)), 1); ok <- vapply(f, `[[`, TRUE, "converged")
  list(tab = s$J[, .(est = 100 * sum(v[match(m, s$u)]), conv = all(ok[match(m, s$u)])), by = list], sp = r)
}
if (mode == "quick") {
  one <- function(ct, sx) { source("code/joint_functions.R"); source("code/index_functions.R"); s <- set_up(ct, sx); a <- est_lists(s, s$Y); n <- est_lists(s, s$base, a$sp); cbind(country = ct, sex = sx, rbind(cbind(what = "real_data", a$tab), cbind(what = "distortion", n$tab))) }
  r <- rbindlist(par_pops(CJ(country = fine_ctrys, sex = c("m", "f"), sorted = FALSE), one, nw = nw, export = c("grp", "lists", "icd10", "set_up", "shares", "est_lists"))); fwrite(r, paste0("output/tables/shorter_list_quick", h_sfx, ".csv")); say("fits not converged:", r[, sum(!conv)])
  rest <- fread(paste0("output/tables/refine_H_causes_fine", h_sfx, ".csv"))[!cause %in% grp$cause, .(rest = 100 * sum(est)), by = .(country, sex)]; r <- rest[r, on = .(country, sex)]; r[, list := factor(list, lists)]
  say("false effect of joining (should be 0)"); print(dcast(r[what == "distortion"], country + sex ~ list, value.var = "est")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)]); print(r[what == "distortion", .(mean_abs = round(mean(abs(est)), 2), largest = round(max(abs(est)), 2)), by = list])
  say("H, all causes, real data"); print(dcast(r[what == "real_data"], country + sex ~ list, value.var = "est", fun.aggregate = sum)[rest, on = .(country, sex)][, (lists) := lapply(.SD, function(z) round(z + rest, 1)), .SDcols = lists][, !"rest"])
} else {
  one <- function(ct, sx) {
    source("code/joint_functions.R"); source("code/index_functions.R"); set.seed(1946 + match(paste(ct, sx), paste(pops$country, pops$sex))); s <- set_up(ct, sx); W <- joint_cohort_vcov(fits, ct, sx, s$g$cause)$W; bump <- detrend(s$grid, exp(-(s$grid - 1956)^2 / 72))[match(s$co, s$grid)]
    E <- draw_errors(W, s$d$year, s$d$age, nsim); xs <- index_xs
    rbindlist(lapply(c("shared", "real"), function(sc) { Mt <- if (sc == "shared") s$base * exp(.1 * bump) else s$real; truth <- 100 * sum(s$con * (log(cohort_sums(Mt, s$co, xs) / cohort_sums(s$base, s$co, xs)) %*% shares(s, Mt)))
      rbindlist(lapply(seq_len(nsim), function(i) { Y <- pmax(round(Mt + sqrt(Mt) * E[, , i]), 0); cbind(country = ct, sex = sx, scen = sc, sim = i, truth = truth, est_lists(s, Y)$tab) })) }))
  }
  pops <- data.table(country = c("belgium", "spain", "netherlands", "spain", "belgium", "france"), sex = c("f", "m", "f", "f", "m", "m"))
  r <- rbindlist(par_pops(pops, one, nw = nw, export = c("grp", "lists", "icd10", "set_up", "shares", "est_lists", "nsim", "pops"))); fwrite(r, paste0("output/tables/shorter_list_sim", h_sfx, ".csv")); r[, list := factor(list, lists)]; say("fits not converged:"); print(r[, .(sets = .N, failed = sum(!conv)), by = list])
  say("mean estimate by list"); print(dcast(r, scen + country + sex + round(truth, 2) ~ list, value.var = "est", fun.aggregate = function(z) round(mean(z), 2)))
  say("bias and typical error, all populations"); print(r[, .(bias = round(mean(est - truth), 2), rmse = round(sqrt(mean((est - truth)^2)), 2), kept_pct = round(100 * sum(est) / sum(truth))), by = .(scen, list)][order(scen, list)])
}

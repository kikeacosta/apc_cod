# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 39. Does joining causes create or hide a cohort effect in H?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# no noise. the 24 finer groups get exactly their fitted deaths, once with
# their cohort curvature and once without it. they are then joined into the old two
# groups, and the models of H are fitted to both lists, with the smoothing
# estimated from the observed deaths and held fixed (data without noise have none to estimate)
#   none  no finer group has a cohort effect: H of the two groups should be 0
#   real  each finer group has its own estimated effect: truth = sum of the
#         finer contributions
# output  output/tables/finer_lumping_test.csv (contribution of the two groups to H, log points x 100)
# run     WHO_CAUSES=fine Rscript code/39_finer_lumping_test.R       (after 37; under a minute, 3 workers)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); stopifnot(who_fine); options(width = 200)
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; grp <- unique(fine_map[, .(cause = group, parent)])
one <- function(ct, sx) {
  source("code/joint_functions.R"); source("code/index_functions.R"); con <- index_contrast(index_xs)
  g <- grp[vapply(cause, function(k) is_live(fits[[paste(ct, sx, k, sep = "|")]]), TRUE)]; fk <- fits[paste(ct, sx, g$cause, sep = "|")]; d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid
  all <- fits[[paste(ct, sx, "all", sep = "|")]]$data$deaths; ds <- index_design(d, grid, icd10[country == ct, y0]); Y <- sapply(fk, function(f) f$data$deaths)
  rem <- function(Z) lapply(seq_len(ncol(Z)), function(j) reml_fit(Z[, j], d$pop, ds)); join <- function(Z) sapply(names(fine_groups), function(p) rowSums(Z[, g$parent == p, drop = FALSE])); ra <- rem(Y); ro <- rem(join(Y))
  M <- lapply(seq_len(ncol(Y)), function(j) index_fit(Y[, j], d, ds, ra[[j]]$sp, ra[[j]]$b)); real <- sapply(M, function(f) f$data$fitted)
  none <- sapply(seq_along(M), function(j) real[, j] * exp(-curv(M[[j]], grid)[match(co, grid)])); b <- co %in% 1946:1964
  h <- function(Z, r) { w <- colSums(Z[b, , drop = FALSE]) / sum(all[b]); vapply(seq_len(ncol(Z)), function(j) { f <- index_fit(Z[, j], d, ds, r[[j]]$sp, r[[j]]$b); c(w[j] * sum(con * curv(f)), f$converged) }, c(0, 0)) }
  rbindlist(lapply(c("none", "real"), function(s) { Z <- if (s == "none") none else real; a <- h(Z, ra); o <- h(join(Z), ro)
    w <- colSums(Z[b, ]) / sum(all[b]); truth <- if (s == "none") 0 * w else w * vapply(M, function(f) sum(con * curv(f)), 1)
    data.table(country = ct, sex = sx, effect = s, parent = names(fine_groups), truth = 100 * as.vector(tapply(truth, factor(g$parent, names(fine_groups)), sum)), finer = 100 * as.vector(tapply(a[1, ], factor(g$parent, names(fine_groups)), sum)), joined = 100 * o[1, ], conv = all(c(a[2, ], o[2, ]) == 1)) }))
}
r <- rbindlist(par_pops(CJ(country = fine_ctrys, sex = c("m", "f"), sorted = FALSE), one, nw = 3, export = c("grp", "icd10"))); fwrite(r, "output/tables/finer_lumping_test.csv"); say("all fits converged:", r[, all(conv)])
t <- r[, .(truth = sum(truth), finer = sum(finer), joined = sum(joined)), by = .(country, sex, effect)]; print(dcast(t, country + sex ~ effect, value.var = c("truth", "finer", "joined"))[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)])
say("mean absolute error by group"); print(r[, .(finer = round(mean(abs(finer - truth)), 2), joined = round(mean(abs(joined - truth)), 2)), by = .(effect, parent)])

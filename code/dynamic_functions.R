# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Cohorts selected with H: input, fit and scan of one population (49, 50)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# dyn_input   deaths by cause of one population, cohorts in at least min_obs cells
# dyn_window  design of HIV/AIDS: age x period interaction that ends at hiv_end
# dyn_fit     models of all causes, HIV/AIDS with the interaction, and one of all deaths
# dyn_scan    H of every group of n_grp cohorts, simultaneous band, runs above zero
# the reasons for these choices are in the header of 49
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# se_scale: all standard errors of the selected cohorts are multiplied by 1.25. in simulated
# deaths with the estimated effects (50) the bands were too narrow: the factor that gives 95 %
# is 1.24 for the band of H (bootstrap 1.09-1.32), 1.27 for H and 1.32 for strict H at the
# peak, 1.17 for the all-cause model
se_scale <- 1.25; min_obs <- 4L; hiv_end <- 2002L; n_grp <- 9L; h <- (n_grp - 1) / 2
dyn_input <- function(F, ct, sx, y0) {
  cs <- setdiff(unique(tstrsplit(names(F), "|", fixed = TRUE)[[3]]), c("all", "covid")); fk <- Filter(is_live, lapply(setNames(nm = cs), function(k) F[[paste(ct, sx, k, sep = "|")]])); d <- fk[[1]]$data
  stopifnot(vapply(fk, function(f) identical(f$data$year, d$year) && identical(f$data$age, d$age) && identical(f$spec$cohort_grid, fk[[1]]$spec$cohort_grid), TRUE))
  co <- d$year - d$age; n <- table(co); ok <- as.integer(names(n)[n >= min_obs]); ok <- min(ok):max(ok)
  keep <- co %in% ok; Y <- sapply(fk, function(f) f$data$deaths)[keep, ]; stopifnot(setequal(d$age[keep], d$age))
  list(ct = ct, sx = sx, d = d[keep, .(age, year, pop)], grid = ok, y0 = y0, Y = Y[, colSums(Y) > 0])
}
# design with the interaction: zero from `end` on, orthogonal to age, period and the ICD-10 step but not to
# cohort, so that the years after `end` decide what belongs to the cohorts
dyn_window <- function(ds, d, end) {
  Ba <- splines::ns(d$age, df = 4); t <- pmin((d$year - min(d$year)) / (end - min(d$year)), 1); Bt <- sapply(1:4, function(j) sin(pi * j * t) * (d$year < end))
  Q <- do.call(cbind, lapply(1:4, function(j) Ba[, j] * Bt)); s <- svd(qr.resid(qr(cbind(ds$X$A, ds$X$d, ds$X$P, ds$X$step)), Q)); k <- s$d > 1e-6 * s$d[1]
  ds$X$S <- Q %*% s$v[, k] / s$d[1]; ds$pen$S <- diag(sum(k)); ds$Xm <- unname(do.call(cbind, ds$X)); ds$blk <- rep(names(ds$X), vapply(ds$X, ncol, 1)); ds
}
dyn_fit <- function(z) {
  ds <- index_design(z$d, z$grid, z$y0); cs <- colnames(z$Y); stopifnot("hiv" %in% cs); one_fit <- function(k, ds) { r <- reml_fit(z$Y[, k], z$d$pop, ds); index_fit(z$Y[, k], z$d, ds, r$sp, r$b) }
  M <- lapply(setNames(nm = cs), one_fit, ds = ds); h0 <- M$hiv; M$hiv <- one_fit("hiv", dyn_window(ds, z$d, hiv_end)); names(M) <- paste(z$ct, z$sx, cs, sep = "|")
  V <- joint_cohort_vcov(M, z$ct, z$sx, cs, sol = z$sol); stopifnot(V$idx == rep(seq_along(cs), each = ncol(ds$UC))); b <- sapply(M, function(f) f$coef[f$block == "C"]); colnames(b) <- cs
  ya <- rowSums(z$Y); ra <- reml_fit(ya, z$d$pop, ds); fa <- index_fit(ya, z$d, ds, ra$sp, ra$b); ic <- fa$block == "C"
  list(hiv_apc = h0$coef[h0$block == "C"], all = list(b = fa$coef[ic], V = fa$vcov[ic, ic], conv = fa$converged), country = z$ct, sex = z$sx, xs = z$grid, UC = ds$UC, b = b, V = V$V, sol = if (isTRUE(z$keep_sol)) V$sol, D = rowsum(z$Y, z$d$year - z$d$age), bad = sum(!vapply(M, `[[`, TRUE, "converged")) + !h0$converged)
}
dyn_scan <- function(m) {
  cc <- seq(min(m$xs) + n_grp + h, max(m$xs) - n_grp - h); e <- lapply(cc, function(c0) index_general(m, index_groups(c0, n_grp)))
  L <- t(sapply(e, function(z) z$L[1, ])); S <- L %*% m$V %*% t(L); s <- sqrt(diag(S)); H <- vapply(e, function(z) z$total[["H"]], 1)
  set.seed(46); Z <- psd_root(S / outer(s, s)) %*% matrix(rnorm(length(cc) * 2e4), length(cc)); crit <- unname(quantile(apply(abs(Z), 2, max), .95))
  id <- data.table(country = m$country, sex = m$sex); sc <- cbind(id, data.table(centre = cc, H, H_se = s, crit, strict = vapply(e, function(z) z$total[["strict"]], 1), state = fcase(H - crit * s > 0, "penalised", H + crit * s < 0, "advantaged", default = "neither")))
  r <- sc[, .(centre, state, run = rleid(state))][state == "penalised", .(from = min(centre), to = max(centre)), by = run]
  list(cc = cc, e = e, s = s, H = H, Z = Z, crit = crit, id = id, sc = sc, r = r)
}

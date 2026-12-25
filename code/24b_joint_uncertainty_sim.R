# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 24b. Simulation check of the standard errors of 24
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# errors of known structure are put on the fitted deaths of the cause models;
# SE of the boom-era excess by each method against its true SD. error of
# cause k in a cell = sqrt(phi_k mu) x (sqrt(1 - s) own + sqrt(s) shared),
# s = 0.2, the shared part being common to all causes and
#   none    absent (s = 0): what 18 assumes
#   cell    independent between cells
#   ar_age  AR(1), rho 0.7, over the years within each age group (ar_age9: 0.9)
#   year    AR(1) shock common to all ages of a year (a period effect)
#   cohort  AR(1) shock common to all ages of a birth cohort. NB this is by
#           definition a cohort effect, not an error in measuring one: shown
#           to separate the two readings
# methods: indep (18), comp (24), and the discarded kernel sandwich (bandwidth
# 5 years and cohorts), kept here as the reason for not using it
# estimates are one-step (linear in the errors), as the covariance is
# run     Rscript code/24b_joint_uncertainty_sim.R      (after 14 and 18)
# output  output/tables/refine_uncertainty_sim.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
set.seed(1946)
runs18 <- fread("output/tables/disadv_cohorts.csv")
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; M <- detrend_matrix(xs)
ar_mat <- function(n, nsim, rho) { z <- matrix(rnorm(n * nsim), n); for (i in 2:n) z[i, ] <- rho * z[i - 1, ] + sqrt(1 - rho^2) * z[i, ]; z }
cell_kernel <- function(y, co, bw) { kp <- pmax(1 - abs(outer(y, y, "-")) / bw, 0); kc <- pmax(1 - abs(outer(co, co, "-")) / bw, 0); kp + kc - kp * kc }
sim_pop <- function(ct, sx, nsim = 300, s = 0.2) {
  h <- runs18[country == ct & sex == sx & type %in% c("boom-era", "partly boom-era")][1]
  wv <- colMeans(M[xs >= h$first & xs <= h$last, , drop = FALSE])
  fk <- Filter(is_live, lapply(cs, function(k) fits[[paste(ct, sx, k, sep = "|")]])); d <- fk[[1]]$data; n <- nrow(d); co <- d$year - d$age; K <- length(fk)
  D0 <- sapply(fk, function(f) { C <- (f$bases$C %*% f$coef[f$block == "C"])[match(xs, f$spec$cohort_grid)]
    f$data[, .(D = sum(fitted)), by = .(x = year - age)][match(xs, x), D] * exp(-C) })
  sh <- D0 / rowSums(D0)                                    # dG / dC_k
  cp <- comp_setup(fk); phi <- vapply(fk, `[[`, 1, "phi"); df <- vapply(fk, `[[`, 1, "df_resid")
  g <- sapply(seq_len(K), function(k) as.vector((wv * sh[, k]) %*% fk[[k]]$bases$C[match(xs, fk[[k]]$spec$cohort_grid), ] %*% cp$op[[k]]$B[cp$op[[k]]$ic, ]))
  gTg <- lapply(cp$Ts, function(Tc) crossprod(g, Tc %*% g)); gg <- colSums(g^2); Kn <- cell_kernel(d$year, co, 5)
  iy <- match(d$year, sort(unique(d$year))); ia <- match(d$age, sort(unique(d$age))); ic <- match(co, sort(unique(co)))
  by_age <- function(rho) { m <- numeric(n); for (a in seq_len(max(ia))) m[ia == a] <- ar_mat(max(iy), 1, rho)[iy[ia == a], 1]; m }
  gen <- list(none = function() 0, cell = function() rnorm(n), ar_age = function() by_age(.7), ar_age9 = function() by_age(.9),
              year = function() ar_mat(max(iy), 1, .7)[iy, 1], cohort = function() ar_mat(max(ic), 1, .7)[ic, 1])
  rbindlist(lapply(names(gen), function(sc) {
    z <- t(replicate(nsim, {
      s1 <- if (sc == "none") 0 else s
      e <- sweep(sqrt(1 - s1) * matrix(rnorm(n * K), n) + sqrt(s1) * gen[[sc]](), 2, sqrt(phi), "*")
      r <- sapply(seq_len(K), function(k) e[, k] - cp$op[[k]]$X %*% (cp$op[[k]]$B %*% e[, k]))
      W <- comp_weights(cp, r); psi <- rowSums(g * sweep(r, 2, sqrt(n / df), "*"))
      c(sum(g * e), sqrt(sum(gg * colSums(r^2) / df)), sqrt(sum(vapply(seq_along(gTg), function(c) sum(W[, , c] * gTg[[c]]), 1))), sqrt(max(0, sum(psi * (Kn %*% psi)))))
    }))
    sdt <- sd(z[, 1]); rat <- sqrt(colMeans(z[, -1]^2)) / sdt; cov <- colMeans(abs(z[, 1]) < 1.96 * z[, -1])
    data.table(country = ct, sex = sx, errors = sc, true_sd = 100 * sdt, r_indep = rat[1], r_comp = rat[2], r_kernel = rat[3], cov_indep = cov[1], cov_comp = cov[2], cov_kernel = cov[3])
  }))
}
sm <- rbindlist(par_pops(data.table(country = c("spain", "usa", "france", "canada"), sex = c("m", "m", "f", "m")), sim_pop, nw = 4,
                         export = c("runs18", "cs", "xs", "M", "ar_mat", "cell_kernel")))
fwrite(sm, "output/tables/refine_uncertainty_sim.csv")
options(width = 200)
say("SE / true SD (r_) and coverage of the 95 % interval (cov_), by error structure; 300 simulations each")
print(sm[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])

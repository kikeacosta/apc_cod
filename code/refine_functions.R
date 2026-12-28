# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Functions of the refinements of G (sourced by 24-26, after apc_functions.R
# and decomp_functions.R)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# joint covariance of the cohort coefficients of all the cause models
#   cause k: b_k - beta_k = B_k e_k, e_k the Pearson-scaled errors
#   (y - mu) / sqrt(mu) of the cells (year x age, the same in every cause)
#   type "indep"  blocks of the quasi-Poisson covariance, 0 across causes
#                 (what cohort_G_draws and 18 assume)
#        "comp"   variance components: Cov(e_k, e_l) = sum_c W_c[k, l] T_c
#                   T_cell  identity: noise of one cell
#                   T_ser   same age group, 0.8^|years apart|: departures from
#                           the additive model that last some years
#                   T_year  any age, 0.3^|years apart|: shocks of a year
#                 W_c (cause x cause) by least squares on the residual
#                 moments: cross-products of the residuals of causes k and l at
#                 0-5 years apart in the same age and 0-2 years apart in other
#                 ages, against what each T_c gives AFTER the fit has absorbed
#                 part of it (residuals = R_k e_k); then projected to
#                 positive semidefinite
# a kernel (HAC / two-way clustered) sandwich was tried first and dropped: it
# skips that correction, and the splines absorb enough of the errors that its
# SEs were 15-45 % too small even with independent errors (24b)
# NB a shock shared by all ages of one birth cohort is not in the error model:
# it is a cohort effect
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
psd_root <- function(V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(V))
}

is_live <- function(f) !is.null(f) && !isTRUE(f$zero)

error_components <- function(year, age) {
  dy <- abs(outer(year, year, "-")); same <- outer(age, age, "==")
  list(cell = diag(length(year)), ser = same * 0.8^dy, year = 0.3^dy)
}

# everything of the moment equations that depends on the design and not on the
# residuals: masks of the moments, and per pair of causes the matrix
# (moments x components) of their expectations. sol: these matrices from an
# earlier fit of the same design and causes, to save time in simulations (50)
comp_setup <- function(fk, sol = NULL) {
  d <- fk[[1]]$data; n <- nrow(d); Ts <- error_components(d$year, d$age)
  dy <- abs(outer(d$year, d$year, "-")); same <- outer(d$age, d$age, "==")
  Ms <- c(lapply(0:5, function(h) same & dy == h), lapply(0:2, function(h) !same & dy == h))
  np <- vapply(Ms, sum, 1); Ms <- lapply(Ms, function(m) Matrix::Matrix(m * 1, sparse = TRUE))
  op <- lapply(fk, function(f) {
    stopifnot(identical(f$data$year, d$year), identical(f$data$age, d$age))
    A <- f$vcov / f$phi; A[is.na(A)] <- 0
    X <- sqrt(f$data$fitted) * (if (is.null(f$X)) unclass(apc_matrix(f$data$age, f$data$year, f$spec, "APC")) else f$X)   # f$X: design with extra columns (index_functions.R); attributes(X) <- list(dim = dim(X))
    B <- A %*% t(X)                                         # Pearson errors -> coefficients; hat matrix = X B
    list(X = X, B = B, TB = lapply(Ts, function(Tc) Tc %*% t(B)), MX = if (is.null(sol)) lapply(Ms, function(m) as.matrix(m %*% X)), ic = which(f$block == "C"))
  })
  K <- length(fk); prs <- which(upper.tri(diag(K), TRUE), arr.ind = TRUE)
  if (!is.null(sol)) { stopifnot(length(sol) == nrow(prs)); return(list(op = op, Ts = Ts, Ms = Ms, np = np, prs = prs, sol = sol, K = K)) }
  MT <- sapply(Ts, function(Tc) vapply(Ms, function(m) sum(m * Tc), 1))
  one <- lapply(op, function(o) sapply(seq_along(Ts), function(c) vapply(seq_along(Ms), function(h) sum(o$MX[[h]] * o$TB[[c]]), 1)))
  sol <- lapply(seq_len(nrow(prs)), function(q) {
    k <- prs[q, 1]; l <- prs[q, 2]
    XMX <- lapply(seq_along(Ms), function(h) crossprod(op[[k]]$X, op[[l]]$MX[[h]]))
    BTB <- lapply(seq_along(Ts), function(c) op[[k]]$B %*% op[[l]]$TB[[c]])
    E <- (MT - one[[k]] - one[[l]] + sapply(seq_along(Ts), function(c) vapply(seq_along(Ms), function(h) sum(XMX[[h]] * BTB[[c]]), 1))) / np
    solve(crossprod(E, np * E), t(np * E))                  # least squares, weight = pairs of cells in the moment
  })
  list(op = op, Ts = Ts, Ms = Ms, np = np, prs = prs, sol = sol, K = K)
}

# W_c from the Pearson residuals r (cells x causes)
comp_weights <- function(cp, r) {
  mom <- lapply(cp$Ms, function(m) as.matrix(Matrix::crossprod(r, m %*% r)))
  W <- array(0, c(cp$K, cp$K, length(cp$Ts)))
  for (q in seq_along(cp$sol)) {
    k <- cp$prs[q, 1]; l <- cp$prs[q, 2]
    W[k, l, ] <- W[l, k, ] <- cp$sol[[q]] %*% (vapply(mom, function(m) m[k, l], 1) / cp$np)
  }
  s <- sqrt(colMeans(r^2))                                  # project on a common scale of the causes
  for (c in seq_along(cp$Ts)) W[, , c] <- tcrossprod(psd_root(W[, , c] / outer(s, s))) * outer(s, s)
  W
}

joint_cohort_vcov <- function(fits, ctry, sx, cs, type = c("comp", "indep"), sol = NULL) {
  type <- match.arg(type)
  fk <- lapply(cs, function(k) fits[[paste(ctry, sx, k, sep = "|")]]); live <- which(vapply(fk, is_live, logical(1))); fk <- fk[live]
  idx <- rep(live, vapply(fk, function(f) sum(f$block == "C"), 1)); V <- matrix(0, length(idx), length(idx))
  if (type == "indep") {
    for (j in seq_along(fk)) { ic <- which(fk[[j]]$block == "C"); v <- fk[[j]]$vcov[ic, ic]; v[is.na(v)] <- 0; V[idx == live[j], idx == live[j]] <- v }
    return(list(V = V, idx = idx))
  }
  cp <- comp_setup(fk, sol)
  W <- comp_weights(cp, sapply(fk, function(f) (f$data$deaths - f$data$fitted) / sqrt(f$data$fitted)))
  for (k in seq_along(fk)) for (l in seq_along(fk)) for (c in seq_along(cp$Ts))
    V[idx == live[k], idx == live[l]] <- V[idx == live[k], idx == live[l]] +
      W[k, l, c] * (cp$op[[k]]$B[cp$op[[k]]$ic, , drop = FALSE] %*% cp$op[[l]]$TB[[c]][, cp$op[[l]]$ic, drop = FALSE])
  list(V = V, idx = idx, W = W, sol = cp$sol)
}

# run f over the rows of pops on nw processes (each reads the fits itself)
par_pops <- function(pops, f, nw = 6, export = character()) {
  cl <- parallel::makeCluster(min(nw, nrow(pops))); on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, export, envir = globalenv())
  parallel::clusterEvalQ(cl, {source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
    source("code/refine_functions.R"); data.table::setDTthreads(1); fits <- readRDS(paste0("data_inter/fits_who", who_cause_sfx, ".rds")); NULL})
  parallel::clusterSetRNGStream(cl, 1946)
  parallel::clusterMap(cl, f, pops$country, pops$sex, SIMPLIFY = FALSE, USE.NAMES = FALSE)
}

# G and kappa_k over cohorts xs, with draws of the cohort coefficients from a
# joint covariance V (joint_cohort_vcov).
#   std = NULL      weights of G = the fitted deaths of each cohort (as 18)
#   std = c(lo, hi) fixed-age-range G: the same cause weights for every
#                   cohort. S_k = deaths of cause k expected in the
#                   country's 1979-2019 population at ages lo <= a < hi at the
#                   average rates of the period, cohort curvature removed;
#                   G_std(c) = log(sum_k S_k exp(C_k(c)) / sum_k S_k). G_std
#                   varies over cohorts only through the curvatures C_k
# returns k_est (xs x causes), k_sims (xs x causes x ndraw), G_est, G_sims
G_setup <- function(fits, ctry, sx, cs, xs, V, std = NULL, ndraw = 1000) {
  nx <- length(xs); nk <- length(cs)
  Dk <- matrix(0, nx, nk, dimnames = list(xs, cs)); est <- Dk; sims <- array(0, c(nx, nk, ndraw))
  Z <- psd_root(V$V) %*% matrix(rnorm(length(V$idx) * ndraw), length(V$idx))
  for (j in seq_len(nk)) {
    f <- fits[[paste(ctry, sx, cs[j], sep = "|")]]
    if (!is_live(f)) next
    ic <- which(f$block == "C"); Bc <- f$bases$C[match(xs, f$spec$cohort_grid), , drop = FALSE]
    est[, j] <- Bc %*% f$coef[ic]
    sims[, j, ] <- est[, j] + Bc %*% Z[V$idx == j, , drop = FALSE]
    if (is.null(std)) {
      d <- f$data[, .(Dk = sum(fitted)), by = .(x = year - age)]; Dk[, j] <- d$Dk[match(xs, d$x)]
    } else {
      C <- as.vector(f$bases$C %*% f$coef[ic])
      d <- f$data[age >= std[1] & age < std[2], .(m0 = mean(fitted / pop * exp(-C[match(year - age, f$spec$cohort_grid)])), N = sum(pop)), by = age]
      Dk[, j] <- sum(d$m0 * d$N)          # S_k, the same at every cohort
    }
  }
  stopifnot(!anyNA(Dk), !anyNA(est))
  kap <- function(curv) {
    if (is.null(std)) { D1 <- Dk; D0 <- Dk * exp(-curv) } else { D0 <- Dk; D1 <- Dk * exp(curv) }
    s1 <- rowSums(D1); s0 <- rowSums(D0); G <- log(s1 / s0)
    (D1 - D0) / ifelse(abs(G) > 1e-12, (s1 - s0) / G, s1)
  }
  k_est <- kap(est); k_sims <- array(apply(sims, 3, kap), c(nx, nk, ndraw)); dimnames(k_est) <- list(xs, cs)
  list(k_est = k_est, k_sims = k_sims, G_est = rowSums(k_est), G_sims = apply(k_sims, 3, rowSums), weights = Dk / rowSums(Dk))
}

detrend_matrix <- function(xs) { L <- cbind(1, xs - mean(xs)); diag(length(xs)) - L %*% solve(crossprod(L), t(L)) }

# runs of at least min_len consecutive cohorts with y > 0 (rule of 18):
# first and last index
find_runs <- function(y, min_len = 5) {
  r <- rle(y > 0); e <- cumsum(r$lengths); s <- e - r$lengths + 1; k <- r$values & r$lengths >= min_len
  cbind(s = s[k], e = e[k])
}

# p-value of a run allowing for the search over runs: curves with no cohort
# excess at all (noise with covariance S, S = covariance of the detrended G)
# go through the same run rule; p = share of them whose largest run statistic
# (mean / SE of the mean over the run) reaches the observed one
null_max_stat <- function(S, B = 5000, min_len = 5) {
  Y <- psd_root(S) %*% matrix(rnorm(nrow(S) * B), nrow(S))
  apply(Y, 2, function(y) {
    r <- find_runs(y, min_len)
    if (!nrow(r)) return(0)
    max(apply(r, 1, function(q) { i <- q[1]:q[2]; mean(y[i]) / sqrt(mean(S[i, i])) }))
  })
}
p_adjusted <- function(t_obs, null) (1 + sum(null >= t_obs)) / (length(null) + 1)

lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine", australia = "Australia", hungary = "Hungary")
ref_theme <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = "#666666"), axis.title = element_text(colour = "#666666"), legend.position = "top",
        legend.justification = "left", strip.text = element_text(face = "bold", colour = "#191919", hjust = 0),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "#666666"),
        plot.caption = element_text(colour = "#666666", hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
pop_facets <- function(d) d[, `:=`(ctryl = factor(lab_ctry[country], lab_ctry), sexl = factor(sex, c("m", "f"), c("Men", "Women")))]

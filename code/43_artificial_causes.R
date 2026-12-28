# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 43. Five artificial causes: which method recovers what was put in?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35c starts from our own fits of real data. here nothing comes from a fit: the
# deaths follow formulas, so no method has its own model as the starting point
#   log rate_k(a, p) = level_k + alpha_k a + pi_k p + gamma_k c      linear trends
#                    + A_k(a) + P_k(p) + C_k(c)                      nonlinear
# built in three steps, each one a data set
#   linear    linear trends of age, period and cohort only
#   ageper    + nonlinear age and period effects
#   full      + nonlinear cohort effects, in every cause
# worlds  every parameter is drawn at random, by cause, so the result does not
#         hang on one hand-picked example. shapes: bump, step, change of slope,
#         wave, block, fast rise with slow decay; none is a spline. each is
#         detrended over its whole grid, so that all of the line is in alpha,
#         pi, gamma. sizes: ranges close to the fits of 14 (US, Spain, Hungary
#         men, Dutch women). world 0 is fixed by hand, for the figures
# noise   structure of 24 (cell, lasting over years, shock of a year), with values
#         typical of a population of that size. two sizes: 50 and 5 million
# the model is additive: effects that change with age are in 35c, not here
#
# WHAT CANNOT BE RECOVERED. c = p - a, so
#   alpha a + pi p + gamma c = (alpha - gamma) a + (pi + gamma) p
# only those two sums are in the data. the same deaths have two readings:
#   planted   the gamma_k that were put in
#   period    gamma_k = 0, all the trend in the period (what G assumes)
# H is the same in both. the truth of G is not: both are reported
#
# RULES OF THE SCORE, written before the first run (2026-12-24)
#   as in 35c, but the errors are taken over worlds and not over noise
#   size    RMSE of the penalty (cohorts 1946-1964 against neighbours), full
#   false   the same RMSE in linear and ageper, where no cause has a curvature
#   split   half the sum over causes of |estimated - true| partition, full
#   score   100 x (1 - error / mean |truth| in full), at least 0, by population
#           size; then plain means. overall = mean of the three
#   truth   own target of each method (35c) in both readings; and that of H for all
#   curves  only for the models that estimate them (separate fits = H, G, fixed-age;
#           joint; joint age x period; age x cohort): share of the variation of the
#           planted curve recovered, 1 - SSE / SST, by dimension; and the two sums
#           of slopes that the data identify
# smoothing by REML in every data set. this takes most of the time (15-20 s a
#         data set); starting it from the plain fits is faster but moves the result
# run     Rscript code/43_artificial_causes.R check
#         Rscript code/43_artificial_causes.R sim [workers] [worlds] [folder]
#         finished worlds are kept in folder and not run again: more worlds can be
#         added later. fewer than 50 worlds: a trial, not saved
#         Rscript code/43_artificial_causes.R weights     (a minute, no fits)
#         symmetric weights of H for the saved worlds: the deaths are drawn again from
#         the same seeds; the weights of 1946-1964 must come out as they were saved
# output  data_inter/artificial_sim.rds   (scored and drawn by 43b)
#         output/tables/artificial_weights.csv   (from weights; read by 43b)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); options(width = 200)
load_all <- function() {
  for (f in c("00_setup", "apc_functions", "decomp_functions", "refine_functions", "joint_functions", "index_functions", "method_functions")) source(paste0("code/", f, ".R"))
  data.table::setDTthreads(1)
  # no change of coding here: no step in any method
  step_cols <<- function(age, year, y0) matrix(0, length(age), 0)
}
load_all()
args <- commandArgs(TRUE); mode <- args[1]; stopifnot(mode %in% c("check", "sim", "weights"))
K <- 5L; ages <- seq(22, 77, 5); years <- 1979:2019; cohorts <- 1902:1997; steps <- c("linear", "ageper", "full"); sizes <- c(large = 50e6, small = 5e6)

# ---- one world: parameters and curves of the five causes ---------------------------
shape <- function(x, type, m, s) switch(type,
  bump = exp(-(x - m)^2 / (2 * s^2)), step = plogis((x - m) / (s / 2)), kink = pmax(x - m, 0), wave = sin(2 * pi * (x - m) / (6 * s)),
  block = 1 * (abs(x - m) <= s), decay = ifelse(x > m - s, (x - m + s) / s * exp(1 - (x - m + s) / s), 0))
curve_of <- function(x, type, m, s, size) { v <- detrend(x, shape(x, type, m, s)); size * v / sqrt(mean(v^2)) }           # size = signed SD
draw_world <- function(w) {
  if (w == 0) {                                              # fixed example
    par <- data.table(cause = 1:K, share = c(.40, .15, .08, .12, .25), alpha = c(.105, .13, .02, .03, .09), pi = c(-.025, -.010, .005, -.015, -.005), gamma = c(-.005, .015, .010, -.005, 0),
      A_type = c("kink", "step", "bump", "bump", "wave"), A_m = c(60, 50, 35, 27, 45), A_s = c(8, 8, 8, 7, 10), A_size = c(.12, .25, .45, .30, .10),
      P_type = c("step", "kink", "decay", "wave", "bump"), P_m = c(2003, 1995, 1994, 1990, 2008), P_s = c(3, 3, 4, 5, 4), P_size = c(-.05, .05, .20, .08, .06),
      C_type = c("kink", "bump", "decay", "step", "wave"), C_m = c(1950, 1948, 1960, 1965, 1945), C_s = c(8, 9, 9, 6, 9), C_size = c(.08, .25, .30, .15, .05))
  } else {
    set.seed(410000 + w); u <- function(lo, hi) runif(K, lo, hi); sg <- function() sample(c(-1, 1), K, TRUE); ty <- c("bump", "step", "kink", "wave", "block", "decay"); sh <- rexp(K)
    par <- data.table(cause = 1:K, share = .03 + .85 * sh / sum(sh), alpha = u(.02, .14), pi = u(-.035, .015), gamma = u(-.02, .02),
      A_type = sample(setdiff(ty, "block"), K, TRUE), A_m = u(30, 70), A_s = u(6, 12), A_size = sg() * u(.10, .40),
      P_type = sample(ty, K, TRUE), P_m = u(1986, 2012), P_s = u(3, 7), P_size = sg() * u(.03, .15),
      C_type = sample(ty, K, TRUE), C_m = u(1925, 1980), C_s = u(5, 13), C_size = sg() * u(.05, .35))
  }
  cv <- function(x, d) sapply(1:K, function(k) curve_of(x, par[[paste0(d, "_type")]][k], par[[paste0(d, "_m")]][k], par[[paste0(d, "_s")]][k], par[[paste0(d, "_size")]][k]))
  list(par = par, A = cv(ages, "A"), P = cv(years, "P"), C = cv(cohorts, "C"))
}
cells <- function(N) { d <- CJ(year = years, age = ages); s <- exp(-.012 * (ages - 20)); d[, pop := N * (s / sum(s))[match(age, ages)] * exp(.004 * (year - 1999))][] }
# expected deaths (cells x causes) of one step; base: the same without C_k
deaths_of <- function(wd, d, step) {
  p <- wd$par; co <- d$year - d$age; lin <- sapply(1:K, function(k) p$alpha[k] * (d$age - 50) + p$pi[k] * (d$year - 1999) + p$gamma[k] * (co - 1955))
  lev <- log(p$share * .0075 * sum(d$pop) / colSums(d$pop * exp(lin)))                                        # share of deaths, 7.5 per 1000 in all
  eta <- lin + rep(lev, each = nrow(d)) + log(d$pop); if (step != "linear") eta <- eta + wd$A[match(d$age, ages), ] + wd$P[match(d$year, years), ]
  list(base = exp(eta), M = if (step == "full") exp(eta + wd$C[match(co, cohorts), ]) else exp(eta), co = co)
}
noise_W <- function(size) {                                  # variances of 24, Pearson scale; causes slightly correlated
  v <- if (size == "large") c(1, 5, 1.5) else c(1, .5, .15); r <- c(0, .12, .12); W <- array(0, c(K, K, 3)); for (j in 1:3) W[, , j] <- v[j] * ((1 - r[j]) * diag(K) + r[j]); W
}
# true contributions by cause to the penalty, for the target of each method (as 35c)
truth_of <- function(wd, m, d, step, planted, xs = index_xs) {
  con <- index_contrast(xs); L <- cbind(1, xs - 1955, (xs - 1955)^2); conq <- as.vector(con %*% (diag(length(xs)) - L %*% solve(crossprod(L), t(L)))); C <- (step == "full") * detrend_matrix(xs) %*% wd$C[match(xs, cohorts), ]
  if (planted) C <- C + (xs - 1955) %o% wd$par$gamma
  w <- index_weights(m$M, m$co %in% 1946:1964); k <- kappa_of(cohort_sums(m$M, m$co, xs), C); u <- d$age >= 30 & d$age < 60
  S <- colSums(apply(m$base[u, ] / d$pop[u], 2, function(r) tapply(r, d$age[u], mean)) * as.vector(tapply(d$pop[u], d$age[u], sum)))
  data.table(cause = 1:K, w = w, H = w * as.vector(con %*% C), G = as.vector(con %*% k), fixed_age = as.vector(con %*% kappa_of(rep(1, length(xs)) %o% S * exp(C), C)), improvement = as.vector(conq %*% k))
}
# curves of a model: B coefficients (parameters x causes), blk their blocks
dims <- c("A", "P", "C")
curves_of <- function(B, blk, ds, d) {
  UP <- ds$X$P[match(years, d$year), ]; a <- B[blk == "A", ]; sl <- apply(a, 2, function(v) coef(lm(v ~ ages))[2])
  list(A = apply(a, 2, function(v) detrend(ages, v)), P = UP %*% B[blk == "P", ], C = detrend_matrix(index_xs) %*% ds$UC[match(index_xs, cohorts), ] %*% B[blk == "C", ], age_slope = sl, drift = B[blk == "d", ])
}
true_curves <- function(wd, step) {
  on <- step != "linear"; g <- wd$par
  list(A = on * wd$A, P = on * wd$P, C = (step == "full") * detrend_matrix(index_xs) %*% wd$C[match(index_xs, cohorts), ], age_slope = g$alpha - g$gamma, drift = g$pi + g$gamma)
}
setup_of <- function(Y, d) {
  sp <- apc_spec(data.table(age = d$age, year = d$year, deaths = rowSums(Y), pop = d$pop), age_basis = "factor")
  method_setup(Y, d, cohorts, NULL, detrended_basis(sp$cohort_grid, sp$cohort_knots), sp$cohort_grid)
}
fits_of <- function(m, s) list(separate = list(B = m$b, blk = s$ds$blk), joint = list(B = m$B$joint, blk = rep(names(s$z$joint$X), vapply(s$z$joint$X, ncol, 1))),
  joint_ap = list(B = m$B$joint_ap, blk = rep(names(s$z$joint_ap$X), vapply(s$z$joint_ap$X, ncol, 1))), age_cohort = list(B = m$B$age_cohort, blk = rep(names(s$z$age_cohort$X), vapply(s$z$age_cohort$X, ncol, 1))))

noise_of <- function(w, size, d) { set.seed(420000 + 10 * w + (size == "small")); draw_errors(noise_W(size), d$year, d$age, 1)[, , 1] }
one_world <- function(w, size) {
  wd <- draw_world(w); d <- cells(sizes[[size]]); E <- noise_of(w, size, d); id <- data.table(world = w, size = size); out <- list(); t0 <- Sys.time()
  for (st in steps) {                                        # the same noise in the three steps
    m <- deaths_of(wd, d, st); Y <- pmax(round(m$M + sqrt(m$M) * E), 0); s <- setup_of(Y, d); r <- all_methods(Y, s, coda_tol = 2e-5); pt <- cbind(r$part, r$share); tc <- true_curves(wd, st); ii <- cbind(id, step = st)
    out$truth[[st]] <- cbind(ii, rbind(cbind(reading = "planted", truth_of(wd, m, d, st, TRUE)), cbind(reading = "period", truth_of(wd, m, d, st, FALSE))))
    out$total[[st]] <- cbind(ii, method = names(r$total), est = unname(r$total), conv = r$conv)
    out$causes[[st]] <- cbind(ii, method = rep(colnames(pt), each = K), cause = 1:K, w = r$w, part = as.vector(pt))
    f <- fits_of(r, s)
    for (n in names(f)) {
      e <- curves_of(f[[n]]$B, f[[n]]$blk, s$ds, d)
      out$curves[[paste(st, n)]] <- cbind(ii, model = n, rbindlist(lapply(dims, function(q) data.table(dim = q, cause = 1:K, sse = colSums((e[[q]] - tc[[q]])^2), sst = colSums(tc[[q]]^2), n = nrow(tc[[q]])))))
      out$slopes[[paste(st, n)]] <- cbind(ii, model = n, cause = 1:K, wd$par[, .(alpha, pi, gamma)], age_est = unname(e$age_slope), age_true = tc$age_slope, drift_est = unname(e$drift), drift_true = tc$drift)
      if (w == 0) out$example[[paste(st, n)]] <- cbind(ii, model = n, rbindlist(lapply(dims, function(q) data.table(dim = q, cause = rep(1:K, each = nrow(tc[[q]])), x = list(A = ages, P = years, C = index_xs)[[q]], est = as.vector(e[[q]]), true = as.vector(tc[[q]])))))
    }
  }
  out <- lapply(out, rbindlist); out$time <- cbind(id, sec = as.numeric(difftime(Sys.time(), t0, units = "secs"))); out
}

if (mode == "weights") {
  h_sym <- TRUE; o <- readRDS("data_inter/artificial_sim.rds"); jobs <- unique(o$truth[, .(world, size)]); id <- c("world", "size", "step", "cause")
  # true: from the expected deaths; est: from the simulated deaths, as each method saw them
  z <- rbindlist(Map(function(w, size) { wd <- draw_world(w); d <- cells(sizes[[size]]); E <- noise_of(w, size, d); rbindlist(lapply(steps, function(st) {
    m <- deaths_of(wd, d, st); Y <- pmax(round(m$M + sqrt(m$M) * E), 0); data.table(world = w, size = size, step = st, cause = 1:K, old_true = index_weights(m$M, m$co %in% 1946:1964), old_est = index_weights(Y, m$co %in% 1946:1964), true = h_weights(m$M, m$co), est = h_weights(Y, m$co)) })) }, jobs$world, jobs$size))
  a <- z[unique(o$truth[, c(id, "w"), with = FALSE]), on = id]; b <- z[unique(o$causes[, c(id, "w"), with = FALSE]), on = id]; say("data sets:", nrow(z) / K, "| largest difference with the saved weights of 1946-1964: true", signif(a[, max(abs(old_true - w))], 2), "estimated", signif(b[, max(abs(old_est - w))], 2))
  stopifnot(!anyNA(a), !anyNA(b), nrow(a) == nrow(z), nrow(b) == nrow(z), a[, max(abs(old_true - w))] < 1e-9, b[, max(abs(old_est - w))] < 1e-9); fwrite(z, "output/tables/artificial_weights.csv"); say("saved")
} else if (mode == "check") {
  wd <- draw_world(0); d <- cells(sizes[["large"]]); m <- deaths_of(wd, d, "full")
  say("deaths a year:", round(sum(m$M) / length(years)), "| shares:", paste(round(100 * colSums(m$M) / sum(m$M)), collapse = " "))
  # 1 the deaths do not tell the two readings apart
  w2 <- copy(wd$par)[, `:=`(alpha = alpha - gamma, pi = pi + gamma, gamma = 0)]; m2 <- deaths_of(modifyList(wd, list(par = w2)), d, "full"); say("1 same deaths with gamma = 0, largest relative difference:", signif(max(abs(m2$M / m$M - 1)), 2)); stopifnot(max(abs(m2$M / m$M - 1)) < 1e-9)
  # 2 the truth of H does not change with the reading, that of G does
  a <- truth_of(wd, m, d, "full", TRUE); b <- truth_of(wd, m, d, "full", FALSE); say("2 truth x 100, planted and period"); print(100 * rbind(a[, lapply(.SD, sum), .SDcols = 3:6], b[, lapply(.SD, sum), .SDcols = 3:6])); stopifnot(abs(sum(a$H - b$H)) < 1e-10)
  # 3 no curvature, all trend in period: every truth is 0
  z <- truth_of(wd, deaths_of(wd, d, "ageper"), d, "ageper", FALSE); stopifnot(max(abs(z[, .(H, G, fixed_age, improvement)])) < 1e-10); say("3 truths without cohort curvature are 0")
  # 4 without noise and almost no smoothing, the planted curves and slopes come back
  ds <- index_design(d, cohorts); tc <- true_curves(wd, "full"); B <- sapply(1:K, function(k) index_fit(m$M[, k], d, ds, list(P = 1e-3, C = 1e-3), c(log(tapply(m$M[, k], d$age, sum) / tapply(d$pop, d$age, sum)), rep(0, ncol(ds$Xm) - length(ages))), light = TRUE)$coef); e <- curves_of(B, ds$blk, ds, d)
  say("4 no noise: share of each planted curve recovered"); print(round(sapply(dims, function(q) 1 - colSums((e[[q]] - tc[[q]])^2) / colSums(tc[[q]]^2)), 4)); say("  largest error of the slopes a year:", signif(max(abs(e$age_slope - tc$age_slope), abs(e$drift - tc$drift)), 2))
  est <- index_weights(m$M, m$co %in% 1946:1964) * as.vector(index_contrast(index_xs) %*% e$C); say("  H x 100 by cause, estimated and true"); print(round(100 * rbind(est, true = a$H), 2)); stopifnot(max(abs(est - a$H)) < .005)
  # 5 one data set, all methods
  o <- one_world(0, "large"); say("5 one data set of the example,", round(o$time$sec), "seconds; penalty x 100"); print(dcast(o$total, factor(method, unique(method)) ~ factor(step, steps), value.var = "est", fun.aggregate = function(v) round(100 * v, 1))); print(o$truth[, lapply(.SD, function(v) round(100 * sum(v), 1)), by = .(step, reading), .SDcols = c("H", "G", "fixed_age", "improvement")]); say("all converged:", all(o$total$conv))
} else {
  nw <- if (length(args) > 1) as.integer(args[2]) else 6L; nworld <- if (length(args) > 2) as.integer(args[3]) else 60L; parts <- if (length(args) > 3) args[4] else tempfile("parts"); dir.create(parts, FALSE, TRUE); file <- if (nworld < 50) tempfile(fileext = ".rds") else "data_inter/artificial_sim.rds"
  jobs <- CJ(w = 0:nworld, size = names(sizes), sorted = FALSE); t0 <- Sys.time(); cl <- parallel::makeCluster(nw); on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, setdiff(ls(), c("cl", "jobs", "t0"))); invisible(parallel::clusterEvalQ(cl, { tools::psnice(value = 10); load_all(); NULL }))
  # a world that fails is reported, not dropped in silence
  one_job <- function(w, size) { f <- file.path(parts, sprintf("w%03d_%s.rds", w, size)); if (file.exists(f)) return(readRDS(f)); tryCatch({ o <- one_world(w, size); saveRDS(o, f); o }, error = function(e) paste(w, size, conditionMessage(e))) }
  out <- parallel::clusterMap(cl, one_job, jobs$w, jobs$size, .scheduling = "dynamic")
  bad <- vapply(out, is.character, NA); if (any(bad)) { say("FAILED:", sum(bad)); print(unlist(out[bad])) }; out <- out[!bad]
  out <- lapply(setNames(nm = c("truth", "total", "causes", "curves", "slopes", "example", "time")), function(n) rbindlist(lapply(out, `[[`, n)))
  say("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "| data sets:", nrow(unique(out$total[, .(world, size, step)])), "| not converged:", nrow(unique(out$total[conv == FALSE, .(world, size, step)])), "| seconds a job:", round(mean(out$time$sec), 1)); saveRDS(out, file); say("saved", file)
}

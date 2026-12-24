# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35b. Every method on the same real data, cohorts and design
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# contrast of 33: cohorts 1946-1964 against 1925-1943 and 1967-1985, ages 20-79,
# evenly spaced penalised splines, step at the change to ICD-10 (index_design)
#   H, G, allcause   as 33 (checked against its tables)
#   fixed_age        G with the cause weights of ages 30-59 in every cohort (25)
#   joint            causes estimated together, tied to all-cause deaths (27,
#                    kappa = 1), after Camarda, Eilers & Gampe (2016); read as G
#   joint_ap         the same plus a smooth age x period surface per cause
#   age_cohort       the same with an age x cohort surface, counted as cohort (29)
# on another scale, not comparable in size:
#   improvement      split of improvement rates, Villegas et al. (30). a quadratic
#                    cohort trend is not identified, so it is removed; H_quad is
#                    H with the same trend removed
#   apci             APC-I of Luo & Hodges on all-cause log rates: mean age x
#                    period interaction (effect coding) along each cohort
#   coda             compositional: log ratios between causes only, so no
#                    all-cause effect. logit model of the cause shares of each
#                    cell with the APC design of H; cell totals are conditioned
#                    on, so zero counts need no replacement. the mean structure is
#                    that of the Dirichlet APC of Graziani & Nigri (2026).
#                    reported against the average cause with the weights w of H:
#                    e_k - sum_j w_j e_j, free of the reference group. if the
#                    cause models hold, this is C_k - H: CoDA sees which causes
#                    stand out, H is the part it cannot see
#       coda_clr     check: classical CoDA, 0.5 added to every count, centred log
#                    ratios, least squares with the same design, unpenalised
# not possible on this contrast: band fits (26; no band sees both groups of
#   neighbours) and the cohort rates at ages 35-54 of Acosta et al. (2020;
#   cohorts 1925-1943 reach those ages before the data start). not run: Cairns
# SE     error structure of 24 on the fits of H, passed through each estimator,
#        smoothing fixed; G-type measures given cause trends in period. none for coda
# run    Rscript code/35b_all_methods_contrast.R [workers] [countries]   (after 33)
#        countries, e.g. japan,hungary: only those are run, the other rows of the
#        tables are kept. one seed per population, so the result is the same
# output output/tables/methods_{contrast,causes,coda}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R")
args <- commandArgs(TRUE); nw <- if (length(args)) as.integer(args[1]) else 2L; options(width = 230)
cs <- setdiff(who_causes, "covid"); nd <- 200
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
# improvement rates of 30, with the ICD-10 step as a jump in one year's change
apci_split <- function(Y, d, B, grid, xs, y0) {
  D <- rowSums(Y); j <- match(paste(d$age, d$year - 1), paste(d$age, d$year)); i <- which(!is.na(j)); j <- j[i]
  s <- D[i] + D[j]; e <- (d$pop[i] - d$pop[j]) / (d$pop[i] + d$pop[j]); im <- 2 * ((Y[j, , drop = FALSE] - Y[i, , drop = FALSE]) / s + (Y[j, , drop = FALSE] + Y[i, , drop = FALSE]) / s * e)
  co <- d$year[i] - d$age[i]; dB <- -(B[match(co, grid), ] - B[match(co - 1, grid), ])
  X <- cbind(model.matrix(~ factor(d$age[i]) + factor(d$year[i])), step_cols(d$age[i], d$year[i], y0) - step_cols(d$age[i], d$year[i] - 1, y0), dB); b <- as.matrix(lm.wfit(X, im, s)$coefficients); b[is.na(b)] <- 0
  B[match(xs, grid), ] %*% b[ncol(X) - ncol(B):1 + 1, , drop = FALSE]
}
one_pop <- function(ct, sx) {
  source("code/joint_functions.R"); source("code/index_functions.R"); set.seed(1946 + match(paste(ct, sx), outer(c("m", "f"), who_index_ctrys, function(s, k) paste(k, s)))); xs <- index_xs; key <- paste(ct, sx, cs, sep = "|"); fk <- fits[key]; f0 <- fits[[paste(ct, sx, "all", sep = "|")]]; d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; y0 <- icd10[country == ct, y0]; K <- length(cs)
  Y <- sapply(fk, function(f) f$data$deaths); ya <- rowSums(Y); con <- index_contrast(xs); Dt <- detrend_matrix(xs); ix <- match(xs, grid); res <- list(); cau <- list()
  add <- function(m, part, se = NA_real_, conv = TRUE) { res[[m]] <<- data.table(country = ct, sex = sx, method = m, est = sum(part), se = se, conv = conv); if (length(part) == K) cau[[m]] <<- data.table(country = ct, sex = sx, method = m, cause = cs, est = as.vector(part)) }
  # fits of 33: H, G, fixed-age G, all-cause model
  ds <- index_design(d, grid, y0); R <- lapply(seq_len(K), function(j) reml_fit(Y[, j], d$pop, ds)); M <- setNames(lapply(seq_len(K), function(j) index_fit(Y[, j], d, ds, R[[j]]$sp, R[[j]]$b)), key); ok <- all(vapply(M, `[[`, NA, "converged"))
  V <- joint_cohort_vcov(M, ct, sx, cs); w <- index_weights(Y, co %in% 1946:1964); L <- cbind(1, xs - 1955, (xs - 1955)^2); Q2 <- diag(length(xs)) - L %*% solve(crossprod(L), t(L)); h <- index_est(M, w, rbind(con, con %*% Q2), V)
  add("H", h$part[1, ], h$se[1], ok); add("H_quad", h$part[2, ], h$se[2], ok)
  C <- Dt %*% sapply(M, curv); D <- cohort_sums(sapply(M, function(f) f$data$fitted), co, xs); Z <- psd_root(V$V) %*% matrix(rnorm(length(V$idx) * nd), length(V$idx)); dC <- lapply(seq_len(K), function(j) Dt %*% M[[j]]$bases$C[ix, ] %*% Z[V$idx == j, ])
  G_part <- function(C, D) as.vector(con %*% kappa_of(D, C)); at <- function(dC, i) sapply(dC, function(z) z[, i]); G_se <- function(f, C, dC) sd(vapply(seq_len(nd), function(i) sum(f(C + at(dC, i))), 1))
  add("G", G_part(C, D), G_se(function(z) G_part(z, D), C, dC), ok)
  S <- vapply(M, function(f) { q <- f$data[, .(age, pop, m0 = fitted / pop * exp(-curv(f, year - age)))][age >= 30 & age < 60, .(m0 = mean(m0), N = sum(pop)), by = age]; q[, sum(m0 * N)] }, 1); fx <- function(C) G_part(C, rep(1, length(xs)) %o% S * exp(C))
  add("fixed_age", fx(C), G_se(fx, C, dC), ok)
  ra <- reml_fit(ya, d$pop, ds); fa <- index_fit(ya, d, ds, ra$sp, ra$b); Va <- joint_cohort_vcov(setNames(list(fa), paste(ct, sx, "all", sep = "|")), ct, sx, "all"); l <- con %*% fa$bases$C[ix, ]
  add("allcause", sum(con * curv(fa)), sqrt(as.vector(l %*% Va$V %*% t(l))), fa$converged)
  # joint models
  E <- draw_errors(V$W, d$year, d$age, nd); U <- Dt %*% ds$UC[ix, ]
  surf <- function(v) { Ba <- ns(d$age, df = if (v == "ap") 5 else 4); Bp <- if (v == "ap") ns(d$year, df = 7) else ns(co, df = 8); s <- svd(qr.resid(qr(ds$Xm), do.call(cbind, lapply(seq_len(ncol(Ba)), function(j) Ba[, j] * Bp)))); k <- s$d > 1e-6 * s$d[1]; z <- ds; z$X$S <- s$u[, k]; z$pen$S <- diag(sum(k)); z }
  for (m in c("joint", "joint_ap", "age_cohort")) {
    z <- switch(m, joint = ds, joint_ap = surf("ap"), age_cohort = surf("ac")); r <- if (m == "joint") R else lapply(seq_len(K), function(j) reml_fit(Y[, j], d$pop, z))
    f <- joint_fit(Y, d$pop, z, lapply(r, `[[`, "sp"), vapply(r, `[[`, 1, "phi"), fa$phi, 1, sapply(r, `[[`, "b")); Dj <- cohort_sums(f$M, co, xs); Cj <- U %*% f$B[f$blk == "C", ]
    if (m != "age_cohort") add(m, G_part(Cj, Dj), G_se(function(q) G_part(q, Dj), Cj, lapply(f$draw_C(E), function(q) U %*% q)), f$conv)
    else {                                                                    # cohort effect of a cell: C(c) + S(a, c)
      Zc <- U[match(co, xs), ]; Zc[is.na(Zc)] <- 0; Zc <- cbind(Zc, z$X$S); Hc <- Zc %*% f$B[f$blk %in% c("C", "S"), ]; sp <- function(Hc) { D0 <- cohort_sums(f$M * exp(-Hc), co, xs); g <- log(rowSums(Dj) / rowSums(D0)); as.vector(con %*% ((Dj - D0) / ifelse(abs(g) > 1e-12, (rowSums(Dj) - rowSums(D0)) / g, rowSums(Dj)))) }
      dH <- lapply(f$draw_C(E, c("C", "S")), function(q) Zc %*% q); add(m, sp(Hc), sd(vapply(seq_len(nd), function(i) sum(sp(Hc + at(dH, i))), 1)), f$conv)
    }
  }
  # improvement rates; APC-I
  B <- f0$bases$C; gi <- f0$spec$cohort_grid; im <- function(Y) as.vector(con %*% Q2 %*% apci_split(Y, d, B, gi, xs, y0)); mu <- sapply(M, function(f) f$data$fitted)
  stopifnot(abs(sum(im(Y)) - im(cbind(ya))) < 1e-8); add("improvement", im(Y), sd(vapply(seq_len(nd), function(i) sum(im(pmax(mu + sqrt(mu) * E[, , i], 0))), 1)))
  ag <- match(d$age, sort(unique(d$age))); yr <- match(d$year, sort(unique(d$year))); stopifnot(nrow(d) == max(ag) * max(yr)); ctr <- function(v) v - ave(v, ag) - ave(v, yr) + mean(v)
  l <- con[match(co, xs)] / ave(co, co, FUN = length); l[is.na(l)] <- 0; l <- ctr(l); lm <- l / sqrt(fa$data$fitted)       # double centring is symmetric
  add("apci", sum(l * log(ya / d$pop)), sqrt(sum(mapply(function(Tc, v) v * sum(lm * (Tc %*% lm)), error_components(d$year, d$age), as.vector(Va$W)))))
  # CoDA: cell effects o make the fitted causes add up to the deaths of each cell
  ck <- as.vector(con %*% sapply(M, curv)); own <- ck - sum(w * ck); Fc <- M; dd <- copy(d); e <- own; it <- 0
  repeat { it <- it + 1; dd[, pop := ya / rowSums(sapply(Fc, function(f) f$data$fitted / f$data$pop))]; Fc <- lapply(seq_len(K), function(j) index_fit(Y[, j], dd, ds, R[[j]]$sp, Fc[[j]]$coef, light = TRUE)); e1 <- as.vector(con %*% sapply(Fc, curv)); e1 <- e1 - sum(w * e1); gap <- max(abs(w * (e1 - e))); e <- e1; if (gap < 1e-6 || it == 300) break }
  lr <- log(Y + .5); lr <- lr - as.vector(lr %*% w); b <- lm.wfit(ds$Xm, lr, ya)$coefficients; b[is.na(b)] <- 0; clr <- as.vector(con %*% ds$UC[ix, ] %*% b[ds$blk == "C", ]); stopifnot(abs(sum(w * clr)) < 1e-8, abs(sum(w * e)) < 1e-10)
  list(res = rbindlist(res), cau = rbindlist(cau), coda = data.table(country = ct, sex = sx, cause = cs, w = w, coda = e, coda_clr = clr, causes_minus_H = own, it = it, gap = gap))
}
only <- if (length(args) > 1) strsplit(args[2], ",")[[1]] else who_index_ctrys; stopifnot(only %in% who_index_ctrys); pops <- CJ(country = only, sex = c("m", "f"), sorted = FALSE)
t0 <- Sys.time(); out <- par_pops(pops, one_pop, nw = nw, export = c("cs", "nd", "icd10", "apci_split")); say("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)); b <- function(n) rbindlist(lapply(out, `[[`, n)); res <- b("res"); cau <- b("cau"); coda <- b("coda")
# the first three must reproduce 33
chk <- merge(dcast(res, country + sex ~ method, value.var = "est"), merge(fread("output/tables/refine_H_main.csv")[version == "main", .(country, sex, H33 = est)], fread("output/tables/refine_H_G.csv")[, .(country, sex, G33 = period, a33 = allcause)]), by = c("country", "sex"))
stopifnot(nrow(chk) == nrow(pops)); say("largest difference from 33: H, G, all-cause", paste(signif(chk[, c(max(abs(H - H33)), max(abs(G - G33)), max(abs(allcause - a33)))], 2), collapse = " ")); stopifnot(chk[, max(abs(H - H33), abs(G - G33), abs(allcause - a33))] < 1e-6)
say("not converged:", res[conv == FALSE, paste(country, sex, method, collapse = "; ")], "| CoDA, iterations and last change:", coda[, max(it)], signif(coda[, max(gap)], 2))
keep <- function(n, new) { f <- paste0("output/tables/methods_", n, ".csv"); if (length(args) > 1 && file.exists(f)) new <- rbind(fread(f)[!country %in% only], new); new <- new[order(match(country, who_index_ctrys), sex == "f")]; fwrite(new, f); new }
res <- keep("contrast", res); cau <- keep("causes", cau); coda <- keep("coda", coda)
say("contrast (log points x 100), SE"); print(dcast(res, country + sex ~ factor(method, unique(method)), value.var = "est", fun.aggregate = function(v) round(100 * v[1], 1))); print(dcast(res, country + sex ~ factor(method, unique(method)), value.var = "se", fun.aggregate = function(v) round(100 * v[1], 1)))
say("CoDA against C_k - H over causes and populations, weighted by w: correlation", coda[, round(cov.wt(cbind(coda, causes_minus_H), w, cor = TRUE)$cor[1, 2], 3)], "| classical CoDA against CoDA", coda[, round(cov.wt(cbind(coda, coda_clr), w, cor = TRUE)$cor[1, 2], 3)])

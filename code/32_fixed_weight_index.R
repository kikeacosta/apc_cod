# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 32. A cohort measure that does not depend on where the drifts go
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# G weights the cause curvatures by shares that change over cohorts, so the
#   unidentified line of each cause, a_k + b_k c, does not cancel (31). With
#   weights w_k that are the same for every cohort
#     H(c) = sum_k w_k C_k(c)
#   the lines add up to one line and detrending removes it: H needs no
#   assumption on the drifts, adds up over causes, and is zero when no cause
#   has a curvature. exp(H) is a weighted geometric mean of the cause-specific
#   cohort ratios; it is NOT the ratio of all-cause deaths, and it depends on w
# weights boom    deaths of cohorts 1946-1964 themselves (main)
#         all     all deaths at ages 20-79; a30_59 all deaths at ages 30-59
# contrast as in 31: cohorts 1946-1964 minus the mean of 1925-1943 and
#         1967-1985. SE from the joint errors of 24, weights held fixed
# simulation as in 28 and 29: US and Spanish men, all cause cohort curvatures
#         removed, a bump at 1956 planted (or none, or the trap: overdose and
#         other external rise after 2000 at ages 20-49 only), 30 data sets.
#         where the base drifts go cannot be seen in the deaths: H has one
#         truth, G one per choice (shown: all drift in the period / in cohorts)
# run     Rscript code/32_fixed_weight_index.R    (after 14, 31)
# output  output/tables/refine_index{,_causes,_sim}.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R")
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995
ctr <- ((xs %in% 1946:1964) - ((xs %in% 1925:1943) + (xs %in% 1967:1985)) / 2) / 19
one_pop <- function(ct, sx) {
  source("code/joint_functions.R"); fk <- lapply(cs, function(k) fits[[paste(ct, sx, k, sep = "|")]]); d <- fk[[1]]$data; co <- d$year - d$age
  Y <- sapply(fk, function(f) f$data$deaths); Bc <- lapply(fk, function(f) f$bases$C[match(xs, f$spec$cohort_grid), ]); C <- sapply(seq_along(fk), function(j) Bc[[j]] %*% fk[[j]]$coef[fk[[j]]$block == "C"])
  dr <- sapply(fk, function(f) f$coef[f$block == "d"]); V <- joint_cohort_vcov(fits, ct, sx, cs)
  Ws <- list(boom = co >= 1946 & co <= 1964, all = rep(TRUE, nrow(d)), a30_59 = d$age >= 30 & d$age < 60)
  rbindlist(lapply(names(Ws), function(n) { w <- colSums(Y[Ws[[n]], ]); w <- w / sum(w); part <- w * as.vector(ctr %*% C)
    stopifnot(abs(sum(ctr * ((C + outer(xs - 1955, dr) + 1) %*% w)) - sum(part)) < 1e-8)                       # any lines, same answer
    g <- unlist(lapply(seq_along(fk), function(j) w[j] * as.vector(ctr %*% Bc[[j]]))); s <- vapply(seq_along(fk), function(j) { i <- V$idx == j; q <- g[i]; sqrt(max(0, q %*% V$V[i, i] %*% q)) }, 1)
    data.table(country = ct, sex = sx, weights = n, cause = c("total", cs), w = c(1, w), est = c(sum(part), part), se = c(sqrt(as.numeric(g %*% V$V %*% g)), s)) }))
}
out <- rbindlist(par_pops(CJ(country = who_report_ctrys, sex = c("m", "f"), sorted = FALSE), one_pop, nw = 7, export = c("cs", "xs", "ctr")))
fwrite(out[cause == "total"], "output/tables/refine_index.csv"); fwrite(out[cause != "total"], "output/tables/refine_index_causes.csv"); options(width = 220)
say("H, contrast of cohorts 1946-1964 with their neighbours (log points x 100), SE in brackets; G with all drift in the period beside it")
g <- fread("output/tables/refine_stress_contrast.csv")[drift == "period", .(country, sex, G_period = round(100 * est, 1), all_cause_model = round(100 * allcause_model, 1))]
t <- dcast(out[cause == "total", .(country, sex, weights = factor(weights, c("boom", "all", "a30_59")), l = sprintf("%.1f (%.1f)", 100 * est, 100 * se))], country + sex ~ weights, value.var = "l"); print(merge(t, g, by = c("country", "sex")))
say("contributions by cause, boom weights"); print(dcast(out[weights == "boom" & cause != "total"], cause ~ paste(country, sex), value.var = "est", fun.aggregate = function(v) round(100 * v[1], 1)))

# ---- simulation ------------------------------------------------------------------------
one_sim <- function(ct, scen) {
  source("code/joint_functions.R"); fk <- lapply(cs, function(k) fits[[paste(ct, "m", k, sep = "|")]]); d <- fk[[1]]$data; co <- d$year - d$age; grid <- fk[[1]]$spec$cohort_grid; b <- co >= 1946 & co <= 1964
  base <- sapply(fk, function(f) f$data$fitted * exp(-as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(co, f$spec$cohort_grid)])); colnames(base) <- cs
  if (scen == "ageper") for (k in c("overdose", "other_external")) base[, k] <- base[, k] * exp(.5 * plogis((d$year - 2000) / 2) * (d$age < 50))
  bump <- detrend(grid, exp(-(grid - 1956)^2 / 72)); amp <- setNames(rep(0, length(cs)), cs); if (scen == "shared") amp[] <- .1; if (scen == "single") amp["lung_cancer"] <- .5
  C0 <- outer(bump, amp); Mt <- base * exp(C0[match(co, grid), ]); i <- match(xs, grid); dr <- sapply(fk, function(f) { v <- f$coef[f$block == "d"]; if (abs(v) > .2) 0 else v }); dr[cs == "hiv"] <- 0; lin <- outer(xs - 1955, dr)
  hh <- function(D, C) { w <- colSums(D[b, ]); sum(ctr * (C %*% (w / sum(w)))) }; gg <- function(M, C) sum(ctr * rowSums(kappa_of(cohort_sums(M, co, xs), C)))
  E <- draw_errors(joint_cohort_vcov(fits, ct, "m", cs)$W, d$year, d$age, 30)
  rbindlist(lapply(1:30, function(q) { Y <- pmax(Mt + sqrt(Mt) * E[, , q], 0)
    fi <- lapply(seq_along(cs), function(k) { dt <- data.table(age = d$age, year = d$year, deaths = Y[, k], pop = d$pop); suppressWarnings(apc_fit(dt, apc_spec(dt, age_basis = "factor"))) })
    Ch <- sapply(fi, function(f) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(xs, f$spec$cohort_grid)]); M <- sapply(fi, function(f) f$data$fitted)
    data.table(pop = ct, scen = scen, sim = q, method = c("H", "G, drift in period", "G, drift in cohorts"), est = c(hh(Y, Ch), gg(M, Ch), gg(M, Ch + lin)), truth = c(hh(Mt, C0[i, ]), gg(Mt, C0[i, ]), gg(Mt, C0[i, ] + lin))) }))
}
sm <- rbindlist(par_pops(CJ(country = c("usa", "spain"), sex = c("null", "shared", "single", "ageper"), sorted = FALSE), one_sim, nw = 7, export = c("cs", "xs", "ctr"))); fwrite(sm, "output/tables/refine_index_sim.csv")
say("simulation: truth, mean estimate, SD and RMSE of the contrast (log points x 100)")
print(sm[, .(truth = round(100 * mean(truth), 1), mean = round(100 * mean(est), 1), sd = round(100 * sd(est), 1), rmse = round(100 * sqrt(mean((est - truth)^2)), 1)), by = .(pop, scen, method)], nrows = 50)


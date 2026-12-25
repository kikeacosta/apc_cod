# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 35c. Which method recovers a known cohort effect best? A score
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# deaths by cause are simulated from the real fits of 14 with every cohort
# curvature removed; an effect is planted (or not); noise has the error structure
# of 24. all the methods run on the same data sets
# situations with a cohort effect (b = bump around cohort 1956)
#   shared      0.1 b in every cause
#   lung        0.5 b in lung cancer only
#   mixed       HIV 0.6, overdose 0.5, lung cancer 0.2, circulatory -0.1 (x b)
#   ages        only at some ages: HIV, overdose, other external 0.5 b under 50,
#               lung cancer 0.3 b from 50
#   buildup     grows with age, from 0 at 20 to its full size at 60 and on: lung
#               cancer 0.5, liver 0.4, circulatory 0.15 (x b)
#   sharp       mixed, but a block: cohorts 1946-1964 and no others
#   mixed_icd   mixed, with coding jumps at the change to ICD-10 (size: real data)
#   mixed_trend the deaths of mixed, but half of the linear trend of each cause
#               is truly a cohort trend. the data cannot show it: only the truth
#               of the methods that refer to all-cause deaths changes. HIV and
#               drifts over 0.2 a year stay in period, as in 33
# situations without a cohort effect
#   none        nothing
#   none_icd    coding jumps only
#   shock       overdose and other external rise around 2000, under 50 only
#   crisis      circulatory, liver, suicide, other external up to +30 % around
#               1990, ages 40-64 only (as in Hungary)
# shared, lung, mixed, ages, none, none_icd and shock are those of 33. sharp,
# buildup and crisis break the model that H and the others assume
#
# RULES OF THE SCORE, written before the first run (2026-12-24)
# truth   each method is judged by the quantity it aims at:
#           H                          mean log effect by cause, weights w
#           G, joint*, age_cohort,     log ratio of all-cause deaths of a cohort
#           allcause, apci             with and without the effect
#           fixed_age                  the same with the causes of ages 30-59
#           improvement                as G, without a quadratic cohort trend
#         as a check all are also judged by the truth of H, and all by that of G
# size    root mean squared error (RMSE) of the penalty, cohorts 1946-1964
#         against neighbours, in the 8 situations with an effect
# false   the same RMSE in the 4 situations without one
# split   half the sum over causes of |estimated - true| partition (contribution
#         minus share of deaths times total, as in 35), in the 7 situations where
#         causes differ: log points given to the wrong cause
# score   100 x (1 - error / typical size of the true value), at least 0. 100 =
#         perfect, 0 = error as large as a typical true value. typical size: mean |truth|
#         over the situations with an effect (split: mean of half the sum of the
#         |true partition|), of the method's own truth, by population
#         one score per situation and population, then plain means
#         always answering zero does not score 0 (right without an effect, close
#         when it is small): 35d shows it as a reference
# overall mean of size, false and split. only for methods that give all three:
#         allcause and apci have no split, CoDA has no size
# checks  best method in random reweightings of situations and parts; draws of
#         the data sets (bootstrap); lowest score over situations; other truths
# also    share of data sets where the cause that stands out most is the true one
#         (lung, ages, buildup, mixed*); false alarm: |estimate| > 1.96 SD over
#         data sets, SD taken as known, so it shows bias and not whether a
#         method's own standard errors are right
# smoothing is chosen on the first data set of a population and situation and
#         then fixed. one seed for each, so the result does not depend on workers
# run     Rscript code/35c_method_scores.R check [workers]     (after 35b)
#         Rscript code/35c_method_scores.R sim [workers] [data sets] [folder]
#         80 minutes with 2 workers and 20 data sets; finished parts are kept in
#         folder and not run again. fewer than 20 data sets: a trial, not saved
# output  data_inter/methods_sim.rds   (scored and drawn by 35d)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R")
args <- commandArgs(TRUE); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 2L; stopifnot(mode %in% c("check", "sim")); options(width = 230)
nsim <- if (length(args) > 2) as.integer(args[3]) else 20L; raw <- if (nsim < 20) tempfile(fileext = ".rds") else "data_inter/methods_sim.rds"
parts <- if (length(args) > 3) args[4] else tempfile("parts"); dir.create(parts, FALSE, TRUE)      # finished jobs are kept here and not run again
cs <- setdiff(who_causes, "covid"); icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
pops6 <- data.table(country = c("usa", "usa", "spain", "spain", "hungary", "netherlands"), sex = c("m", "f", "m", "f", "m", "f"))
scens <- c("shared", "lung", "mixed", "ages", "buildup", "sharp", "mixed_icd", "none", "none_icd", "shock", "crisis")      # mixed_trend: deaths of mixed
load_functions <- function() for (f in c("joint", "index", "method")) source(paste0("code/", f, "_functions.R"))

if (mode == "check") {                                                       # same numbers as 35b on the real data
  one_real <- function(ct, sx) {
    load_functions(); fk <- fits[paste(ct, sx, cs, sep = "|")]; f0 <- fits[[paste(ct, sx, "all", sep = "|")]]; d <- fk[[1]]$data
    Y <- sapply(fk, function(f) f$data$deaths); y0 <- icd10[country == ct, y0]; m <- all_methods(Y, method_setup(Y, d, fk[[1]]$spec$cohort_grid, y0, f0$bases$C, f0$spec$cohort_grid))
    a <- fread("output/tables/methods_contrast.csv")[country == ct & sex == sx]; b <- fread("output/tables/methods_causes.csv")[country == ct & sex == sx]; e <- fread("output/tables/methods_coda.csv")[country == ct & sex == sx][match(cs, cause)]
    data.table(country = ct, sex = sx, total = max(abs(m$total - a[match(names(m$total), method), est])), causes = max(sapply(split_methods, function(q) max(abs(m$part[, q] - b[method == q][match(cs, cause), est])))), coda = max(abs(m$share - as.matrix(e[, .(coda * w, coda_clr * w)]))))
  }
  chk <- rbindlist(par_pops(pops6[c(1, 5)], one_real, nw = nw, export = c("cs", "icd10", "load_functions"))); say("largest difference from the tables of 35b"); print(chk); stopifnot(chk[, max(total, causes, coda)] < 1e-6)
}

one_job <- function(ct, job) {
  part <- file.path(parts, paste0(ct, "_", job, ".rds")); if (file.exists(part)) return(readRDS(part))
  load_functions(); sx <- substr(job, 1, 1); scen <- substring(job, 3); set.seed(1946 + match(paste(ct, job), paste(jobs$country, jobs$sex))); p <- plant(ct, sx, scen); f0 <- fits[[paste(ct, sx, "all", sep = "|")]]; d <- p$d; id <- data.table(pop = paste(ct, sx, sep = "_"), scen = scen)
  tr <- cbind(id, truth_of(p)); if (scen == "mixed") tr <- rbind(tr, cbind(id[, .(pop, scen = "mixed_trend")], truth_of(p, TRUE)))
  E <- draw_errors(joint_cohort_vcov(fits, ct, sx, cs)$W, d$year, d$age, nsim); s <- NULL; m <- NULL; res <- list(); cau <- list(); t0 <- Sys.time()
  for (i in seq_len(nsim)) {
    Y <- pmax(round(p$M + sqrt(p$M) * E[, , i]), 0); if (is.null(s)) s <- method_setup(Y, d, p$grid, p$y0, f0$bases$C, f0$spec$cohort_grid)
    m <- all_methods(Y, s, m, coda_tol = 2e-5); pt <- cbind(m$part, m$share); res[[i]] <- cbind(id, sim = i, method = names(m$total), est = m$total, conv = m$conv, it = m$it); cau[[i]] <- cbind(id, sim = i, method = rep(colnames(pt), each = length(cs)), cause = cs, w = m$w, part = as.vector(pt))
  }
  o <- list(truth = tr, total = rbindlist(res), causes = rbindlist(cau), time = cbind(id, min = as.numeric(difftime(Sys.time(), t0, units = "mins")))); saveRDS(o, part); o
}
if (mode == "sim") {
  jobs <- if (nsim < 20) CJ(country = "usa", sex = paste0("m_", scens[c(3, 5)]), sorted = FALSE) else rbindlist(lapply(scens, function(z) pops6[, .(country, sex = paste(sex, z, sep = "_"))]))
  t0 <- Sys.time(); out <- par_pops(jobs, one_job, nw = nw, export = c("cs", "icd10", "nsim", "jobs", "parts", "load_functions")); out <- lapply(setNames(nm = names(out[[1]])), function(n) rbindlist(lapply(out, `[[`, n)))
  say("minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "| data sets:", nrow(unique(out$total[, .(pop, scen, sim)])), "| not converged:", nrow(unique(out$total[conv == FALSE, .(pop, scen, sim)])), "| CoDA iterations, most:", out$total[, max(it)]); print(out$time[, .(jobs = .N, mean = round(mean(min), 2), max = round(max(min), 2))])
  saveRDS(out, raw); if (nsim < 20) { print(dcast(out$total, scen + sim ~ factor(method, unique(method)), value.var = "est", fun.aggregate = function(v) round(100 * v, 1))); print(out$truth[, lapply(.SD, function(v) round(100 * sum(v), 1)), by = scen, .SDcols = c("H", "G", "fixed_age", "improvement")]) }
}

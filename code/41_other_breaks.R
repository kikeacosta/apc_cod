# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 41. Do other coding breaks change H in Australia, Hungary and Japan?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# the models have one step, at the change to ICD-10. deaths by finer group show
# other jumps, in several groups in the same year:
#   Australia 1997 (one year before the step) and 2013, Hungary 2005, Japan 2017
# here every cause gets a step (quadratic in age) in those years too, smoothing
# estimated again. weights and contrast as in 33. est: with the extra steps;
# est_main: 33
# run     Rscript code/41_other_breaks.R                      (after 33 real; 3 workers)
#         WHO_CAUSES=fine Rscript code/41_other_breaks.R       (or mech)
#         env H_WEIGHTS=symmetric: the main version since 2026-12-26, suffix "_sym" (00_setup.R)
# output  output/tables/other_breaks{,_fine,_mech}.csv (cause "total" = H, log points)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); options(width = 200)
extra <- list(australia = c(1997, 2013), hungary = 2005, japan = 2017); cs <- setdiff(who_causes, "covid")
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
one <- function(ct, sx) {
  source("code/joint_functions.R"); source("code/index_functions.R"); cs <- Filter(function(k) is_live(fits[[paste(ct, sx, k, sep = "|")]]), cs); key <- paste(ct, sx, cs, sep = "|"); fk <- fits[key]
  d <- fk[[1]]$data; Y <- sapply(fk, function(f) f$data$deaths); ds <- index_design(d, fk[[1]]$spec$cohort_grid, icd10[country == ct, y0])
  for (y in extra[[ct]]) { ds$X$step <- cbind(ds$X$step, step_cols(d$age, d$year, y)) }; ds$Xm <- unname(do.call(cbind, ds$X)); ds$blk <- rep(names(ds$X), vapply(ds$X, ncol, 1))
  M <- setNames(lapply(seq_along(cs), function(j) { r <- reml_fit(Y[, j], d$pop, ds); index_fit(Y[, j], d, ds, r$sp, r$b) }), key)
  v <- index_est(M, h_weights(Y, d$year - d$age), index_contrast(index_xs), joint_cohort_vcov(M, ctry = ct, sx = sx, cs = cs))
  data.table(country = ct, sex = sx, cause = c("total", cs), est = c(v$total, v$part), se = c(v$se, v$part_se), conv = all(vapply(M, `[[`, TRUE, "converged")))
}
r <- rbindlist(par_pops(CJ(country = names(extra), sex = c("m", "f")), one, nw = 3, export = c("cs", "icd10", "extra")))
f <- function(n) fread(paste0("output/tables/refine_H_", n, who_cause_sfx, h_sfx, ".csv"))
b <- rbind(f("main")[version == "main", .(country, sex, cause = "total", est_main = est, se_main = se)], f("causes")[, .(country, sex, cause, est_main = est, se_main = se)])
r <- b[r, on = .(country, sex, cause)]; stopifnot(!anyNA(r$est_main)); fwrite(r, paste0("output/tables/other_breaks", who_cause_sfx, h_sfx, ".csv"))
say("all converged:", r[, all(conv)]); say("H, log points x 100"); print(r[cause == "total", .(country, sex, main = sprintf("%.1f (%.1f)", 100 * est_main, 100 * se_main), extra_steps = sprintf("%.1f (%.1f)", 100 * est, 100 * se))])
say("causes that move by 0.3 or more"); print(r[cause != "total" & abs(est - est_main) >= .003, .(country, sex, cause, main = round(100 * est_main, 1), extra_steps = round(100 * est, 1))])

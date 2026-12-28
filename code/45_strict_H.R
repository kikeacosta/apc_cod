# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 45. A stricter version of H: without its quadratic trend, with intervals
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# H and strict H are two contrasts of the same cohort curves (index_contrast and
# index_strict of index_functions.R). strict H drops what improvement that
# changes steadily with age can produce, and with it part of any real bump:
# it goes beside H, not in its place
# se      as in 33: joint covariance of the cohort coefficients of all causes. 33
#         saves it for the contrast of H only, so its main fits (REML, ICD-10
#         step) are run again here; each cause is fitted once for the three lists.
#         no table is written if H or its se differ from the saved ones
# versions  main; w_all, w_30_59, near: as 33. not done: no_step, old_knots
# lists   16 causes, 12 countries; 38 (_fine) and 42 (_mech), all but Colombia
# groups  the two groupings of 44. with 38 causes COPD, viral hepatitis, ischaemic
#         heart disease and stroke cannot be told apart: circulatory stays whole,
#         respiratory and infectious go to "Other causes"
# run     Rscript code/45_strict_H.R 3        (after 33 for the three lists, and 44; 3 workers, 10 min)
#         Rscript code/45_strict_H.R tables   (only the tables, from the saved covariances)
#         env H_WEIGHTS=symmetric: the main version since 2026-12-26, suffix "_sym" (00_setup.R; 33 with it first)
# output  output/tables/refine_H_strict{,_causes,_groups}.csv, data_inter/H_strict_cov.rds
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); options(width = 200); args <- commandArgs(TRUE); stopifnot(Sys.getenv("WHO_CAUSES") == "", length(args) >= 1)
cov_file <- paste0("data_inter/H_strict_cov", h_sfx, ".rds"); if (length(args) > 2) cov_file <- args[3]   # 2nd and 3rd argument: a trial with some countries, saved elsewhere, no tables
sfx <- c(`16` = "", `38` = "_fine", `42` = "_mech")

if (args[1] != "tables") {
  icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
  F <- lapply(sfx, function(s) readRDS(paste0("data_inter/fits_who", s, ".rds"))); lists <- lapply(F, function(f) setdiff(unique(tstrsplit(names(f), "|", fixed = TRUE)[[3]]), c("all", "covid"))); print(lengths(lists))
  # deaths of every cause of the three lists, once; the same cells and the same deaths where a cause is in several
  one_input <- function(ct, sx) {
    g <- lapply(setNames(nm = Reduce(union, lists)), function(k) { v <- Filter(is_live, lapply(F, function(f) f[[paste(ct, sx, k, sep = "|")]])); if (!length(v)) return(NULL); stopifnot(vapply(v, function(z) max(abs(z$data$deaths - v[[1]]$data$deaths)) < 1e-6, TRUE)); v[[1]] }); g <- Filter(Negate(is.null), g); d <- g[[1]]$data
    stopifnot(vapply(g, function(f) identical(f$data$year, d$year) && identical(f$data$age, d$age) && identical(f$spec$cohort_grid, g[[1]]$spec$cohort_grid), TRUE))
    list(ct = ct, sx = sx, d = d[, .(age, year, pop)], grid = g[[1]]$spec$cohort_grid, y0 = icd10[country == ct, y0], Y = sapply(g, function(f) f$data$deaths), lists = Filter(length, lapply(setNames(nm = names(sfx)), function(l) if (any(startsWith(names(F[[l]]), paste0(ct, "|")))) intersect(lists[[l]], names(g)))))
  }
  pops <- CJ(country = if (length(args) > 1) strsplit(args[2], ",")[[1]] else who_index_ctrys, sex = c("m", "f"), sorted = FALSE); inp <- Map(one_input, pops$country, pops$sex); rm(F); invisible(gc())
  one_pop <- function(z) {
    ct <- z$ct; sx <- z$sx; d <- z$d; xs <- index_xs; co <- d$year - d$age; ds <- index_design(d, z$grid, z$y0)
    M <- lapply(setNames(nm = colnames(z$Y)), function(k) { r <- reml_fit(z$Y[, k], d$pop, ds); index_fit(z$Y[, k], d, ds, r$sp, r$b) }); names(M) <- paste(ct, sx, names(M), sep = "|")
    con <- index_contrast(xs); near <- index_contrast(xs, 1930:1943, 1946:1964, 1967:1980); A <- rbind(H = con, strict = index_strict(con, xs)); An <- rbind(H = near, strict = index_strict(near, xs))
    lapply(z$lists, function(cs) {
      fk <- M[paste(ct, sx, cs, sep = "|")]; Y <- z$Y[, cs]; V <- joint_cohort_vcov(M, ct, sx, cs); w <- list(main = h_weights(Y, co), w_all = index_weights(Y, rep(TRUE, nrow(d))), w_30_59 = index_weights(Y, d$age >= 30 & d$age < 60))
      v <- c(lapply(w, function(u) index_est(fk, u, A, V)), list(near = index_est(fk, h_weights(Y, co, list(lo = 1930:1943, mid = 1946:1964, hi = 1967:1980)), An, V)))
      # covariance between causes, H and strict: L of each cause on its own coefficients
      Lk <- lapply(1:2, function(i) sapply(seq_along(cs), function(j) { l <- numeric(length(V$idx)); q <- which(V$idx == j); l[q] <- v$main$L[i, q]; l })); K <- function(i, j) { k <- t(Lk[[i]]) %*% V$V %*% Lk[[j]]; dimnames(k) <- list(cs, cs); k }
      list(country = ct, sex = sx, cause = cs, w = as.vector(w$main), H = v$main$part[1, ], strict = v$main$part[2, ], V_H = K(1, 1), V_strict = K(2, 2), V_cross = K(1, 2), bad = sum(!vapply(fk, `[[`, TRUE, "converged")),
        tot = rbindlist(lapply(names(v), function(n) data.table(version = n, H = v[[n]]$total[1], H_se = v[[n]]$se[1], strict = v[[n]]$total[2], strict_se = v[[n]]$se[2]))))
    })
  }
  cl <- parallel::makeCluster(as.integer(args[1])); parallel::clusterEvalQ(cl, { source("code/00_setup.R"); for (f in c("apc", "refine", "joint", "index")) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL })
  out <- parallel::clusterApplyLB(cl, inp, one_pop); parallel::stopCluster(cl); saveRDS(lapply(setNames(nm = names(sfx)), function(l) Filter(Negate(is.null), lapply(out, `[[`, l))), cov_file)
}

# ---- tables, after checking H against 33 ---------------------------------------------------
o <- readRDS(cov_file)
id <- function(l, z, x) cbind(list = as.integer(l), country = z$country, sex = z$sex, x)
tot <- rbindlist(lapply(names(o), function(l) rbindlist(lapply(o[[l]], function(z) id(l, z, z$tot))))); cau <- rbindlist(lapply(names(o), function(l) rbindlist(lapply(o[[l]], function(z) id(l, z, data.table(cause = z$cause, w = z$w, H = z$H, H_se = sqrt(diag(z$V_H)), strict = z$strict, strict_se = sqrt(pmax(0, diag(z$V_strict)))))))))
say("fits not converged:", sum(sapply(o, function(l) sum(sapply(l, `[[`, "bad")))))
# the same H and se as 33
old <- rbindlist(lapply(names(sfx), function(l) fread(paste0("output/tables/refine_H_main", sfx[[l]], h_sfx, ".csv"))[, list := as.integer(l)])); a <- old[tot, on = .(list, country, sex, version)]; oldc <- rbindlist(lapply(names(sfx), function(l) fread(paste0("output/tables/refine_H_causes", sfx[[l]], h_sfx, ".csv"))[, list := as.integer(l)]), fill = TRUE); b <- oldc[cau, on = .(list, country, sex, cause)]
say("largest difference from 33, log points x 100: H", signif(100 * a[, max(abs(est - H))], 2), "| se", signif(100 * a[, max(abs(se - H_se))], 2), "| causes", signif(100 * b[, max(abs(est - H))], 2), "| their se", signif(100 * b[, max(abs(se - H_se))], 2))
stopifnot(!anyNA(a$est), !anyNA(b$est), a[, max(abs(est - H), abs(se - H_se))] < 1e-6, abs(cau[, sum(strict), by = .(list, country, sex)]$V1 - tot[version == "main", strict]) < 1e-10)
if (length(args) > 2) { print(tot[version == "main"]); quit(status = 0) }
tot[, p := 2 * pnorm(-abs(strict / strict_se))][, p_holm := p.adjust(p, "holm"), by = .(list, version)]
fwrite(tot, paste0("output/tables/refine_H_strict", h_sfx, ".csv")); fwrite(cau, paste0("output/tables/refine_H_strict_causes", h_sfx, ".csv")); 
f <- function(e, s) sprintf("%.1f (%.1f to %.1f)", 100 * e, 100 * (e - 1.96 * s), 100 * (e + 1.96 * s))
for (l in c(42, 38, 16)) { say(l, "causes: H, strict H and its other versions"); print(cbind(tot[list == l & version == "main"][order(-H), .(country, sex, H = f(H, H_se), strict = f(strict, strict_se), p_holm = signif(p_holm, 2))], dcast(tot[list == l], factor(paste(country, sex), tot[list == l & version == "main"][order(-H), paste(country, sex)]) ~ version, value.var = "strict", fun.aggregate = function(v) round(100 * v[1], 1))[, .(w_all, w_30_59, near)])) }

# ---- the two groupings, for H and strict H -------------------------------------------------
gm <- fread(paste0("output/tables/grouping_map", h_sfx, ".csv"))[, .(cause, mechanism, main)]
gm38 <- rbind(gm[!cause %in% unlist(mech_groups)], data.table(cause = c("circulatory", "respiratory", "infectious"), mechanism = c("Heart, stroke & diabetes", "Other causes", "Other causes"), main = c("Circulatory", "Other causes", "Other causes")))
gr <- rbindlist(lapply(c("38", "42"), function(l) rbindlist(lapply(o[[l]], function(z) rbindlist(lapply(c("mechanism", "main"), function(by) {
  g <- (if (l == "42") gm else gm38)[match(z$cause, cause)][[by]]; stopifnot(!anyNA(g)); S <- outer(sort(unique(g)), g, "==") * 1
  data.table(list = as.integer(l), country = z$country, sex = z$sex, grouping = by, group = sort(unique(g)), H = as.vector(S %*% z$H), H_se = sqrt(rowSums((S %*% z$V_H) * S)), strict = as.vector(S %*% z$strict), strict_se = sqrt(pmax(0, rowSums((S %*% z$V_strict) * S)))) }))))))
k <- gr[, .(H = sum(H), strict = sum(strict)), by = .(list, country, sex, grouping)][fread(paste0("output/tables/refine_H_strict", h_sfx, ".csv"))[version == "main"], on = .(list, country, sex), nomatch = NULL]; stopifnot(k[, max(abs(H - i.H), abs(strict - i.strict))] < 1e-9)
fwrite(gr, paste0("output/tables/refine_H_strict_groups", h_sfx, ".csv")); say("groups written;", nrow(gr), "rows; both groupings add up to H and to strict H")

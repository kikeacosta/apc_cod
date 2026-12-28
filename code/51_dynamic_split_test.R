# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 51. Is the split into causes right for the cohorts selected in 49?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# simulated deaths with KNOWN cohort effects by cause, in the 21 populations with a
# post-war penalty in 49, same causes and cells. each data set goes through the whole
# procedure of 49 (dynamic_functions.R). then its split of H is compared with the true one
# situations
#   fitted    our models as estimated, cohorts included (world of 50)
#   single    our models without cohorts + an effect in one cause, the first of 49 there
#   shared    the same + the same effect in every cause
#   mixed     the same + an effect in the 3 first causes and an opposite one in the largest
#             other cause
#   leecarter, improve, inter, shares: rival backgrounds of 50 + the estimated cohort curves of
#             49. the deaths no longer come from our models. these backgrounds were fitted to
#             the real deaths, so part of a real effect may be in them twice
#   effect of single, shared, mixed: a raised cosine over 17 cohorts around the selected group,
#             log size at the top .3, .1, .3 (opposite -.2)
# truth    w x contrast of the planted curves, w from the expected deaths. lines cancel
# noise    as 50. 5 data sets per population and situation. corrections of the error model as 50
# where    at the true cohorts, and at the cohorts the search selects (band of 49, se_scale), against
#          the truth of those same cohorts
# RULES, written before the first run (2026-12-28)
#   misplaced  half the sum of |estimated - true| over the causes, as a share of the true H: the part
#              of H given to the wrong cause. for shared and mixed as a share of the summed |true| parts
#   the split is called reliable in a situation if misplaced is at most 20 % (median of the data sets),
#   the first cause is right in at least 80 % of them (not asked in shared, where the parts follow the
#   weights) and the 95 % intervals with se_scale hold the true part in at least 90 % of causes
#   the same is reported for the mechanisms of 44
# run      Rscript code/51_dynamic_split_test.R sim [workers] [sets] [situations] [populations]   (after 50; resumes)
#          Rscript code/51_dynamic_split_test.R tables
# output   data_inter/dynamic_split/ (not in git), output/tables/dynamic_split_{summary,causes,populations}.csv
#          figures/dynamic_split_test.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); fs <- c("apc", "decomp", "refine", "joint", "index", "method", "dynamic"); for (f in fs) source(paste0("code/", f, "_functions.R")); options(width = 200)
args <- commandArgs(TRUE); mode <- args[1]; stopifnot(mode %in% c("sim", "tables")); dir0 <- "data_inter/dynamic_null"; dir1 <- "data_inter/dynamic_split"; dir.create(dir1, FALSE)
sits <- c("fitted", "single", "shared", "mixed", "leecarter", "improve", "inter", "shares"); sel <- fread("output/tables/dynamic_selected.csv")[peak > 1940]; setorder(sel, country, sex); stopifnot(!anyDuplicated(sel[, .(country, sex)]))
est <- fread("output/tables/dynamic_causes.csv")[sel[, .(country, sex, peak)], on = .(country, sex, peak)]

# one data set: expected deaths with the planted curves, noise, the method of 49, estimated and true split
one_set <- function(ct, sx, sit, i) {
  part <- file.path(dir1, paste0(paste(ct, sx, sit, i, sep = "_"), ".rds")); if (file.exists(part)) return(NULL)
  p <- readRDS(file.path(dir0, paste0("back_", ct, "_", sx, ".rds"))); z <- p$z; cs <- colnames(z$Y); co <- z$d$year - z$d$age; pk <- sel[country == ct & sex == sx, peak]
  m0 <- mods[[paste(ct, sx)]]; stopifnot(identical(as.integer(m0$xs), as.integer(z$grid)), colnames(m0$b) == cs); C <- m0$UC %*% m0$b; colnames(C) <- cs
  bump <- ifelse(abs(z$grid - pk) < 9, (1 + cos(pi * (z$grid - pk) / 9)) / 2, 0); o <- est[country == ct & sex == sx][order(-H), cause]
  if (sit %in% c("single", "shared", "mixed")) { C[] <- 0; if (sit == "single") C[, o[1]] <- .3 * bump; if (sit == "shared") C[] <- .1 * bump; if (sit == "mixed") { C[, o[1:3]] <- .3 * bump; big <- setdiff(names(sort(-colSums(z$Y))), o[1:3])[1]; C[, big] <- -.2 * bump } }
  world <- if (sit %in% c("single", "shared", "mixed")) "additive" else sit; B <- p$B[[world]]; if (sit != "fitted") B <- B * exp(C[match(co, z$grid), ])
  set.seed(51000 + 1000 * match(sit, sits) + 20 * which(sel$country == ct & sel$sex == sx) + 7919 * i); E <- draw_errors(p$W, z$d$year, z$d$age, 1)[, , 1]; Y <- pmax(round(B + sqrt(B) * E), 0); colnames(Y) <- cs; z$Y <- Y[, colSums(Y) > 0]
  sf <- file.path(dir0, paste0("sol_", ct, "_", sx, "_", world, ".rds")); if (file.exists(sf)) { q <- readRDS(sf); if (identical(q$cs, colnames(z$Y))) z$sol <- q$sol }
  id <- data.table(country = ct, sex = sx, sit = sit, sim = i); m <- tryCatch(dyn_fit(z), error = function(e) conditionMessage(e)); if (is.character(m)) { saveRDS(list(id = cbind(id, ok = FALSE, note = m)), part); return(NULL) }
  D <- rowsum(B, co); split <- function(c0, where) { g <- index_groups(c0, n_grp); a <- as.vector(index_contrast(z$grid, g$lo, g$mid, g$hi)); tr <- index_group_weights(D, g, "symmetric") * as.vector(a %*% C); e <- index_general(m, g); k <- match(cs, colnames(m$b)); v <- function(x) { x <- x[k]; x[is.na(x)] <- 0; x }
    cbind(id, data.table(where = where, peak = c0, cause = cs, true = as.vector(tr), est = v(e$part["H", ]), se = se_scale * v(e$part_se["H", ]), H_se = se_scale * e$se[1])) }
  r <- split(pk, "true"); s <- dyn_scan(m)$sc[H - crit * se_scale * H_se > 0 & centre > 1940]; if (nrow(s)) r <- rbind(r, split(s[which.max(H), centre], "selected"))
  saveRDS(list(id = cbind(id, ok = TRUE, bad = m$bad, found = nrow(s) > 0), parts = r), part); NULL
}
if (mode == "sim") {
  nw <- if (length(args) > 1) as.integer(args[2]) else 5L; n <- if (length(args) > 2) as.integer(args[3]) else 5L; ws <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else sits; only <- if (length(args) > 4) strsplit(args[5], ",")[[1]] else sel[, paste(country, sex)]
  jobs <- CJ(i = seq_len(n), sit = ws, k = seq_len(nrow(sel)), sorted = FALSE)[, `:=`(country = sel$country[k], sex = sel$sex[k])][paste(country, sex) %in% only]; jobs <- jobs[!file.exists(file.path(dir1, paste0(paste(country, sex, sit, i, sep = "_"), ".rds")))]; t0 <- Sys.time(); say("data sets to run:", nrow(jobs))
  if (nrow(jobs)) { cl <- parallel::makeCluster(nw); parallel::clusterExport(cl, c("fs", "dir0", "dir1", "sits", "sel", "est", "one_set")); invisible(parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); mods <- readRDS("data_inter/H_models_min4.rds"); NULL }))
    parallel::clusterMap(cl, function(...) one_set(...), jobs$country, jobs$sex, jobs$sit, jobs$i, .scheduling = "dynamic"); parallel::stopCluster(cl) }
  say("done, minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)); quit("no")
}

# ---- tables ------------------------------------------------------------------------------------------
L <- lapply(list.files(dir1, full.names = TRUE), readRDS); id <- rbindlist(lapply(L, `[[`, "id"), fill = TRUE); P <- rbindlist(lapply(L, `[[`, "parts")); say("data sets:", nrow(id), "| stopped:", id[ok == FALSE, .N], "| not converged:", id[bad > 0, .N], "| no penalty found:", id[found == FALSE, .N]); print(id[, .(sets = .N, found = mean(found, na.rm = TRUE)), by = sit])
gr <- fread("output/tables/grouping_map_sym.csv"); P[, mech := gr$mechanism[match(cause, gr$cause)]]; stopifnot(!anyNA(P$mech)); key <- c("country", "sex", "sit", "sim", "where", "peak")
score <- function(d) d[, .(H_true = sum(true), H_est = sum(est), size = if (sit %in% c("shared", "mixed")) sum(abs(true)) else sum(true), wrong = sum(abs(est - true)) / 2, first_true = cause[which.max(true)], first_est = cause[which.max(est)], top3 = length(intersect(cause[order(-true)[1:3]], cause[order(-est)[1:3]])) / 3), by = key][, misplaced := wrong / size]
S <- rbind(cbind(level = "cause", score(P)), cbind(level = "mechanism", score(P[, .(true = sum(true), est = sum(est)), by = c(key, "mech")][, cause := mech][])))
cv <- P[, .(cover = mean(abs(est - true) <= 1.96 * se), rmse = 100 * sqrt(mean((est - true)^2)), z = sqrt(mean(((est - true) / se)[true != 0 & se > 0]^2))), by = .(sit, where)]; big <- P[abs(true) > .005, .(cover_big = mean(abs(est - true) <= 1.96 * se), slope = sum(est * true) / sum(true^2), n_big = .N), by = .(sit, where)]
sm <- S[, .(sets = .N, misplaced = median(misplaced), misplaced_q90 = quantile(misplaced, .9), first_right = mean(first_true == first_est), top3 = mean(top3), H_true = 100 * mean(H_true), H_est = 100 * mean(H_est)), by = .(level, where, sit)]; sm <- merge(sm, merge(cv, big, by = c("sit", "where")), by = c("sit", "where"), all.x = TRUE); sm[level == "mechanism", c("cover", "rmse", "z", "cover_big", "slope", "n_big") := NA]
sm[level == "cause", reliable := misplaced <= .2 & (first_right >= .8 | sit == "shared") & cover >= .9]; sm <- sm[order(level, -(where == "true"), match(sit, sits))]; print(sm, digits = 2)
pp <- S[level == "cause" & where == "true", .(misplaced = median(misplaced), first_right = mean(first_true == first_est), first_true = first_true[1]), by = .(country, sex, sit)]; say("misplaced by population"); print(dcast(pp, country + sex ~ factor(sit, sits), value.var = "misplaced"), digits = 2); say("first cause right"); print(dcast(pp, country + sex ~ factor(sit, sits), value.var = "first_right"), digits = 2)
ca <- P[where == "true", .(true = 100 * mean(true), est = 100 * mean(est), sd = 100 * sd(est - true)), by = .(sit, cause)][, bias := est - true]; say("causes with the largest mean error"); print(ca[order(-abs(bias))][1:16], digits = 2)
fwrite(sm, "output/tables/dynamic_split_summary.csv"); fwrite(pp, "output/tables/dynamic_split_populations.csv"); fwrite(P[where == "true", .(true = mean(true), est = mean(est), sd = sd(est - true), se = mean(se)), by = .(country, sex, sit, cause)], "output/tables/dynamic_split_causes.csv")
lb <- c(fitted = "Our own models", single = "One cause only", shared = "Same effect in all causes", mixed = "Causes that partly cancel", shares = "Total: age + period", improve = "Total: a trend for each age", inter = "Total: age x period surface", leecarter = "Lee-Carter by cause")
hi <- c(lung_cancer = "Lung cancer", hiv = "HIV/AIDS", overdose = "Drug overdose", suicide = "Suicide", liver = "Liver cirrhosis"); g <- P[where == "true"][, `:=`(col = factor(fifelse(cause %in% names(hi), hi[cause], "Other causes"), c(hi, "Other causes")), sl = factor(lb[sit], lb))][order(col == "Other causes", decreasing = TRUE)]
p <- ggplot(g, aes(100 * true, 100 * est, colour = col)) + geom_abline(linewidth = .35, colour = "#555555") + geom_point(size = .8, alpha = .6) + facet_wrap(~sl, nrow = 2, scales = "free") + scale_colour_manual(values = c("#f3722c", "#e76fa8", "#ef4444", "#22a7e0", "#6b46e0", "#a0a0a0"), breaks = levels(g$col), name = NULL) + labs(x = "True contribution of the cause to H (log points x 100)", y = "Estimated contribution") + theme_minimal(base_size = 9) + theme(legend.position = "top", legend.justification = "left", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", hjust = 0)) + guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2, alpha = 1)))
ggsave("figures/dynamic_split_test.png", p, width = 10, height = 5.6, dpi = 170, bg = "white"); say("tables and figure written")

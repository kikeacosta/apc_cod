# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 24. Refinement (c): uncertainty of the disadvantaged cohorts with errors
#     correlated across causes, and p-values that allow for the run search
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 18 draws the cause models independently and tests each run as if its bounds
# had been fixed in advance. here, on the same G and the same runs:
#   SE     joint covariance of all the cause models from their residuals
#          (refine_functions.R): "comp" (main) or "indep" (as 18)
#   p_adj  probability that a curve of pure noise, searched with the same
#          rule, has a run with as large a mean / SE (within one country and
#          sex; no correction across the 18 populations)
#   bounds 95 % range of the first and last cohort of the run over the draws,
#          and the share of draws in which it is found (a run overlapping
#          at least half of it)
# the standard errors are checked by simulation in 24b
# run     Rscript code/24_joint_uncertainty.R      (after 14 and 18)
# output  output/tables/refine_uncertainty.csv, refine_uncertainty_shares.csv;
#         figures/refine_uncertainty.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
stopifnot(identical(who_age_lim, c(20L, 80L)), who_ctry_sfx == "", who_tgt_sfx == "")
set.seed(1946)
fits <- readRDS("data_inter/fits_who.rds")
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; M <- detrend_matrix(xs); ndraw <- 1000
runs18 <- fread("output/tables/disadv_cohorts.csv")
pops <- CJ(country = who_core_ctrys(fits, who_ctrys, xs), sex = c("m", "f"), sorted = FALSE)

one_pop <- function(ct, sx) {
  res <- list(); shr <- list(); rr <- runs18[country == ct & sex == sx]
  for (ty in c("indep", "comp")) {
    su <- G_setup(fits, ct, sx, cs, xs, joint_cohort_vcov(fits, ct, sx, cs, ty), ndraw = ndraw)
    y <- as.vector(M %*% su$G_est); Y <- M %*% su$G_sims; S <- cov(t(Y)); nul <- null_max_stat(S)
    rn <- find_runs(y)
    stopifnot(nrow(rn) == nrow(rr), all(xs[rn[, 1]] == rr$first), all(xs[rn[, 2]] == rr$last))   # the runs of 18
    dr <- lapply(seq_len(ndraw), function(d) find_runs(Y[, d]))
    for (j in seq_len(nrow(rn))) {
      ii <- rn[j, 1]:rn[j, 2]; ex <- mean(y[ii]); exs <- colMeans(Y[ii, , drop = FALSE]); se <- sd(exs)
      b <- t(vapply(dr, function(q) {
        if (!nrow(q)) return(c(NA_real_, NA_real_))
        ov <- pmin(q[, 2], max(ii)) - pmax(q[, 1], min(ii)) + 1; w <- which.max(ov)
        if (ov[w] >= length(ii) / 2) as.numeric(xs[q[w, ]]) else c(NA_real_, NA_real_)
      }, numeric(2)))
      qf <- quantile(b[, 1], c(.025, .975), na.rm = TRUE); ql <- quantile(b[, 2], c(.025, .975), na.rm = TRUE)
      res[[length(res) + 1]] <- data.table(id = rr$id[j], country = ct, sex = sx, first = xs[min(ii)], last = xs[max(ii)], type = rr$type[j],
        method = ty, excess = ex, se = se, p_naive = pnorm(ex / se, lower.tail = FALSE), p_adj = p_adjusted(ex / se, nul),
        found = mean(!is.na(b[, 1])), first_lo = qf[1], first_hi = qf[2], last_lo = ql[1], last_hi = ql[2])
      wv <- colMeans(M[ii, , drop = FALSE])
      ks <- apply(su$k_sims, 3, function(k) as.vector(wv %*% k)); kt <- as.vector(wv %*% su$k_est)
      shr[[length(shr) + 1]] <- data.table(id = rr$id[j], method = ty, cause = cs, contrib = kt,
        lo = apply(ks, 1, quantile, .025), hi = apply(ks, 1, quantile, .975))
    }
  }
  list(res = rbindlist(res), shr = rbindlist(shr))
}
out <- par_pops(pops, one_pop, export = c("runs18", "cs", "xs", "M", "ndraw"))
res <- lapply(out, `[[`, "res"); shr <- lapply(out, `[[`, "shr")
res <- rbindlist(res); shr <- rbindlist(shr)
fwrite(res, "output/tables/refine_uncertainty.csv"); fwrite(shr, "output/tables/refine_uncertainty_shares.csv")
chk <- merge(res[method == "indep"], runs18[, .(id, excess18 = excess, se18 = se)], by = "id")
say("against 18: max |excess difference|", signif(chk[, max(abs(excess - excess18))], 2), "| SE ratio", paste(round(range(chk$se / chk$se18), 2), collapse = "-"))
w <- dcast(res, id + type + excess ~ method, value.var = c("se", "p_naive", "p_adj"))
w[, ratio := se_comp / se_indep]
options(width = 200)
print(merge(w[, .(id, type, pct = round(100 * excess, 1), se_indep = round(100 * se_indep, 2), se_comp = round(100 * se_comp, 2),
                  ratio = round(ratio, 2), p18 = signif(p_naive_indep, 2),
                  p_comp = signif(p_naive_comp, 2), p_adj = signif(p_adj_comp, 2))],
            res[method == "comp", .(id, found = round(found, 2), first = paste0(first_lo, "-", first_hi), last = paste0(last_lo, "-", last_hi))], by = "id", sort = FALSE), nrows = 50)
say("SE ratio to independence, median (range):", w[, sprintf("%.2f (%.2f-%.2f)", median(ratio), min(ratio), max(ratio))])
say("runs with p < 0.05, of", nrow(w), ": as 18", sum(w$p_naive_indep < .05), "| comp", sum(w$p_naive_comp < .05), "| comp, adjusted", sum(w$p_adj_comp < .05))

# ---- figure ----------------------------------------------------------------------------
pl <- pop_facets(copy(res)); pl[, row := paste0(ctryl, " ", tolower(sexl), ", ", first, "-", last)]
pl[, row := factor(row, rev(unique(row[order(ctryl, sexl, first)])))]
pl[, ml := factor(method, c("indep", "comp"), c("Causes independent (current)", "Errors correlated across causes, years and ages"))]
p <- ggplot(pl, aes(100 * excess, row, colour = ml)) + geom_vline(xintercept = 0, colour = "#c2c2c2") +
  geom_pointrange(aes(xmin = 100 * (excess - 1.96 * se), xmax = 100 * (excess + 1.96 * se)), position = position_dodge(width = 0.6), size = 0.15, linewidth = 0.5) +
  scale_colour_manual(values = c("#999999", "#257de0"), name = NULL) +
  labs(x = "Mean excess over the run (log points x 100), 95% interval", y = NULL, title = "Excess of the disadvantaged cohorts under two error structures",
       caption = "WHO Mortality Database and WPP 2024; APC models 1979-2019, ages 20-79. Runs of 18_who_disadvantaged.R.") + ref_theme
ggsave("figures/refine_uncertainty.png", p, width = 8, height = 8, dpi = 200, bg = "white")
say("joint uncertainty written")

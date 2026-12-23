# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 25. Refinement (a): G with a fixed age range
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# G of 18 weights the cause curvatures by the deaths of each cohort at the
# ages at which it is observed: 1915 at 64-79, 1995 at 20-24. part of its
# shape over cohorts can come from the changing weights. G_std
# (refine_functions.R) gives every cohort the same cause weights, those of a
# fixed age range:
#   30-59  main: the ages at which the boom cohorts are mostly observed
#   20-79  the whole window. NB for the boom cohorts this gives old-age causes
#          a weight at ages they have not reached: it reads C_k(c) as valid
#          at every age, which 26 tests
# both split exactly into causes and are detrended over 1915-1995 like G
# run     Rscript code/25_fixed_age_G.R      (after 14 and 18)
# output  output/tables/refine_fixed_age_curves.csv (curves), _excess.csv (the
#         runs of 18 measured on each version, by cause group), _runs.csv
#         (runs detected on each version); figures/refine_fixed_age.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
stopifnot(identical(who_age_lim, c(20L, 80L)), who_ctry_sfx == "", who_tgt_sfx == "")
runs18 <- fread("output/tables/disadv_cohorts.csv")[disadvantaged == TRUE]
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; M <- detrend_matrix(xs)
versions <- list(observed = NULL, a30_59 = c(30, 60), a20_79 = c(20, 80))
pops <- CJ(country = who_ctrys, sex = c("m", "f"), sorted = FALSE)
one_pop <- function(ct, sx) {
  V <- joint_cohort_vcov(fits, ct, sx, cs); cv <- list(); ex <- list(); rn <- list(); grp <- unname(cause_grp[cs])
  for (v in names(versions)) {
    su <- G_setup(fits, ct, sx, cs, xs, V, std = versions[[v]])
    y <- as.vector(M %*% su$G_est); Y <- M %*% su$G_sims; S <- cov(t(Y)); nul <- null_max_stat(S, 2000)
    cv[[v]] <- data.table(country = ct, sex = sx, version = v, x = xs, G_dt = y, se = sqrt(diag(S)))
    q <- find_runs(y)
    if (nrow(q)) rn[[v]] <- data.table(country = ct, sex = sx, version = v, first = xs[q[, 1]], last = xs[q[, 2]],
      excess = apply(q, 1, function(z) mean(y[z[1]:z[2]])), se = apply(q, 1, function(z) sd(colMeans(Y[z[1]:z[2], ]))))[, p_adj := vapply(excess / se, p_adjusted, 1, null = nul)]
    for (j in which(runs18$country == ct & runs18$sex == sx)) {
      wv <- colMeans(M[xs >= runs18$first[j] & xs <= runs18$last[j], , drop = FALSE])
      k <- c(tapply(as.vector(wv %*% su$k_est), grp, sum)); ks <- apply(su$k_sims, 3, function(m) c(tapply(as.vector(wv %*% m), grp, sum)))
      ex[[length(ex) + 1]] <- data.table(id = runs18$id[j], type = runs18$type[j], version = v, group = c("total", names(k)), contrib = c(sum(k), k),
        lo = c(quantile(colSums(ks), .025), apply(ks, 1, quantile, .025)), hi = c(quantile(colSums(ks), .975), apply(ks, 1, quantile, .975)))
    }
  }
  list(cv = rbindlist(cv), ex = rbindlist(ex), rn = rbindlist(rn))
}
out <- par_pops(pops, one_pop, nw = 4, export = c("runs18", "cs", "xs", "M", "versions"))
cv <- rbindlist(lapply(out, `[[`, "cv")); ex <- rbindlist(lapply(out, `[[`, "ex")); rn <- rbindlist(lapply(out, `[[`, "rn"))
ex[group != "total", share_pos := pmax(contrib, 0) / sum(pmax(contrib, 0)), by = .(id, version)]
fwrite(cv, "output/tables/refine_fixed_age_curves.csv"); fwrite(ex, "output/tables/refine_fixed_age_excess.csv"); fwrite(rn, "output/tables/refine_fixed_age_runs.csv")
options(width = 200)
say("correlation of G with the fixed-age versions, cohorts 1915-1995 and 1935-1965")
w <- dcast(cv, country + sex + x ~ version, value.var = "G_dt")
print(w[, .(r_30_59 = round(cor(observed, a30_59), 2), r_20_79 = round(cor(observed, a20_79), 2), sd_G = round(100 * sd(observed), 1), sd_30_59 = round(100 * sd(a30_59), 1),
            sd_20_79 = round(100 * sd(a20_79), 1), r_30_59_core = round(cor(observed[x %in% 1935:1965], a30_59[x %in% 1935:1965]), 2)), by = .(country, sex)])
say("excess of the runs of 18 on each version (log points x 100, 95 % interval)")
ex[, txt := sprintf("%.1f (%.1f, %.1f)", 100 * contrib, 100 * lo, 100 * hi)]
print(dcast(ex[group == "total"], id + type ~ factor(version, names(versions)), value.var = "txt"), nrows = 50)
say("runs detected on each version")
print(dcast(rn[, .(country, sex, version, t = sprintf("%d-%d%s", first, last, fifelse(p_adj < .05, "*", "")))], country + sex ~ factor(version, names(versions)), value.var = "t", fun.aggregate = paste, collapse = " "))
say("cause shares (% of positive contributions), the abstract's three runs")
print(dcast(ex[id %in% c("spain_m_1943_1976", "usa_m_1951_1966", "france_f_1947_1976") & group != "total"], group ~ id + factor(version, names(versions)), value.var = "share_pos", fun.aggregate = function(v) round(100 * v[1])))

pl <- pop_facets(copy(cv)); pl[, vl := factor(version, names(versions), c("Observed ages (current G)", "Fixed ages 30-59", "Fixed ages 20-79"))]
p <- ggplot(pl, aes(x, 100 * G_dt, colour = vl)) + annotate("rect", xmin = 1945.5, xmax = 1964.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) + geom_line(linewidth = 0.5) + facet_grid(sexl ~ ctryl) +
  scale_colour_manual(values = c("#191919", "#257de0", "#f47230"), name = NULL) + scale_x_continuous(breaks = c(1920, 1950, 1980)) +
  labs(x = "Birth cohort", y = "Cohort curvature (log points x 100)", title = "Cohort curvature with observed and with fixed age weights",
       subtitle = "Grey band: cohorts 1946-1964", caption = "WHO Mortality Database and WPP 2024; APC models 1979-2019, ages 20-79.") + ref_theme
ggsave("figures/refine_fixed_age.png", p, width = 19, height = 6, dpi = 200, bg = "white")
say("fixed-age G written")

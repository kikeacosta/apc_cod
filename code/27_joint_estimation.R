# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 27. Refinement (d1): joint penalised estimation of the cause models
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# model in joint_functions.R. G and its cause split from
#   current  separate fits of 14 (as 18)
#   add1     joint, additive, all-cause term with weight kappa = 1
#   add100   same, kappa = 100: causes bent to fit the all-cause deaths
#   lex1     joint, kappa = 1, with Lexis terms (cohort effect may vary by age)
# SEs: the errors of 24 (variance components of the separate fits) passed
#   through each estimator, smoothing parameters fixed. penalty bias is not in
#   them; for lex1 they are conservative (part of those errors is now modelled)
# run     Rscript code/27_joint_estimation.R     (after 14 and 18)
# output  output/tables/refine_joint_{curves,excess,fit}.csv;
#         figures/refine_joint.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
stopifnot(identical(who_age_lim, c(20L, 80L)), who_ctry_sfx == "", who_tgt_sfx == "")
runs18 <- fread("output/tables/disadv_cohorts.csv")[disadvantaged == TRUE]
cs <- setdiff(who_causes, "covid"); xs <- 1915:1995; M0 <- detrend_matrix(xs); nd <- 400
pops <- CJ(country = who_ctrys, sex = c("m", "f"), sorted = FALSE)
one_pop <- function(ct, sx) {
  source("code/joint_functions.R")
  fk <- lapply(cs, function(k) fits[[paste(ct, sx, k, sep = "|")]]); live <- which(vapply(fk, is_live, NA)); fk <- fk[live]; ks <- cs[live]; grp <- unname(cause_grp[ks])
  fa <- fits[[paste(ct, sx, "all", sep = "|")]]; d <- fk[[1]]$data; co <- d$year - d$age; Y <- sapply(fk, function(f) f$data$deaths); ya <- rowSums(Y)
  J <- joint_cohort_vcov(fits, ct, sx, cs); E <- draw_errors(J$W, d$year, d$age, nd); cv <- list(); ex <- list(); ft <- list()
  score <- function(v, Mf, C, dC, extra) {
    Dk <- cohort_sums(Mf, co, xs); k0 <- M0 %*% kappa_of(Dk, C); G <- rowSums(k0)
    kd <- vapply(seq_len(nd), function(i) M0 %*% kappa_of(Dk, C + sapply(dC, function(z) z[, i])), k0)
    cv[[v]] <<- data.table(country = ct, sex = sx, model = v, x = xs, G_dt = G, se = apply(apply(kd, c(1, 3), sum), 1, sd))
    ft[[v]] <<- data.table(country = ct, sex = sx, model = v, X2_all = sum((ya - rowSums(Mf))^2 / rowSums(Mf)), X2_causes = sum((Y - Mf)^2 / Mf), extra)
    for (j in which(runs18$country == ct & runs18$sex == sx)) {
      i <- xs >= runs18$first[j] & xs <= runs18$last[j]; k <- tapply(colMeans(k0[i, ]), grp, sum); s <- apply(kd[i, , ], 3, function(m) tapply(colMeans(m), grp, sum))
      ex[[length(ex) + 1]] <<- data.table(id = runs18$id[j], type = runs18$type[j], model = v, group = c("total", names(k)), contrib = c(sum(k), k),
        lo = c(quantile(colSums(s), .025), apply(s, 1, quantile, .025)), hi = c(quantile(colSums(s), .975), apply(s, 1, quantile, .975)))
    }
  }
  Cs <- sapply(fk, function(f) as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(xs, f$spec$cohort_grid)])
  score("current", sapply(fk, function(f) f$data$fitted), Cs, lapply(seq_along(fk), function(k) { f <- fk[[k]]
    f$bases$C[match(xs, f$spec$cohort_grid), ] %*% (sep_map(f) %*% E[, k, ]) }), data.table(conv = TRUE, edf_S = 0))
  for (lx in c(FALSE, TRUE)) {
    ds <- joint_design(d, fk[[1]]$spec$cohort_grid, lx); r <- lapply(seq_along(fk), function(k) reml_fit(Y[, k], d$pop, ds)); U <- ds$UC[match(xs, ds$xs_grid), ]
    for (kp in if (lx) 1 else c(1, 100)) {
      f <- joint_fit(Y, d$pop, ds, lapply(r, `[[`, "sp"), vapply(r, `[[`, 1, "phi"), fa$phi, kp, sapply(r, `[[`, "b"))
      score(paste0(if (lx) "lex" else "add", kp), f$M, U %*% f$B[f$blk == "C", ], lapply(f$draw_C(E), function(z) U %*% z),
            data.table(conv = f$conv && all(vapply(r, `[[`, NA, "conv")), edf_S = if (lx) median(vapply(r, function(z) z$edf[["S"]], 1)) else 0))
    }
  }
  list(cv = rbindlist(cv), ex = rbindlist(ex), ft = rbindlist(ft))
}
out <- par_pops(pops, one_pop, nw = 4, export = c("runs18", "cs", "xs", "M0", "nd"))
for (n in c("cv", "ex", "ft")) assign(n, rbindlist(lapply(out, `[[`, n)))
ex[group != "total", share_pos := pmax(contrib, 0) / sum(pmax(contrib, 0)), by = .(id, model)]
fwrite(cv, "output/tables/refine_joint_curves.csv"); fwrite(ex, "output/tables/refine_joint_excess.csv"); fwrite(ft, "output/tables/refine_joint_fit.csv")
options(width = 200); ml <- c("current", "add1", "add100", "lex1")
say("not converged:", ft[, sum(!conv)], "| misfit relative to the current fits, median over populations")
print(ft[, .(country, sex, model, conv, edf_S, a = X2_all, k = X2_causes)][, `:=`(a = a / a[model == "current"], k = k / k[model == "current"]), by = .(country, sex)][, .(all_cause = round(median(a), 2), causes = round(median(k), 2), edf_S = round(median(edf_S), 1)), by = model])
w <- dcast(cv, country + sex + x ~ model, value.var = "G_dt")
say("correlation of G with the current one"); print(w[, lapply(.SD, function(v) round(cor(v, current), 2)), by = .(country, sex), .SDcols = ml[-1]])
ex[, txt := sprintf("%.1f (%.1f, %.1f)", 100 * contrib, 100 * lo, 100 * hi)]
say("excess of the runs of 18 (log points x 100)"); print(dcast(ex[group == "total"], id + type ~ factor(model, ml), value.var = "txt"), nrows = 50)
say("cause shares, % of positive contributions")
print(dcast(ex[id %in% c("spain_m_1943_1976", "usa_m_1951_1966", "france_f_1947_1976") & group != "total" & model != "add1"], substr(group, 1, 25) ~ sub("_19.*", "", id) + factor(model, ml), value.var = "share_pos", fun.aggregate = function(v) round(100 * v[1])))
pl <- pop_facets(cv[model != "add1"]); pl[, vl := factor(model, ml[-2], c("Current G (separate fits)", "Joint, additive, tied to all-cause deaths", "Joint, cohort effect may vary by age"))]
p <- ggplot(pl, aes(x, 100 * G_dt, colour = vl)) + annotate("rect", xmin = 1945.5, xmax = 1964.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) + geom_line(linewidth = 0.5) + facet_grid(sexl ~ ctryl) +
  scale_colour_manual(values = c("#191919", "#257de0", "#f47230"), name = NULL) + scale_x_continuous(breaks = c(1920, 1950, 1980)) +
  labs(x = "Birth cohort", y = "Cohort curvature, G (log points x 100)", title = "Cohort curvature from separate and from joint cause models",
       subtitle = "Grey band: cohorts 1946-1964", caption = "WHO Mortality Database and WPP 2024; APC models 1979-2019, ages 20-79.") + ref_theme
ggsave("figures/refine_joint.png", p, width = 19, height = 6, dpi = 200, bg = "white")
say("joint estimation written")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 09. Decomposition of the all-cause cohort (and period) curvature into causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Cause-specific effects are on the log scale of each cause's rate, so they
# do not add up to the all-cause effect. What adds up is DEATHS. For cohort
# c and its observed cells S(c) (the Lexis diagonal inside the window):
#
#   Dk(c)   = sum over S(c) of E * lambda_k        fitted deaths of cause k
#   Dk0(c)  = Dk(c) * exp(-Ck(c))                  same, cohort curvature
#                                                  of cause k switched off
#                                                  (Ck is constant along c)
#   D = sum_k Dk,  D0 = sum_k Dk0
#   G(c)    = log(D / D0)                          implied all-cause cohort
#                                                  curvature (log points)
#
# exact additive split with the logarithmic mean L = (D - D0) / log(D / D0):
#   G(c) = sum_k kappa_k(c),   kappa_k(c) = (Dk - Dk0) / L
# to first order kappa_k = s_k * Ck. contributions can be summed into any
# grouping. G, every kappa_k and the cohort curvature of the all-cause
# model are re-detrended over the core cohorts 1915-1995 (each seen at 25+
# ages in both countries); the projection is linear, so the detrended
# kappa_k still add up to the detrended G.
# The same for the period curvature (all years of the window).
# functions: code/decomp_functions.R
# output  output/tables/decomp_{cohort,period}_{by_cause,total}.csv,
#         decomp_cohort_groups.csv, decomp_agreement.csv
#         figures/decomp_cohort.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
fits <- readRDS("data_inter/fits.rds")
cs <- setdiff(causes, "covid")
core <- c(1915, 1995)

for (dm in c("cohort", "period")) {
  r <- list()
  for (ctry in c("brazil", "mexico")) for (sx in c("m", "f"))
    r[[paste(ctry, sx)]] <- decompose_apc(fits, ctry, sx, cs, dm, window = if (dm == "cohort") core else NULL)
  fwrite(rbindlist(lapply(r, `[[`, "by_cause")), sprintf("output/tables/decomp_%s_by_cause.csv", dm))
  fwrite(rbindlist(lapply(r, `[[`, "total")), sprintf("output/tables/decomp_%s_total.csv", dm))
}

# agreement of the sum of causes with the all-cause model's own curvature
agree <- rbindlist(lapply(c("cohort", "period"), function(dm) {
  t <- fread(sprintf("output/tables/decomp_%s_total.csv", dm))
  t[, .(dim = dm, cor = cor(G_dt, all_cause_model), mean_abs_gap = mean(abs(G_dt - all_cause_model)),
        sd_all_cause = sd(all_cause_model), sd_sum_causes = sd(G_dt)), by = .(country, sex)]
}))
fwrite(agree, "output/tables/decomp_agreement.csv")
print(agree)

bc <- fread("output/tables/decomp_cohort_by_cause.csv")
bc[, group := factor(cause_group8[cause], unique(cause_group8))]
g8 <- bc[, .(kappa_dt = sum(kappa_dt), share = sum(share)), by = .(country, sex, x, group)]
fwrite(g8, "output/tables/decomp_cohort_groups.csv")

# ---- figure ----------------------------------------------------------------
tt <- fread("output/tables/decomp_cohort_total.csv")
lab <- function(d) d[, panel := paste(tools::toTitleCase(country), fifelse(sex == "m", "men", "women"))]
lab(g8); lab(tt)
pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#999999")
p <- ggplot() +
  geom_col(data = g8, aes(x, kappa_dt, fill = group), width = 0.9) +
  geom_line(data = tt, aes(x, G_dt, linetype = "Sum of causes"), linewidth = 0.5) +
  geom_line(data = tt, aes(x, all_cause_model, linetype = "All-cause model"), linewidth = 0.5, colour = "grey40") +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~panel, ncol = 2) + scale_fill_manual(values = pal) +
  scale_linetype_manual(values = c("Sum of causes" = "solid", "All-cause model" = "22")) +
  labs(x = "Birth cohort", y = "Contribution to all-cause cohort curvature (log points)", fill = NULL, linetype = NULL,
       title = "All-cause cohort curvature split into cause contributions",
       subtitle = "Detrended over cohorts 1915-1995; bars add up to the solid line. Dashed: cohort curvature of the all-cause APC model") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("figures/decomp_cohort.png", p, width = 11, height = 8, dpi = 200, bg = "white")
say("decomposition written")

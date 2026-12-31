# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 57. What survives an error in the size of the cohorts: each cause against all causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 56: in Latin America H of many cohorts depends on the population source. an error in the size of a cohort moves
# every cause by the same factor, so it mostly cancels in
#   R_k(c) = contrast of cause k at centre c - H(c)      (log points, groups and weights of H)
# R > 0: the cohorts are worse off in cause k than in their mortality as a whole. it does not say whether the
# cohorts are penalised in total. the weighted sum of R over causes is 0
# flat     a small cause can be left without curvature by the smoothing; its R is then -H, error of the population
#          included, and does not cancel anything. TRUE when the contrast of the cause itself is under a third of R
# test     60: Chile fitted with WPP and with HMD, table popsource_chile_relative
# band     95 %, simultaneous over centres and causes of a population, standard errors x 1.25. causes with 2 %
#          of the weight or more. peaks: extreme of every run of centres outside the band
# countries the seven of the cluster (15 causes) and, since 59, the 11 others (42 causes); the figure has the seven
# output   output/tables/latam_relative_{scan,peaks}.csv, figures/latam_relative.png
# run      Rscript code/57_latam_relative.R     (after 55 fit; 1 min)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "dynamic", "latam")) source(paste0("code/", f, "_functions.R")); options(width = 200)
M <- readRDS("data_inter/latam_models.rds"); M <- M[grepl("^main", names(M))]; nl <- length(M); W0 <- readRDS("data_inter/H_models_min4.rds"); M <- c(M, W0[!grepl("colombia", names(W0))]); rm(W0)
o <- rbindlist(lapply(seq_along(M), function(i0) { m <- M[[i0]]
  cc <- seq(min(m$xs) + n_grp + h, max(m$xs) - n_grp - h); K <- ncol(m$b); q <- ncol(m$UC); V <- m$V * se_scale^2
  A <- t(vapply(cc, function(c0) { g <- index_groups(c0, n_grp); as.vector(index_contrast(m$xs, g$lo, g$mid, g$hi) %*% m$UC) }, numeric(q))); W <- t(vapply(cc, function(c0) as.vector(index_group_weights(m$D, index_groups(c0, n_grp))), numeric(K)))
  ix <- CJ(i = seq_along(cc), k = seq_len(K))[W[cbind(i, k)] >= .02]; L <- matrix(0, nrow(ix), K * q)
  for (r in seq_len(nrow(ix))) { i <- ix$i[r]; v <- -W[i, ]; v[ix$k[r]] <- v[ix$k[r]] + 1; L[r, ] <- as.vector(outer(A[i, ], v)) }
  Hc <- rowSums(W * (A %*% m$b))
  est <- as.vector(L %*% as.vector(m$b)); S <- L %*% V %*% t(L); s <- sqrt(diag(S)); set.seed(57); Z <- psd_root(S / outer(s, s)) %*% matrix(rnorm(nrow(L) * 5000), nrow(L)); crit <- unname(quantile(apply(abs(Z), 2, max), .95))
  data.table(set = if (i0 <= nl) "latam" else "others", country = m$country, sex = m$sex, cause = colnames(m$b)[ix$k], centre = cc[ix$i], w = W[cbind(ix$i, ix$k)], R = est, se = s, crit, H = Hc[ix$i])
})); setorder(o, country, sex, cause, centre)
o[, state := fcase(R - crit * se > 0, 1, R + crit * se < 0, -1, default = 0)][, run := rleid(state, cause, sex, country)]
p <- o[state != 0, { j <- which.max(abs(R)); .(from = min(centre), to = max(centre), centre = centre[j], R = R[j], se = se[j], crit = crit[j], w = w[j], H = H[j]) }, by = .(set, country, sex, cause, run, state)][, run := NULL][, flat := abs(R + H) < abs(R) / 3]
fwrite(o[, run := NULL], "output/tables/latam_relative_scan.csv"); fwrite(p, "output/tables/latam_relative_peaks.csv")
print(p[set == "latam", .(country, sex, cause, cohorts = paste0(centre - 4, "-", centre + 4), R = round(100 * R, 1), lo = round(100 * (R - crit * se), 1), hi = round(100 * (R + crit * se), 1), weight = round(100 * w), flat)], nrows = 200)
say("peaks, and those that only repeat H"); print(p[, .(peaks = .N, flat = sum(flat)), by = .(set, cause)][order(set, -flat, -peaks)], nrows = 80)
# ---- figure: lung cancer and HIV against all causes, seven countries --------------------------
ink <- "#191919"; ink2 <- "#666666"; lab <- c(lung_cancer = "Lung cancer", hiv = "HIV/AIDS and endocrine")
z <- o[set == "latam" & cause %in% names(lab)][, `:=`(ctry = factor(latam_names[country], latam_names), row = factor(lab[cause], lab), sx = factor(sex, c("m", "f"), c("Men", "Women")), out = R - crit * se > 0 | R + crit * se < 0)]
z[, seg := rleid(centre - seq_len(.N)), by = .(country, sex, cause)][, oseg := rleid(out), by = .(country, sex, cause)]
p <- ggplot(z, aes(centre, 100 * R, colour = sx)) + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_line(aes(group = interaction(sx, seg)), linewidth = .35) + geom_line(data = z[out == TRUE], aes(group = interaction(sx, seg, oseg)), linewidth = 1.2) +
  facet_grid(row ~ ctry) + scale_colour_manual(values = c(Men = "#257de0", Women = "#f47230"), name = NULL) + scale_x_continuous(breaks = c(1935, 1950, 1965), labels = c("1935", "'50", "'65")) + coord_cartesian(ylim = c(-30, 45)) +
  labs(x = "Birth cohort at the centre of each group of 9", y = "Worse (+) or better (-) than in all\ncauses together (log points x 100)", caption = "Contrast with the 9 cohorts on each side. Thick: outside the simultaneous 95 % band. Lines start where the cause has 2 % of the weight.") +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", size = 7.6, colour = ink), axis.text = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.4), legend.position = "top", legend.justification = "left", plot.caption = element_text(colour = ink2, size = 6.4, hjust = 0), panel.spacing.x = unit(8, "pt"))
ggsave("figures/latam_relative.png", p, width = 19, height = 10, units = "cm", dpi = 300, bg = "white"); say("figure written")

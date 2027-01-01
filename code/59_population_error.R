# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 59. H with the uncertainty of the population, all countries, and what to report where it fails
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31. 56: H can be an error in the size of the cohorts. its band (49, 53, 55) only has the noise of deaths
# size     sigma: root mean square, over the centres, of the H that the difference between two population sources
#          would produce alone (56: WPP against WHO; Colombia against DANE). at least 8 centres
# floor    sources that share a census agree without being right, so sigma is at least the median of its
#          cluster (Latin America; the 11 other countries). without a second source, that median
# shape    errors of neighbouring centres go together: correlation by distance between centres (rho), from all the
#          curves of 56 divided by their sigma, made a valid correlation matrix (negative roots to 0)
# band     covariance of H over centres = noise of deaths (x 1.25, as always) + sigma^2 rho. 95 %, simultaneous,
#          with its own critical value. same groups and stretches of 53 and 55: nothing is selected again
# stretch  swing_own (H of one end minus H of the other): 1.96 standard errors, pointwise, as 53. swing_same, se_same: the
#          same for the size that the report gives, with one set of weights at both ends. the error of the population
#          is the same in every cause, so its part does not depend on the weights
# sets     latam (15 causes), others (42) and report: Colombia as the report and the H document have it (53, 16 causes),
#          with the sigma of latam
# holds    group: complete and H outside the new band. stretch: complete and interval without 0
# firm     Latin America: also above the false groups of 55 (null); the others have their own test in 53
# rule     total H only where it holds. elsewhere, each cause against all causes (57), where this
#          error cancels
# not in it an error of the deaths by cohort, or a wrong source shared by both populations beyond the floor
# output   output/tables/poperr_{sigma,rho,scan,groups,stretches}.csv, figures/poperr_groups.png
# run      Rscript code/59_population_error.R     (after 55, 56 and 57; 1 min). tables of 49-53 do not change. the report,
#          the H document and 53 figures read poperr_*: run them after this
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "dynamic", "latam")) source(paste0("code/", f, "_functions.R")); options(width = 200)
r1 <- function(x) round(100 * x, 1)
# ---- size and shape of the error -------------------------------------------------------------
R <- fread("output/tables/latam_cohort_ratio.csv")
I <- R[, { cc <- (min(cohort) + 13L):(max(cohort) - 13L); v <- vapply(cc, function(c0) { z <- index_groups(c0, n_grp); if (!all(vapply(z, function(s) sum(s %in% cohort) >= 5, TRUE))) return(NA_real_); w <- function(s) mean(f[cohort %in% s]); w(z$mid) - (w(z$lo) + w(z$hi)) / 2 }, 1); .(centre = cc, implied = v) }, by = .(set, country, sex)][!is.na(implied)]
sg <- I[, .(own = sqrt(mean(implied^2)), centres = .N), by = .(set, country, sex)][centres >= 8]
pops <- rbind(CJ(set = "latam", country = names(latam_iso3), sex = c("m", "f")), CJ(set = "others", country = setdiff(who_index_ctrys, "colombia"), sex = c("m", "f")))
sg <- sg[pops, on = .(set, country, sex)][, floor := median(own, na.rm = TRUE), by = set][, sigma := pmax(own, floor, na.rm = TRUE)]; fwrite(sg, "output/tables/poperr_sigma.csv")
say("sigma, log points x 100"); print(dcast(sg, set + country ~ sex, value.var = c("own", "sigma"), fun.aggregate = r1))
J <- sg[, .(set, country, sex, own)][I, on = .(set, country, sex)][!is.na(own)][, u := implied / own]
rho <- J[J, on = .(set, country, sex), allow.cartesian = TRUE][, .(r = sum(u * i.u) / sqrt(sum(u^2) * sum(i.u^2)), n = .N), by = .(lag = abs(centre - i.centre))][order(lag)]; rho[n < 40 | lag > 26, r := 0]; fwrite(rho, "output/tables/poperr_rho.csv"); say("correlation by distance:", rho[lag %in% c(0, 3, 6, 9, 12, 15, 18), paste0(lag, ": ", round(r, 2), collapse = ", ")])
corr <- function(cc) { K <- matrix(rho$r[match(abs(outer(cc, cc, "-")), rho$lag)], length(cc)); K[is.na(K)] <- 0; e <- eigen((K + t(K)) / 2, symmetric = TRUE); K <- e$vectors %*% (pmax(e$values, 0) * t(e$vectors)); d <- sqrt(diag(K)); K / outer(d, d) }
# ---- bands ------------------------------------------------------------------------------------
L <- readRDS("data_inter/latam_models.rds"); L <- L[grepl("^main", names(L))]; W <- readRDS("data_inter/H_models_min4.rds"); M <- c(L, W); rs <- function(ct) fifelse(ct == "colombia", "report", "others"); set_of <- c(rep("latam", length(L)), rs(sub(" .*", "", names(W))))
G <- rbind(fread("output/tables/latam_groups.csv")[version == "main"][, set := "latam"], fread("output/tables/turns_groups.csv")[, set := rs(country)], fill = TRUE)
S <- rbind(fread("output/tables/latam_stretches.csv")[version == "main"][, set := "latam"], fread("output/tables/turns_stretches.csv")[, set := rs(country)], fill = TRUE)
o <- lapply(seq_along(M), function(i) {
  m <- M[[i]]; sig <- sg[set == sub("report", "latam", set_of[i]) & country == m$country & sex == m$sex, sigma]; cc <- seq(min(m$xs) + n_grp + h, max(m$xs) - n_grp - h)
  e <- lapply(cc, function(c0) index_general(m, index_groups(c0, n_grp))); LL <- t(sapply(e, function(z) z$L[1, ])); H <- vapply(e, function(z) z$total[["H"]], 1); V1 <- se_scale^2 * LL %*% m$V %*% t(LL); V2 <- V1 + sig^2 * corr(cc); s <- sqrt(diag(V2))
  set.seed(59); Z <- psd_root(V2 / outer(s, s)) %*% matrix(rnorm(length(cc) * 2e4), length(cc)); crit <- unname(quantile(apply(abs(Z), 2, max), .95))
  st <- S[set == set_of[i] & country == m$country & sex == m$sex]; if (nrow(st)) st <- st[, { a <- match(high, cc); b <- match(low, cc); v <- V2[cbind(a, a)] + V2[cbind(b, b)] - 2 * V2[cbind(a, b)]; KK <- corr(cc); .(set, country, sex, type, from, to, complete, swing = H[a] - H[b], se_pop = sqrt(v), swing_same = swing, se_same = sqrt(swing_se^2 + sig^2 * (2 - 2 * KK[cbind(a, b)]))) }]
  if (nrow(st)) stopifnot(abs(st$swing - S[set == set_of[i] & country == m$country & sex == m$sex, swing_own]) < 1e-8)
  list(scan = data.table(set = set_of[i], country = m$country, sex = m$sex, centre = cc, H, se_deaths = sqrt(diag(V1)), se_pop = s, crit_pop = crit), st = if (nrow(st)) st) })
sc <- rbindlist(lapply(o, `[[`, "scan")); st <- rbindlist(lapply(o, `[[`, "st"))[, holds := complete & abs(swing) > 1.96 * se_pop]
g <- sc[G[, .SD, .SDcols = intersect(c("set", "country", "sex", "centre", "sign", "crit", "strict", "complete", "shadow2", "false95", "firm"), names(G))], on = .(set, country, sex, centre)]; stopifnot(!anyNA(g$H), g[, all(abs(H) > crit * se_deaths)])
g[, `:=`(lo = H - crit_pop * se_pop, hi = H + crit_pop * se_pop)][, holds := complete & (lo > 0 | hi < 0)]
fwrite(sc, "output/tables/poperr_scan.csv"); fwrite(g, "output/tables/poperr_groups.csv"); fwrite(st, "output/tables/poperr_stretches.csv")
say("groups that hold, of the complete ones"); print(g[complete == TRUE, .(groups = .N, hold = sum(holds)), by = .(set, side = ifelse(sign > 0, "penalised", "advantaged"))]); print(dcast(g[complete == TRUE, .(n = paste0(sum(holds), "/", .N)), by = .(set, country, sex)], set + country ~ sex, value.var = "n", fill = "-"))
say("stretches that hold"); print(st[complete == TRUE, .(stretches = .N, hold = sum(holds)), by = .(set, type)])
say("Latin America"); print(g[set == "latam" & complete, .(country, sex, centre, H = r1(H), lo = r1(lo), hi = r1(hi), holds, firm = if ("firm" %in% names(g)) firm else NA)], nrows = 60); print(st[set == "latam" & holds == TRUE, .(country, sex, type, from, to, swing = r1(swing), lo = r1(abs(swing) - 1.96 * se_pop))])
say("other countries: groups lost"); print(g[set == "others" & complete & !holds, .(country, sex, centre, H = r1(H), lo = r1(lo), hi = r1(hi))])
# ---- figure: complete groups, with the band that includes the population ----------------------------
nm <- c(latam_names, usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium", italy = "Italy", spain = "Spain", australia = "Australia", japan = "Japan", hungary = "Hungary"); ink <- "#191919"; ink2 <- "#666666"
z <- g[complete == TRUE & set != "report"][, `:=`(row = paste0(nm[country], ifelse(sex == "m", " men ", " women "), centre - 4, "\u2013", substr(centre + 4, 3, 4)), panel = factor(set, c("latam", "others"), c("Latin America", "Other countries")), res = factor(holds, c(TRUE, FALSE), c("Holds", "Can be an error of the population")))][, row := reorder(row, H)]
p <- ggplot(z, aes(100 * H, row, colour = res)) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) + geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), linewidth = .35) + geom_linerange(aes(xmin = 100 * (H - crit * se_deaths), xmax = 100 * (H + crit * se_deaths)), linewidth = 1.1) + geom_point(aes(shape = res), size = 1.7, fill = "white", stroke = .6) +
  facet_wrap(~panel, scales = "free_y") + scale_colour_manual(values = c("#257de0", "#7d7d7d"), name = NULL) + scale_shape_manual(values = c(16, 21), name = NULL) + labs(x = "H of the selected cohorts, against the 9 cohorts on each side (log points x 100)", y = NULL, caption = "Thick: 95 % band with the noise of deaths only. Thin: with the uncertainty of the population too. Groups at the limit of the data left out.") +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", size = 8, hjust = 0, colour = ink), axis.text.y = element_text(colour = ink, size = 6.6), axis.text.x = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.4), legend.position = "top", legend.justification = "left", plot.caption = element_text(colour = ink2, size = 6.4, hjust = 0))
ggsave("figures/poperr_groups.png", p, width = 19, height = 17, units = "cm", dpi = 300, bg = "white"); say("figure written")

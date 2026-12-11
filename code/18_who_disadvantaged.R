# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 18. Disadvantaged cohorts in general: every run of cohorts whose all-cause
#     mortality is above the cohort trend, tested and split into causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 16 looks for one hump peaking in cohorts 1940-1975. here no cohort range is
# privileged: some disadvantaged cohorts happen to be the baby boomers
#
# curve  C_dt: all-cause cohort curvature (14), detrended over cohorts
#        1915-1995 (the reference = the log-linear cohort trend)
# runs   maximal runs of consecutive cohorts with C_dt > 0, at least
#        min_len cohorts long. bounds v1, v2 = the cohorts at or below the
#        reference on each side (or 1915 / 1995: "open" run, its extent
#        is cut by the window and its cohorts are seen at few ages)
# size   excess = mean C_dt over the run (the "crossing" rule of 16); SE from
#        the covariance of the cohort coefficients, bounds held fixed;
#        disadvantaged: one-sided p < 0.05 (bounds chosen on the same data,
#        so p is optimistic)
# boom   overlap (cohorts) with 1946-1964, the conventional baby-boom years;
#        a descriptor only, it plays no part in the detection
# split  decompose_apc(): the same weights applied to each cause's kappa_k;
#        shares = positive contributions only: max(contribution, 0) / sum of
#        the positive contributions, add up to 100 %; causes that offset the
#        excess are left out (their contributions stay in disadv_by_cause)
#        95 % intervals from 1000 draws per cause model
# run    Rscript code/18_who_disadvantaged.R [2019|2024] [above|ci|causes]
#        2024: fits to 2022-24. ci: runs whose pointwise 95 % band is above
#        the trend. causes: SENSITIVITY, runs detected on the sum of the
#        cause models G_dt (solid line of 21) instead of the all-cause model;
#        SE from the 1000 cause-model draws. the all-cause excess over the
#        same bounds is kept as all_cause_excess / all_cause_p
#        3rd arg ols|ivar: ivar fits the reference trend by WLS, weight
#        1/SE^2 per cohort (suffix _ivar). figure 21 stays OLS-detrended
# output output/tables/disadv_cohorts<sfx>.csv, disadv_by_cause<sfx>.csv,
#        disadv_shares<sfx>.csv; figures/disadv_curves<sfx>.png,
#        disadv_map<sfx>.png, disadv_shares<sfx>.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
set.seed(1946)
args <- commandArgs(TRUE); end <- if (length(args) && args[1] != "2019") as.integer(args[1]) else 2019L
def <- if (length(args) >= 2) args[2] else "above"; stopifnot(def %in% c("above", "ci", "causes"))
cause_based <- def == "causes"
wt <- if (length(args) >= 3) args[3] else "ols"; stopifnot(wt %in% c("ols", "ivar"))
fit_sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_age_sfx)
fsfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_sfx)
sfx <- paste0(fsfx, if (def == "above") "" else paste0("_", def), if (wt == "ivar") "_ivar" else "")
fits <- readRDS(paste0("data_inter/fits_who", fit_sfx, ".rds"))
cs <- setdiff(who_causes, "covid"); ctrys <- who_ctrys
xs_core <- 1915:1995; boom <- c(1946, 1964); min_len <- if (def == "ci") 3 else 5
def_txt <- switch(def,
  above = sprintf("runs of at least %d cohorts above the 1915-1995 log-linear cohort trend", min_len),
  ci = sprintf("ROBUSTNESS: runs of at least %d cohorts whose pointwise 95%% confidence band lies wholly above the cohort trend", min_len),
  causes = sprintf("ROBUSTNESS: runs of at least %d cohorts whose SUM OF CAUSE MODELS lies above the 1915-1995 cohort trend", min_len))
if (wt == "ivar") def_txt <- paste0(def_txt, " (trend weighted by 1/SE^2 of each cohort)")

Lc <- cbind(1, xs_core - mean(xs_core)); M <- diag(length(xs_core)) - Lc %*% solve(crossprod(Lc), t(Lc))
# ivar: the reference trend is fitted by weighted least squares, weight
# 1 / SE^2 of each cohort's (OLS-detrended) all-cause curvature, so the badly
# measured edge cohorts (seen at few ages) barely tilt it. one projection per
# country x sex, shared by the all-cause and the sum-of-causes curves.
# M_w = I - L (L'WL)^-1 L'W is not symmetric: run means use t(M_w)
Ms <- list()
for (ctry in ctrys) for (sx in c("m", "f")) Ms[[paste(ctry, sx)]] <- if (wt == "ols") M else {
  f <- fits[[paste(ctry, sx, "all", sep = "|")]]; ic <- which(f$block == "C")
  A0 <- M %*% f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
  w <- 1 / rowSums((A0 %*% f$vcov[ic, ic]) * A0)
  diag(length(xs_core)) - Lc %*% solve(crossprod(Lc, w * Lc), t(w * Lc))
}
run_weights <- function(v1, v2, Mx = M) {
  inside <- as.numeric(xs_core > v1 & xs_core < v2) / sum(xs_core > v1 & xs_core < v2)
  as.vector(crossprod(Mx, inside))
}
curv_core <- function(f) {
  C <- as.vector(f$bases$C %*% f$coef[f$block == "C"]); C[match(xs_core, f$spec$cohort_grid)]
}

# ---- 0. cause models: detrend-ready contributions kappa_k and their draws --------
ndraw <- 1000
cause_setup <- function(ctry, sx) {
  Dk <- sapply(cs, function(k) {
    d <- fits[[paste(ctry, sx, k, sep = "|")]]$data[, .(Dk = sum(fitted)), by = .(x = year - age)]
    d$Dk[match(xs_core, d$x)]
  })
  stopifnot(!anyNA(Dk))
  est <- matrix(NA_real_, length(xs_core), length(cs)); sims <- array(NA_real_, c(length(xs_core), length(cs), ndraw))
  for (j in seq_along(cs)) {
    f <- fits[[paste(ctry, sx, cs[j], sep = "|")]]
    ic <- which(f$block == "C"); V <- f$vcov[ic, ic]
    e <- eigen((V + t(V)) / 2, symmetric = TRUE); R <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(ic))
    Bc <- f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
    est[, j] <- Bc %*% f$coef[ic]
    sims[, j, ] <- Bc %*% (f$coef[ic] + R %*% matrix(rnorm(length(ic) * ndraw), length(ic)))
  }
  kappa_mat <- function(curv) {
    D0k <- Dk * exp(-curv); D <- rowSums(Dk); D0 <- rowSums(D0k)
    G <- log(D / D0); L <- ifelse(abs(G) > 1e-12, (D - D0) / G, D)
    (Dk - D0k) / L
  }
  k_sims <- lapply(seq_len(ndraw), function(d) kappa_mat(sims[, , d]))
  list(k_est = kappa_mat(est), k_sims = k_sims, G_sims = sapply(k_sims, rowSums))   # G_sims: cohorts x draws
}
setups <- list()
if (cause_based) for (ctry in ctrys) for (sx in c("m", "f")) setups[[paste(ctry, sx)]] <- cause_setup(ctry, sx)

# ---- 1. runs above the reference -------------------------------------------------
# detection curve y: the all-cause model, or (causes) the sum of the cause
# models G_dt = M G, with SE from the draws
runs <- rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  f <- fits[[paste(ctry, sx, "all", sep = "|")]]; M <- Ms[[paste(ctry, sx)]]
  ic <- which(f$block == "C"); Bc <- f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
  A <- M %*% Bc
  if (cause_based) {
    su <- setups[[paste(ctry, sx)]]
    y <- as.vector(M %*% rowSums(su$k_est)); se_y <- apply(M %*% su$G_sims, 1, sd)
  } else {
    y <- as.vector(A %*% f$coef[ic]); se_y <- sqrt(rowSums((A %*% f$vcov[ic, ic]) * A))
  }
  n <- length(y)
  r <- rle(if (def == "ci") y - 1.96 * se_y > 0 else y > 0); e <- cumsum(r$lengths); s <- e - r$lengths + 1
  k <- which(r$values & r$lengths >= min_len)
  if (!length(k)) return(NULL)
  rbindlist(lapply(k, function(j) {
    lo <- max(s[j] - 1, 1); hi <- min(e[j] + 1, n)
    v1 <- xs_core[lo] - (s[j] == 1); v2 <- xs_core[hi] + (e[j] == n)   # open run: bound just outside the window
    wv <- run_weights(v1, v2, M); a <- as.vector(wv %*% Bc)
    ac_est <- sum(a * f$coef[ic]); ac_se <- sqrt(as.numeric(t(a) %*% f$vcov[ic, ic] %*% a))
    if (cause_based) { est <- sum(wv * rowSums(su$k_est)); se <- sd(as.vector(wv %*% su$G_sims)) } else { est <- ac_est; se <- ac_se }
    data.table(country = ctry, sex = sx, first = xs_core[s[j]], last = xs_core[e[j]], v1 = v1, v2 = v2,
               peak = xs_core[s[j]:e[j]][which.max(y[s[j]:e[j]])], peak_value = max(y[s[j]:e[j]]),
               open = s[j] == 1 | e[j] == n, excess = est, se = se, p_one_sided = pnorm(est / se, lower.tail = FALSE),
               all_cause_excess = ac_est, all_cause_p = pnorm(ac_est / ac_se, lower.tail = FALSE))
  }))
}))))
runs[, disadvantaged := excess > 0 & p_one_sided < 0.05]
runs[, boom_overlap := pmax(0, pmin(last, boom[2]) - pmax(first, boom[1]) + 1)]
runs[, type := fifelse(boom_overlap >= 10, "boom-era", fifelse(last < boom[1], "pre-boom", fifelse(first > boom[2], "post-boom", "partly boom-era")))]
runs[, id := paste0(country, "_", sex, "_", first, "_", last)]
fwrite(runs, paste0("output/tables/disadv_cohorts", sfx, ".csv"))
print(runs[, .(country, sex, cohorts = paste0(first, "-", last), open, peak, pct = round(100 * excess, 1),
               lo = round(100 * (excess - 1.96 * se), 1), hi = round(100 * (excess + 1.96 * se), 1), p = signif(p_one_sided, 2),
               all_cause_pct = round(100 * all_cause_excess, 1), disadvantaged, type)], nrows = 200)

# ---- 2. split into causes ----------------------------------------------------------
sel <- runs[disadvantaged == TRUE]
for (key in unique(paste(sel$country, sel$sex))) if (is.null(setups[[key]])) { p <- strsplit(key, " ")[[1]]; setups[[key]] <- cause_setup(p[1], p[2]) }
split <- rbindlist(lapply(seq_len(nrow(sel)), function(i) {
  h <- sel[i]; su <- setups[[paste(h$country, h$sex)]]
  wv <- run_weights(h$v1, h$v2, Ms[[paste(h$country, h$sex)]])
  pt <- as.vector(wv %*% su$k_est)
  sm <- sapply(su$k_sims, function(k) as.vector(wv %*% k)); sm <- rbind(sm, colSums(sm))
  data.table(id = h$id, country = h$country, sex = h$sex, first = h$first, last = h$last, type = h$type, all_cause_model = h$all_cause_excess,
             cause = c(cs, "total"), contrib = c(pt, sum(pt)), lo = apply(sm, 1, quantile, 0.025), hi = apply(sm, 1, quantile, 0.975))
}))
split[, share := contrib / contrib[cause == "total"], by = id]
split[, share_pos := pmax(contrib, 0) / sum(pmax(contrib[cause != "total"], 0)), by = id][cause == "total", share_pos := NA]
# consistency: the cause models must reproduce the all-cause excess (sum of
# causes > 0 with its 95 % interval, within a factor 2 of the all-cause
# model); otherwise flagged with * in figure (c)
tot <- split[cause == "total", .(id, cause_sum = contrib, cause_sum_lo = lo, ratio = contrib / all_cause_model)]
tot[, consistent := cause_sum_lo > 0 & ratio %between% c(0.5, 2)]
split <- merge(split, tot[, .(id, consistent)], by = "id", sort = FALSE)
runs <- merge(runs, tot, by = "id", all.x = TRUE, sort = FALSE)
fwrite(runs, paste0("output/tables/disadv_cohorts", sfx, ".csv"))
print(tot[, .(id, cause_sum = round(100 * cause_sum, 1), ratio = round(ratio, 2), consistent)], nrows = 100)
fwrite(split, paste0("output/tables/disadv_by_cause", sfx, ".csv"))

# ---- 3. figures --------------------------------------------------------------------
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), legend.position = "top",
        legend.justification = "left", strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
src <- if (end == 2019L) paste0("WHO Mortality Database and WPP 2024; APC models 1979-2019 (Spain 1980-, Colombia 1984-), ", who_age_lab, ".") else
  paste0("SENSITIVITY with the crisis years: APC models from 1979 to each country's last year (2022-2024), COVID-19 deaths in respiratory. WHO Mortality Database, WPP 2024; ", who_age_lab, ".")
sex_lab <- function(sx) fifelse(sx == "m", "men", "women")
fac <- function(d) d[, `:=`(sexl = factor(sex, c("m", "f"), c("Men", "Women")), ctryl = factor(lab_ctry[country], lab_ctry))]
status <- function(d) d[, status := factor(fifelse(disadvantaged, "Disadvantaged (p < 0.05)", "Above trend, not significant"),
                                           c("Disadvantaged (p < 0.05)", "Above trend, not significant"))]

cv <- rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  f <- fits[[paste(ctry, sx, "all", sep = "|")]]; ic <- which(f$block == "C"); M <- Ms[[paste(ctry, sx)]]
  A <- M %*% f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
  if (cause_based) { su <- setups[[paste(ctry, sx)]]
    return(data.table(country = ctry, sex = sx, x = xs_core, C_dt = as.vector(M %*% rowSums(su$k_est)), se = apply(M %*% su$G_sims, 1, sd))) }
  data.table(country = ctry, sex = sx, x = xs_core, C_dt = as.vector(A %*% f$coef[ic]), se = sqrt(rowSums((A %*% f$vcov[ic, ic]) * A)))
}))))
fac(cv); rr <- fac(status(copy(runs)))

# (a) curves with every run shaded
pa <- ggplot(cv, aes(x, 100 * C_dt)) +
  annotate("rect", xmin = boom[1] - 0.5, xmax = boom[2] + 0.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_rect(data = rr, aes(xmin = first - 0.5, xmax = last + 0.5, ymin = 0, ymax = Inf, fill = status), inherit.aes = FALSE) +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) +
  geom_ribbon(aes(ymin = 100 * (C_dt - 1.96 * se), ymax = 100 * (C_dt + 1.96 * se)), fill = ink, alpha = 0.15) +
  geom_line(linewidth = 0.5, colour = ink) +
  facet_grid(sexl ~ ctryl) +
  scale_fill_manual(values = c("Disadvantaged (p < 0.05)" = "#f9c6c6", "Above trend, not significant" = "#e4e4e4"), name = NULL) +
  scale_x_continuous(breaks = c(1920, 1950, 1980)) +
  labs(x = "Birth cohort", y = paste(if (cause_based) "Sum-of-causes" else "All-cause", "cohort curvature (log points x 100, detrended 1915-1995)"),
       title = "Cohorts with mortality above the cohort trend, by country and sex",
       subtitle = paste0("Shaded: ", def_txt, ". Ribbon: pointwise 95% confidence band. Light grey band: cohorts 1946-1964"),
       caption = src) + th
ggsave(sprintf("figures/disadv_curves%s.png", sfx), pa, width = 19, height = 6, dpi = 200, bg = "white")

# (b) map: one row per country x sex, a bar per run
rr[, row := factor(paste(lab_ctry[country], sex_lab(sex)), rev(paste(rep(lab_ctry, each = 2), c("men", "women"))))]
rr[, lab := sprintf("%+.0f", 100 * excess)]
pb <- ggplot(rr) +
  annotate("rect", xmin = boom[1] - 0.5, xmax = boom[2] + 0.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_segment(aes(x = first - 0.5, xend = last + 0.5, y = row, yend = row, colour = status), linewidth = 4.5) +
  geom_text(aes(x = (first + last) / 2, y = row, label = lab), size = 2.5, colour = ink) +
  scale_colour_manual(values = c("Disadvantaged (p < 0.05)" = "#f19a9b", "Above trend, not significant" = "#d6d6d6"), name = NULL) +
  scale_x_continuous(breaks = seq(1915, 1995, 10), limits = c(1914, 1996)) +
  labs(x = "Birth cohort", y = NULL, title = "Disadvantaged birth cohorts by country and sex",
       subtitle = paste0(sub("^runs", "Runs", def_txt), ".\nLabel: mean excess (%). Grey band: cohorts 1946-1964"),
       caption = paste(src, "Runs touching 1915 or 1995 are cut by the window.")) +
  th + theme(panel.grid.major.y = element_blank())
ggsave(sprintf("figures/disadv_map%s.png", sfx), pb, width = 10, height = 6, dpi = 200, bg = "white")

# (c) proportional bars per disadvantaged run
grp <- cause_grp; grp_order <- cause_grp_order; pal8 <- cause_grp_pal; txt8 <- cause_grp_txt
stopifnot(all(cs %in% names(grp)))
sg <- split[cause != "total", .(share = sum(share_pos)), by = .(id, country, sex, first, last, type, consistent, group = factor(grp[cause], grp_order))]
ord <- unique(sg[order(match(country, names(lab_ctry)), -match(sex, c("m", "f")), first),
                 .(id, hl = paste0(lab_ctry[country], " ", sex_lab(sex), ", ", first, "-", last, " (", type, fifelse(first == 1915 | last == 1995, ", open", ""), ")", fifelse(consistent, "", " *")))])
sg[, hlab := factor(ord$hl[match(id, ord$id)], rev(ord$hl))]
setorder(sg, hlab, group)
sg[, pos := cumsum(share) - share / 2, by = hlab]
# nested row labels: country and sex as strips on the left, cohorts on the axis
sg[, `:=`(ctryf = factor(lab_ctry[country], lab_ctry), sexf = factor(sex_lab(sex), c("men", "women"), c("Men", "Women")))]
ylv <- unique(sg[order(-first), paste0(first, "-", last, " (", type, fifelse(first == 1915 | last == 1995, ", open", ""), ")", fifelse(consistent, "", " *"))])
sg[, ylab := factor(paste0(first, "-", last, " (", type, fifelse(first == 1915 | last == 1995, ", open", ""), ")", fifelse(consistent, "", " *")), ylv)]
fwrite(sg[, .(country, sex, first, last, type, consistent, group, share_pct = round(100 * share, 1))], paste0("output/tables/disadv_shares", sfx, ".csv"))
# relative risk of each run vs the cohort trend: exp(mean excess), all-cause model
rrl <- unique(sg[, .(id, hlab, ylab, ctryf, sexf)])[runs[, .(id, RR = exp(excess))], on = "id", nomatch = NULL]
pc <- ggplot(sg, aes(100 * share, ylab, fill = group)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
  geom_text(data = sg[abs(share) >= 0.1], aes(x = 100 * pos, label = sprintf("%.0f", 100 * share), colour = group), size = 2.4, show.legend = FALSE) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.35) +
  geom_point(data = rrl, aes(x = 106, y = ylab, size = RR - 1), inherit.aes = FALSE, shape = 21, fill = NA, colour = "#ec4647", stroke = 0.6) +
  scale_size_area(max_size = 16, limits = c(0, max(rrl$RR) - 1), guide = "none") +
  geom_text(data = rrl, aes(x = 106, y = ylab, label = sprintf("%.0f%%", 100 * (RR - 1))),
            inherit.aes = FALSE, size = 2.1, colour = ink) +
  geom_text(data = rrl[order(ctryf, sexf)][1], aes(x = 106, y = Inf, label = "Excess"), inherit.aes = FALSE, vjust = -0.6, size = 2.6, colour = ink2, fontface = "bold") +
  scale_fill_manual(values = pal8, drop = FALSE) + scale_colour_manual(values = txt8) +
  scale_x_continuous(labels = function(v) paste0(v, "%"), breaks = seq(0, 100, 25)) +
  coord_cartesian(xlim = c(0, 111), expand = FALSE, clip = "off") +
  labs(x = "Share of the cohort excess (%)", y = NULL, fill = NULL, title = "Share of each cause in the excess mortality of disadvantaged cohorts",
       subtitle = paste0("Each bar: ", sub("^ROBUSTNESS: r", "ROBUSTNESS: r", def_txt), " (p < 0.05). Shares of the causes that add to the excess\n(positive contributions), summing to 100%; causes that offset it are left out. Labels: 10% or more. Circle: excess mortality of the run vs the cohort trend (RR - 1, %), area proportional to it"),
       caption = paste(strwrap(paste0(src, " * The causes together do not reproduce the all-cause excess (sum not > 0 or not within x2 of it): read with caution",
                        ". Open: run cut by the 1915 or 1995 edge."), 190), collapse = "\n")) +
  ggh4x::facet_nested(ctryf + sexf ~ ., scales = "free_y", space = "free_y", switch = "y",
                      strip = ggh4x::strip_nested()) +
  th + theme(legend.position = "bottom", panel.grid.major.y = element_blank(), strip.placement = "outside",
             strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", colour = ink, size = 8, margin = margin(0, 5, 0, 8)),
             strip.background.y = ggh4x::element_part_rect(side = "r", fill = NA, colour = ink2, linewidth = 0.5),
             panel.spacing.y = unit(1.5, "pt")) + guides(fill = guide_legend(nrow = 3))
ggsave(sprintf("figures/disadv_shares%s.png", sfx), pc, width = 11, height = 2.8 + 0.32 * length(unique(sg$id)), dpi = 200, bg = "white", limitsize = FALSE)
say("disadvantaged cohorts written")

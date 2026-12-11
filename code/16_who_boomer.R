# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 16. The baby-boom cohort mortality hump in the WHO countries: detect it in
#     each country x sex, test it, and split it into causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# the boom had its own timing in each country, so the hump is located on
# each country's own curve: the cohort curvature C(c) of the all-cause model
# (14), detrended over cohorts 1915-1995 (each seen at many ages): C_dt
#
# peak   a local maximum of C_dt in cohorts 1940-1975; of several, the one
#        with the largest excess (below)
# bounds, two rules
#   troughs   the lowest point of C_dt between the peak and the nearest
#             cohort on each side higher than the peak (or 1915 / 1995).
#             excess = mean of C over the cohorts strictly between the
#             troughs minus the mean of C at the two troughs: the mean height
#             above the chord between them. a linear trend cancels (the hump
#             is centred between the troughs), so given the bounds the excess
#             does not depend on the detrending
#   crossing  the cohorts around the peak where C_dt > 0, i.e. above the
#             reference (the 1915-1995 log-linear cohort trend); bounds = the
#             first cohort on each side at or below it (or 1915 / 1995).
#             excess = mean of C_dt over the hump cohorts: depends on the
#             detrending window by construction
#        either way the excess is a linear function of the cohort
#        coefficients: SE from their covariance (quasi-Poisson), bounds held
#        fixed. hump: excess > 0, one-sided p < 0.05 (the bounds are chosen
#        on the same data, so p is optimistic). the peak located with
#        detrending over 1925-1985 is reported as a check
# split  decompose_apc() (decomp_functions.R): G(c) = sum_k kappa_k(c), the
#        all-cause curvature implied by the cause models. the same linear
#        weights applied to each kappa_k give the contribution of cause k;
#        they add up to the excess of G, compared with that of the all-cause
#        model. 95 % intervals: 1000 draws of the cohort coefficients of each
#        cause model, fitted deaths and bounds held fixed
# shares contribution / excess of G: add up to 100 % per country x sex;
#        causes that offset the hump have negative shares
# run    Rscript code/16_who_boomer.R        main fits (to 2019)
#        Rscript code/16_who_boomer.R 2024   sensitivity, fits to 2022-2024
#        (14 with the same argument); outputs and figures get "_to2024"
# output output/tables/boomer_humps.csv, boomer_penalty_by_cause.csv,
#        boomer_shares.csv (column "rule")
#        figures/boomer_humps_<rule>.png, boomer_shares_<rule>.png,
#        boomer_penalty_by_cause_<rule>.png, boomer_decomp_cohort_<rule>.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
set.seed(1950)
args <- commandArgs(TRUE); end <- if (length(args)) as.integer(args[1]) else 2019L
fit_sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_age_sfx)
sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_sfx)
fits <- readRDS(paste0("data_inter/fits_who", fit_sfx, ".rds"))
cs <- setdiff(who_causes, "covid")
ctrys <- who_ctrys
core <- c(1915, 1995); xs_core <- core[1]:core[2]; peak_range <- c(1940, 1975)
ctrys <- who_core_ctrys(fits, ctrys, xs_core)
rules <- c("troughs", "crossing")

# ---- 1. detection --------------------------------------------------------------
# weights over xs_core such that excess = sum(w * C) (C raw, on xs_core)
Lc <- cbind(1, xs_core - mean(xs_core)); M <- diag(length(xs_core)) - Lc %*% solve(crossprod(Lc), t(Lc))
rule_weights <- function(rule, v1, v2) {
  inside <- as.numeric(xs_core > v1 & xs_core < v2) / sum(xs_core > v1 & xs_core < v2)
  if (rule == "troughs") inside - 0.5 * (xs_core == v1) - 0.5 * (xs_core == v2) else as.vector(M %*% inside)
}
bounds <- function(rule, y, i) {
  n <- length(y)
  if (rule == "troughs") {
    hl <- which(seq_len(n) < i & y > y[i]); lo <- if (length(hl)) max(hl) else 1L
    hr <- which(seq_len(n) > i & y > y[i]); hi <- if (length(hr)) min(hr) else n
    c((lo:i)[which.min(y[lo:i])], (i:hi)[which.min(y[i:hi])])
  } else {
    if (y[i] <= 0) return(NULL)
    bl <- which(seq_len(n) < i & y <= 0); br <- which(seq_len(n) > i & y <= 0)
    c(if (length(bl)) max(bl) else 1L, if (length(br)) min(br) else n)
  }
}
find_hump <- function(rule, y) {
  n <- length(y)
  pk <- which(xs_core >= peak_range[1] & xs_core <= peak_range[2] & seq_len(n) > 1 & seq_len(n) < n &
                y >= c(-Inf, y[-n]) & y >= c(y[-1], -Inf))
  cand <- rbindlist(lapply(pk, function(i) {
    b <- bounds(rule, y, i)
    if (is.null(b) || b[2] - b[1] < 3) return(NULL)
    v1 <- xs_core[b[1]]; v2 <- xs_core[b[2]]
    data.table(peak = xs_core[i], v1 = v1, v2 = v2, excess = sum(rule_weights(rule, v1, v2) * y))
  }))
  if (!nrow(cand)) NULL else cand[which.max(excess)]
}
curv_core <- function(f) {
  C <- as.vector(f$bases$C %*% f$coef[f$block == "C"]); C[match(xs_core, f$spec$cohort_grid)]
}

humps <- rbindlist(lapply(rules, function(rule) rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  f <- fits[[paste(ctry, sx, "all", sep = "|")]]
  C <- curv_core(f); y <- detrend(xs_core, C)
  h <- find_hump(rule, y)
  alt <- xs_core %between% c(1925, 1985); ya <- rep(-Inf, length(xs_core)); ya[alt] <- detrend(xs_core[alt], C[alt])
  pa <- which(alt & xs_core >= peak_range[1] & xs_core <= peak_range[2])
  peak_alt <- if (length(pa)) xs_core[pa][which.max(ya[pa])] else NA_real_
  if (is.null(h)) return(data.table(rule = rule, country = ctry, sex = sx, peak = NA_real_, peak_alt_detrend = peak_alt))
  ic <- which(f$block == "C")
  Bc <- f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
  a <- as.vector(rule_weights(rule, h$v1, h$v2) %*% Bc)
  est <- sum(a * f$coef[ic]); se <- sqrt(as.numeric(t(a) %*% f$vcov[ic, ic] %*% a))
  data.table(rule = rule, country = ctry, sex = sx, peak = h$peak, v1 = h$v1, v2 = h$v2, excess = est, se = se,
             p_one_sided = pnorm(est / se, lower.tail = FALSE), peak_alt_detrend = peak_alt)
}), fill = TRUE)), fill = TRUE)), fill = TRUE)
humps[, hump := !is.na(peak) & excess > 0 & p_one_sided < 0.05]
fwrite(humps, paste0("output/tables/boomer_humps", sfx, ".csv"))
print(humps[, .(rule, country, sex, peak, cohorts = paste0(v1 + 1, "-", v2 - 1), pct = round(100 * excess, 1),
                lo = round(100 * (excess - 1.96 * se), 1), hi = round(100 * (excess + 1.96 * se), 1), p = signif(p_one_sided, 2),
                peak_alt_detrend, hump)])

# ---- 2. split into causes --------------------------------------------------------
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
  list(k_est = kappa_mat(est), k_sims = lapply(seq_len(ndraw), function(d) kappa_mat(sims[, , d])))
}
sel_all <- humps[hump == TRUE]
setups <- list()
for (i in seq_len(nrow(sel_all))) {
  key <- paste(sel_all$country[i], sel_all$sex[i])
  if (is.null(setups[[key]])) setups[[key]] <- cause_setup(sel_all$country[i], sel_all$sex[i])
}
split <- rbindlist(lapply(seq_len(nrow(sel_all)), function(i) {
  h <- sel_all[i]; su <- setups[[paste(h$country, h$sex)]]
  wv <- rule_weights(h$rule, h$v1, h$v2)
  pt <- as.vector(wv %*% su$k_est)
  sm <- sapply(su$k_sims, function(k) as.vector(wv %*% k))
  sm <- rbind(sm, colSums(sm))
  data.table(rule = h$rule, country = h$country, sex = h$sex, peak = h$peak, v1 = h$v1, v2 = h$v2, all_cause_model = h$excess,
             cause = c(cs, "total"), contrib = c(pt, sum(pt)), lo = apply(sm, 1, quantile, 0.025), hi = apply(sm, 1, quantile, 0.975))
}))
split[, share := contrib / contrib[cause == "total"], by = .(rule, country, sex)]
fwrite(split, paste0("output/tables/boomer_penalty_by_cause", sfx, ".csv"))
for (r in rules) {
  cat("\n== rule:", r, "| shares of the hump (%)\n")
  print(dcast(split[rule == r], cause ~ country + sex, value.var = "share", fun.aggregate = function(v) round(100 * v)))
  print(split[rule == r & cause == "total", .(country, sex, sum_causes = round(100 * contrib, 1), all_cause_model = round(100 * all_cause_model, 1))])
}

# ---- 3. figures ----------------------------------------------------------------
lab_cause <- c(total = "Total (sum of causes)", infectious = "Other infectious", hiv = "HIV/AIDS", lung_cancer = "Lung cancer", other_neoplasms = "Other neoplasms",
               diabetes = "Diabetes", circulatory = "Circulatory", respiratory = "Respiratory", liver = "Liver (cirrhosis)",
               other_digestive = "Other digestive", ill_defined = "Ill-defined", transport = "Transport", overdose = "Drug overdose",
               suicide = "Suicide", homicide = "Homicide", other_external = "Other external", other = "Other")
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
stopifnot(all(cs %in% names(lab_cause)), all(ctrys %in% names(lab_ctry)))
ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), legend.position = "top",
        legend.justification = "left", strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
src <- if (end == 2019L) paste0("WHO Mortality Database and WPP 2024; APC models 1979-2019 (Spain 1980-, Colombia 1984-), ", who_age_lab, ".") else
  paste0("SENSITIVITY with the crisis years: APC models from 1979 to each country's last year (2022-2024), COVID-19 deaths in respiratory. WHO Mortality Database, WPP 2024; ", who_age_lab, ".")
rule_txt <- c(troughs = "Hump bounded by the troughs on either side; size = mean excess over the chord between them",
              crossing = "Hump = cohorts above the reference (1915-1995 cohort trend); size = mean excess over it")
sex_lab <- function(sx) fifelse(sx == "m", "men", "women")
lv_panel <- unique(paste(rep(lab_ctry, each = 2), c("men", "women")))

grp <- cause_grp; grp_order <- cause_grp_order; pal8 <- cause_grp_pal; txt8 <- cause_grp_txt
stopifnot(all(cs %in% names(grp)))

cv <- rbindlist(lapply(ctrys, function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  C <- curv_core(fits[[paste(ctry, sx, "all", sep = "|")]])
  data.table(country = ctry, sex = sx, x = xs_core, C_dt = detrend(xs_core, C))
}))))
fac <- function(d) d[, `:=`(sexl = factor(sex, c("m", "f"), c("Men", "Women")), ctryl = factor(lab_ctry[country], lab_ctry))]
shares_all <- list()

for (r in rules) {
  hh <- humps[rule == r & !is.na(peak)]
  sel <- hh[hump == TRUE]
  sp <- split[rule == r]

  # (a) detection
  ref <- rbindlist(lapply(seq_len(nrow(hh)), function(i) {
    y <- cv[country == hh$country[i] & sex == hh$sex[i]]
    if (r == "troughs") data.table(country = hh$country[i], sex = hh$sex[i], x = c(hh$v1[i], hh$v2[i]),
                                   y = y$C_dt[match(c(hh$v1[i], hh$v2[i]), y$x)])
    else data.table(country = hh$country[i], sex = hh$sex[i], x = c(hh$v1[i], hh$v2[i]), y = 0)
  }))
  pk <- cv[hh, on = .(country, sex)][x == peak]
  pk[, label := paste0(v1 + 1, "-", v2 - 1, "\n", sprintf("%+.1f%%", 100 * excess), fifelse(hump, "", " (n.s.)"))]
  for (d in list(hh, ref, pk)) fac(d)
  cvf <- fac(copy(cv))
  pa <- ggplot(cvf, aes(x, 100 * C_dt)) +
    geom_rect(data = hh, aes(xmin = v1, xmax = v2, ymin = -Inf, ymax = Inf, fill = hump), inherit.aes = FALSE) +
    geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) +
    geom_line(linewidth = 0.5, colour = ink) +
    geom_line(data = ref, aes(x, 100 * y), linetype = "22", colour = ink2, linewidth = 0.4) +
    geom_point(data = pk, aes(peak, 100 * C_dt), colour = "#ec4647", size = 1.6) +
    geom_text(data = pk, aes(x = 1917, y = Inf, label = label), hjust = 0, vjust = 1.2, size = 2.4, colour = ink, lineheight = 0.9) +
    facet_grid(sexl ~ ctryl) +
    scale_fill_manual(values = c(`TRUE` = "#cce3fd", `FALSE` = "#efefef"), labels = c(`TRUE` = "Hump (p < 0.05)", `FALSE` = "Not significant"),
                      name = NULL) +
    scale_x_continuous(breaks = c(1920, 1950, 1980)) +
    labs(x = "Birth cohort", y = "All-cause cohort curvature (log points x 100, detrended 1915-1995)",
         title = "Cohort mortality hump detected in each country and sex",
         subtitle = paste0(rule_txt[r], ". Peak (red) in cohorts 1940-75. Label: hump cohorts and excess"),
         caption = src) + th
  ggsave(sprintf("figures/boomer_humps_%s%s.png", r, sfx), pa, width = 19, height = 6, dpi = 200, bg = "white")
  if (!nrow(sel)) next

  hl <- function(d) d[, hlab := factor(paste0(lab_ctry[country], " ", sex_lab(sex), ", cohorts ", v1 + 1, "-", v2 - 1))][
    , hlab := factor(hlab, unique(hlab[order(match(paste(lab_ctry[country], sex_lab(sex)), lv_panel))]))]

  # (b) contributions with intervals
  s <- hl(copy(sp))
  s[, cause := factor(cause, rev(names(lab_cause)), rev(lab_cause))]
  s[, sign := fifelse(lo > 0, "Adds to the hump", fifelse(hi < 0, "Offsets the hump", "Interval includes 0"))]
  s[, hlab2 := factor(sub(", cohorts", "\ncohorts", hlab), sub(", cohorts", "\ncohorts", levels(hlab)))]
  p1 <- ggplot(s, aes(100 * contrib, cause)) +
    geom_vline(xintercept = 0, colour = "#c2c2c2", linewidth = 0.3) +
    geom_errorbar(aes(xmin = 100 * lo, xmax = 100 * hi), width = 0, orientation = "y", colour = ink2, linewidth = 0.4) +
    geom_point(aes(colour = sign, shape = cause == "Total (sum of causes)"), size = 2) +
    scale_colour_manual(values = c("Adds to the hump" = "#ec4647", "Offsets the hump" = "#257de0", "Interval includes 0" = "#999999")) +
    scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
    facet_wrap(~hlab2, nrow = ceiling(nrow(sel) / 20)) +   # one row up to 20 panels (the report), wrapped beyond
    labs(x = "Contribution to the hump (log points x 100, ~ %)", y = NULL, colour = NULL, title = "Cohort mortality hump by cause",
         subtitle = paste0(rule_txt[r], ". Contributions add up to the total"),
         caption = paste(src, "Bars: 95% simulation intervals.")) + th
  ggsave(sprintf("figures/boomer_penalty_by_cause_%s%s.png", r, sfx), p1, width = max(7, 2.1 * ceiling(nrow(sel) / ceiling(nrow(sel) / 20)) + 2), height = 6 * ceiling(nrow(sel) / 20), dpi = 200, bg = "white")

  # (c) proportional bars: shares of the cause groups, net = 100 %
  sg <- sp[cause != "total", .(share = sum(share)), by = .(country, sex, v1, v2, group = factor(grp[cause], grp_order))]
  hl(sg)
  sg[, hlab := factor(hlab, rev(levels(hlab)))]
  setorder(sg, hlab, group)
  sg[, pos := fifelse(share >= 0, cumsum(pmax(share, 0)) - pmax(share, 0) / 2, cumsum(pmin(share, 0)) - pmin(share, 0) / 2), by = hlab]
  shares_all[[r]] <- sg[, .(rule = r, country, sex, hump = hlab, group, share_pct = round(100 * share, 1))]
  p3 <- ggplot(sg, aes(100 * share, hlab, fill = group)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
    geom_text(data = sg[abs(share) >= 0.08], aes(x = 100 * pos, label = sprintf("%.0f", 100 * share), colour = group),
              size = 2.6, show.legend = FALSE) +
    geom_vline(xintercept = 0, colour = ink2, linewidth = 0.35) +
    geom_vline(xintercept = 100, colour = ink2, linewidth = 0.35, linetype = "22") +
    scale_fill_manual(values = pal8, drop = FALSE) + scale_colour_manual(values = txt8) +
    scale_x_continuous(breaks = seq(-100, 300, 25), labels = function(v) paste0(v, "%")) +
    labs(x = "Share of the cohort mortality hump (%)", y = NULL, fill = NULL,
         title = "Share of each cause in the cohort mortality hump",
         subtitle = paste0(rule_txt[r], ".\nShares add up to 100% (dashed). Causes that offset the hump have negative shares, left of 0. Labels: shares of 8% or more"),
         caption = src) +
    th + theme(legend.position = "bottom", panel.grid.major.y = element_blank()) + guides(fill = guide_legend(nrow = 3))
  ggsave(sprintf("figures/boomer_shares_%s%s.png", r, sfx), p3, width = 11, height = 2.8 + 0.45 * nrow(sel), dpi = 200, bg = "white")

  # (d) cohort profile of the contributions, 1915-1995
  dec <- rbindlist(lapply(seq_len(nrow(sel)), function(i) decompose_apc(fits, sel$country[i], sel$sex[i], cs, "cohort", window = core)$by_cause))
  g8 <- dec[, .(kappa_dt = sum(kappa_dt)), by = .(country, sex, x, group = factor(grp[cause], grp_order))]
  tt <- dec[, .(G_dt = sum(kappa_dt)), by = .(country, sex, x)]
  sh <- copy(sel)
  lvp <- lv_panel[lv_panel %in% paste(lab_ctry[sel$country], sex_lab(sel$sex))]
  for (d in list(g8, tt, sh)) d[, panel := factor(paste(lab_ctry[country], sex_lab(sex)), lvp)]
  p2 <- ggplot() +
    geom_rect(data = sh, aes(xmin = v1, xmax = v2, ymin = -Inf, ymax = Inf), fill = "#efefef") +
    geom_col(data = g8, aes(x, 100 * kappa_dt, fill = group), width = 1, colour = "white", linewidth = 0.05) +
    geom_line(data = tt, aes(x, 100 * G_dt), linewidth = 0.5, colour = ink) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = ink2) +
    facet_wrap(~panel, ncol = min(3, nrow(sel))) + scale_fill_manual(values = pal8) +
    labs(x = "Birth cohort", y = "Contribution to all-cause cohort curvature (log points x 100)", fill = NULL,
         title = "All-cause cohort curvature split into causes, cohorts 1915-1995",
         subtitle = paste0("Bars add up to the line (detrended over 1915-1995). Shaded: the hump (", r, " rule)"), caption = src) +
    th + theme(legend.position = "bottom")
  ggsave(sprintf("figures/boomer_decomp_cohort_%s%s.png", r, sfx), p2, width = 11, height = 3.2 * ceiling(nrow(sel) / 3) + 1.5, dpi = 200, bg = "white")
}
fwrite(rbindlist(shares_all), paste0("output/tables/boomer_shares", sfx, ".csv"))
say("boomer decomposition written")

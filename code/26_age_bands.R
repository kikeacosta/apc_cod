# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 26. Refinement (b): is the cohort excess the same at young and older ages?
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# every cause model is refitted on ages 20-49 and on 50-79 separately (own
# drift, period and cohort effects) and G and its cause split are built in each
# band. extends part 2 of 22 from the all-cause model to G and to causes
# (1) test   per cause: do the bands need different cohort curvatures, when
#            each already has its own drift and period curvature? F test
#            (quasi-Poisson) of age + band x (drift + period) + cohort
#            against + band x cohort
# (2) shape  correlation of G between bands over the cohorts seen in both
#            (about 1932-1967), detrended over those cohorts
# (3) excess of the boom-era runs of 18 in each band
#              own     against the trend of the band's own cohorts
#                      (20-49: about 1932-1995, 50-79: 1915-1967). the two
#                      references differ, so compare signs, not sizes
#              common  same cohorts and same reference in both bands, so the
#                      difference can be tested; but only curvature within
#                      1932-1967 is left, and a run covering most of those
#                      cohorts has little contrast
#            only the part of a run seen in the band is used
#            benchmark (inv): the excess the band would show if the cohort
#            curvatures of the full 20-79 model held at every age (its C_k
#            with the band's deaths, cohorts and reference). a run at the end
#            of a band's cohorts is partly taken up by the trend, so a small
#            excess at 50-79 means a weaker effect only if inv is larger
# NB the level and the linear cohort trend of each band are not identified
#    against each other: a penalty that is constant over the cohorts of a band
#    cannot be seen
# run     Rscript code/26_age_bands.R [cut]    (after 14, 18; cut = 50, or 45 as
#         a sensitivity, outputs "_cut45")
# output  output/tables/refine_bands_{test,shape,excess,curves}<sfx>.csv;
#         figures/refine_bands<sfx>.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R"); source("code/refine_functions.R")
stopifnot(identical(who_age_lim, c(20L, 80L)), who_ctry_sfx == "", who_tgt_sfx == "")
args <- commandArgs(TRUE); cut <- if (length(args)) as.integer(args[1]) else 50L; sfx <- if (cut == 50L) "" else paste0("_cut", cut)
bl <- c(young = sprintf("20-%d", cut - 1L), old = sprintf("%d-79", cut))
runs18 <- fread("output/tables/disadv_cohorts.csv")[disadvantaged == TRUE & type %in% c("boom-era", "partly boom-era")]
cs <- setdiff(who_causes, "covid"); pops <- CJ(country = who_ctrys, sex = c("m", "f"), sorted = FALSE)
one_pop <- function(ct, sx) {
  key <- function(k) paste(ct, sx, k, sep = "|"); grp <- unname(cause_grp[cs])
  # (1) interaction test
  test <- rbindlist(lapply(c("all", cs), function(k) {
    f <- fits[[key(k)]]; if (!is_live(f)) return(NULL)
    d <- f$data; X <- apc_matrix(d$age, d$year, f$spec, "APC"); b <- attr(X, "block"); o <- as.numeric(d$age >= cut)
    X1 <- cbind(X, X[, b %in% c("d", "P")] * o); X2 <- cbind(X1, X[, b == "C"] * o)
    g <- lapply(list(X1, X2), function(Z) suppressWarnings(glm.fit(Z, d$deaths, offset = log(d$pop), family = poisson(), control = glm.control(maxit = 100))))
    df2 <- nrow(d) - g[[2]]$rank; ddf <- g[[2]]$rank - g[[1]]$rank; mu <- g[[2]]$fitted.values
    phi <- max(1, sum((d$deaths - mu)^2 / mu) / df2); Fs <- (g[[1]]$deviance - g[[2]]$deviance) / ddf / phi
    data.table(country = ct, sex = sx, cause = k, F = Fs, df1 = ddf, df2 = df2, p = pf(Fs, ddf, df2, lower.tail = FALSE), conv = g[[1]]$converged && g[[2]]$converged)
  }))
  # band fits and G
  B <- lapply(c(young = 0, old = 1), function(o) {
    fb <- list()
    for (k in cs) {
      d <- fits[[key(k)]]$data[(age >= cut) == o, .(age, year, deaths, pop)]
      if (sum(d$deaths) == 0) { fb[[key(k)]] <- list(zero = TRUE); next }
      fb[[key(k)]] <- suppressWarnings(apc_fit(d, apc_spec(d, age_basis = "factor")))
    }
    x <- sort(unique(fits[[key("all")]]$data[(age >= cut) == o, year - age])); x <- x[x >= 1915 & x <= 1995]; stopifnot(all(diff(x) == 1))
    list(x = x, su = G_setup(fb, ct, sx, cs, x, joint_cohort_vcov(fb, ct, sx, cs)), conv = all(vapply(fb, function(f) isTRUE(f$zero) || f$converged, NA)))
  })
  G_inv <- lapply(B, function(b) {
    D <- sapply(cs, function(k) { f <- fits[[key(k)]]; if (!is_live(f)) return(numeric(length(b$x))); f$data[(age >= cut) == identical(b, B$old), .(D = sum(fitted)), by = .(x = year - age)][match(b$x, x), D] })
    C <- sapply(cs, function(k) { f <- fits[[key(k)]]; if (!is_live(f)) return(numeric(length(b$x))); as.vector(f$bases$C %*% f$coef[f$block == "C"])[match(b$x, f$spec$cohort_grid)] })
    log(rowSums(D) / rowSums(D * exp(-C)))
  })
  xc <- intersect(B$young$x, B$old$x)
  Mc <- detrend_matrix(xc); g <- lapply(B, function(b) { i <- match(xc, b$x); list(e = Mc %*% b$su$G_est[i], s = Mc %*% b$su$G_sims[i, ]) })
  rs <- vapply(seq_len(ncol(g$young$s)), function(d) cor(g$young$s[, d], g$old$s[, d]), 1)
  shape <- data.table(country = ct, sex = sx, cohorts = paste(range(xc), collapse = "-"), r = cor(g$young$e, g$old$e)[1], r_lo = quantile(rs, .025), r_hi = quantile(rs, .975),
                      sd_young = sd(g$young$e), sd_old = sd(g$old$e), conv = B$young$conv && B$old$conv)
  curves <- rbindlist(lapply(names(B), function(n) { b <- B[[n]]; Mb <- detrend_matrix(b$x)
    data.table(country = ct, sex = sx, band = n, x = b$x, G_dt = as.vector(Mb %*% b$su$G_est), se = apply(Mb %*% b$su$G_sims, 1, sd)) }))
  # (3) excess
  ex <- rbindlist(lapply(which(runs18$country == ct & runs18$sex == sx), function(j) rbindlist(lapply(c("own", "common"), function(rf) {
    z <- lapply(names(B), function(n) {
      b <- B[[n]]; x <- if (rf == "own") b$x else xc; inr <- x >= runs18$first[j] & x <= runs18$last[j]
      if (sum(inr) < 5 || sum(!inr) < 5) return(NULL)
      wv <- colMeans(detrend_matrix(x)[inr, , drop = FALSE]); i <- match(x, b$x)
      k <- c(tapply(as.vector(wv %*% b$su$k_est[i, ]), grp, sum)); ks <- apply(b$su$k_sims[i, , ], 3, function(m) c(tapply(as.vector(wv %*% m), grp, sum)))
      list(n = n, inv = sum(wv * G_inv[[n]][i]), k = c(total = sum(k), k), ks = rbind(colSums(ks), ks), part = paste(range(x[inr]), collapse = "-"))
    })
    z <- Filter(Negate(is.null), z); if (!length(z)) return(NULL)
    o <- rbindlist(lapply(z, function(q) data.table(id = runs18$id[j], ref = rf, band = q$n, part = q$part, group = names(q$k), inv = c(q$inv, rep(NA, length(q$k) - 1)), contrib = q$k, lo = apply(q$ks, 1, quantile, .025), hi = apply(q$ks, 1, quantile, .975))))
    if (rf == "common" && length(z) == 2) { dk <- z[[2]]$ks - z[[1]]$ks
      o <- rbind(o, data.table(id = runs18$id[j], ref = rf, band = "old-young", part = z[[1]]$part, group = names(z[[1]]$k), inv = c(z[[2]]$inv - z[[1]]$inv, rep(NA, length(z[[1]]$k) - 1)), contrib = z[[2]]$k - z[[1]]$k, lo = apply(dk, 1, quantile, .025), hi = apply(dk, 1, quantile, .975))) }
    o
  }))))
  list(test = test, shape = shape, ex = ex, cv = curves)
}
out <- par_pops(pops, one_pop, nw = 4, export = c("runs18", "cs", "cut"))
for (n in c("test", "shape", "ex", "cv")) assign(n, rbindlist(lapply(out, `[[`, n), fill = TRUE))
fwrite(test, paste0("output/tables/refine_bands_test", sfx, ".csv")); fwrite(shape, paste0("output/tables/refine_bands_shape", sfx, ".csv"))
fwrite(ex, paste0("output/tables/refine_bands_excess", sfx, ".csv")); fwrite(cv, paste0("output/tables/refine_bands_curves", sfx, ".csv"))
options(width = 200)
say("not converged: test", test[, sum(!conv)], "| band fits, populations:", shape[, sum(!conv)], "| largest |G_dt|", round(cv[, max(abs(G_dt))], 2))
say("(1) band x cohort interaction, p < 0.01, by cause")
print(test[, .(n_sig = sum(p < .01), n = .N, median_F = round(median(F), 1)), by = cause])
say("(2) correlation of G between", bl[1], "and", bl[2])
print(shape[, .(country, sex, cohorts, r = round(r, 2), ci = sprintf("%.2f, %.2f", r_lo, r_hi), sd_young = round(100 * sd_young, 1), sd_old = round(100 * sd_old, 1))])
say("(3) excess of the boom-era runs by band (log points x 100, 95 % interval) [inv: if the cohort effect were the same at all ages]")
stopifnot(ex[, abs(sum(contrib[group != "total"]) - contrib[group == "total"]), by = .(id, ref, band)][, max(V1)] < 1e-8)   # causes add up
ex[, txt := sprintf("%.1f (%.1f, %.1f) [%.1f]", 100 * contrib, 100 * lo, 100 * hi, 100 * inv)]
print(dcast(ex[group == "total"], id ~ ref + band, value.var = "txt"), nrows = 50)
say("cause groups, own reference, contributions of 1 log point or more in either band")
q <- dcast(ex[group != "total" & ref == "own"], id + group ~ band, value.var = "contrib")
print(q[pmax(abs(young), abs(old), na.rm = TRUE) >= .01 & id %in% c("spain_m_1943_1976", "usa_m_1951_1966", "france_f_1947_1976"), .(id, group, young = round(100 * young, 1), old = round(100 * old, 1))])

pl <- pop_facets(copy(cv)); pl[, vl := factor(band, names(bl), paste("Ages", bl))]
p <- ggplot(pl, aes(x, 100 * G_dt, colour = vl, fill = vl)) + annotate("rect", xmin = 1945.5, xmax = 1964.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) + geom_ribbon(aes(ymin = 100 * (G_dt - 1.96 * se), ymax = 100 * (G_dt + 1.96 * se)), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.5) + facet_grid(sexl ~ ctryl) + scale_colour_manual(values = c("#f47230", "#257de0"), name = NULL, aesthetics = c("colour", "fill")) +
  scale_x_continuous(breaks = c(1920, 1950, 1980)) +
  labs(x = "Birth cohort", y = "Cohort curvature, G (log points x 100)", title = "Cohort curvature implied by the causes, by age band",
       subtitle = "Each band against the linear trend of its own cohorts; 95% band with errors correlated across causes. Grey: cohorts 1946-1964",
       caption = "WHO Mortality Database and WPP 2024; APC models 1979-2019.") + ref_theme
ggsave(paste0("figures/refine_bands", sfx, ".png"), p, width = 19, height = 6, dpi = 200, bg = "white")
say("age bands written")

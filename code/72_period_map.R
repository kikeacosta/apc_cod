# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 72. Good and bad periods in years of progress: the map of 71 for calendar years
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31. every group of nine years against the nine on each side, all ages together, from the
# period curves of the models of 70. weights and yearly trend T of the main rise as in 71 (UK women: their
# fall), so years mean the same in the two maps. two differences with the map of 71: HIV/AIDS is out (its
# deaths start from none), and the weights are one set per population instead of one per group. for a fair
# comparison of sizes the cohort side is computed again here in the same way (rows dim = cohort)
# clear   beyond crit x se for all centres of the population together (max |z|, as for cohorts in 49)
# out     the step at the change to ICD-10 is a term of its own: a real sudden change in that year is lost too
# run     H_WEIGHTS=symmetric Rscript code/72_period_map.R     (after 70 fit and 71 tables; about a minute)
# output  data_inter/period_model_ukf.rds (UK women, not in 70), output/tables/period_scan.csv, figures/period_map.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); fs <- c("apc", "decomp", "refine", "joint", "index", "dynamic"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); options(width = 200); stopifnot(h_sym)
uk_file <- "data_inter/period_model_ukf.rds"
if (!file.exists(uk_file)) {        # the same function as in 70, read from there so that the two cannot differ
  L <- readLines("code/70_period_beside_cohort.R"); a <- grep("^fit_both <- ", L); b <- a + which(L[-seq_len(a)] == "}")[1]; eval(parse(text = c(L[grep("^block_vcov <- ", L)], L[a:b])))
  y0 <- fread("output/tables/who_coverage.csv")[grepl("^10", list) & country == "uk", min(from)]; F <- readRDS("data_inter/fits_who_mech.rds"); z <- dyn_input(F, "uk", "f", y0); rm(F); saveRDS(fit_both(z), uk_file); say("UK women fitted")
}
mods <- c(readRDS("data_inter/period_models.rds"), list(`uk f` = readRDS(uk_file))); stopifnot(length(mods) == 22, vapply(mods, `[[`, 1L, "bad") == 0); S <- fread("output/tables/turns_stretches.csv"); TR <- fread("output/tables/trend_scan.csv")[, .(trend = trend[1], n = uniqueN(round(trend, 10))), by = .(country, sex)]; stopifnot(TR$n == 1)
con_at <- function(xs, c0) { g <- index_groups(c0, n_grp); index_contrast(xs, g$lo, g$mid, g$hi) }; set.seed(72)
scan_side <- function(x, U, b, V, w) { full <- min(x):max(x); I <- sapply(x, function(v) approx(x, as.numeric(x == v), full)$y); cc <- (min(x) + n_grp + h):(max(x) - n_grp - h); A <- t(sapply(cc, function(c0) con_at(full, c0))) %*% I %*% U; L <- kronecker(t(w), A)
  e <- as.vector(A %*% b %*% w); W <- L %*% V %*% t(L); s <- sqrt(diag(W)); z <- psd_root(W / outer(s, s)) %*% matrix(rnorm(length(s) * 4000), length(s)); data.table(centre = cc, est = e, se = s, crit = unname(quantile(apply(abs(z), 2, max), .95))) }
sc <- rbindlist(lapply(mods, function(m) { s <- S[country == m$country & sex == m$sex][order(-main)][1]; wa <- function(c0) as.vector(index_group_weights(m$D, index_groups(c0, n_grp))); w <- (wa(s$from) + wa(s$to)) / 2; stopifnot(identical(colnames(m$D), colnames(m$bP))); w <- w * (colnames(m$bP) != "hiv")
  cbind(country = m$country, sex = m$sex, rbind(cbind(dim = "period", scan_side(m$yr, m$UP, m$bP, m$VP, w)), cbind(dim = "cohort", scan_side(m$xs, m$UC, m$bC, m$VC, w)))) }))
sc <- TR[, .(country, sex, trend)][sc, on = .(country, sex)][, `:=`(years = -est / trend, clear = abs(est) > crit * se)]
chk <- sc[dim == "period", .(rms = sqrt(mean(est^2))), by = .(country, sex)][fread("output/tables/period_size.csv")[cause == "total"], on = .(country, sex)]; stopifnot(nrow(chk) == 21, chk[, max(abs(rms - rms_period))] < 1e-8)      # same bends as script 70
fwrite(sc, "output/tables/period_scan.csv"); say("largest period and cohort bends, years of progress")
print(sc[, .(low = round(min(years), 1), at = centre[which.min(years)], high = round(max(years), 1), at2 = centre[which.max(years)], clear = sum(clear), n = .N), by = .(country, sex, dim)], nrows = 60); print(sc[, .(rms_years = round(sqrt(mean(years^2)), 2), largest = round(max(abs(years)), 1), clear = round(mean(clear), 2)), by = dim])
nm <- c(usa = "USA", canada = "Canada", australia = "Australia", uk = "UK", france = "France", belgium = "Belgium", netherlands = "Netherlands", italy = "Italy", spain = "Spain", hungary = "Hungary", japan = "Japan"); ink <- "#191919"; ink2 <- "#666666"; sxl <- c(m = "Men", f = "Women"); lim <- 10
d <- sc[dim == "period", .(row = factor(nm[country], rev(nm)), sx = factor(sxl[sex], sxl), centre, years, trend, clear)]; pk <- d[clear == TRUE][order(sx, row, centre)][, seg := rleid(sign(years), centre - seq_len(.N)), by = .(row, sx)][, .SD[which.max(abs(years))], by = .(row, sx, seg)]; tx <- unique(d[, .(row, sx, lab = sub("-", "\u2212", sprintf("%.1f%%", 100 * trend)))])
p <- ggplot(d, aes(centre, row)) + geom_tile(aes(fill = pmax(pmin(years, lim), -lim), alpha = clear), height = .82, width = 1) + geom_text(data = pk, aes(x = pmin(pmax(centre, 1992.3), 2005.7), label = sub("-", "\u2212", sprintf("%+.1f", years)), colour = abs(years) > 5), size = 2.2, show.legend = FALSE) + geom_text(data = tx, aes(x = 2006.9, label = lab), hjust = 0, size = 2.3, colour = ink2) + scale_colour_manual(values = c(`FALSE` = ink, `TRUE` = "white")) +
  scale_fill_gradient2(low = "#1c5cab", mid = "#f0efec", high = "#c0322d", limits = c(-lim, lim), breaks = c(-10, -5, 0, 5, 10), labels = c("10+ gained", "5", "0", "5", "10+ lost"), name = "Years of average progress (same scale as the cohort map)") + scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = .35), guide = "none") + facet_wrap(~sx, nrow = 1) + scale_x_continuous(breaks = seq(1992, 2006, 2), expand = expansion(add = c(.3, 2.2))) +
  guides(fill = guide_colourbar(barwidth = unit(6.5, "cm"), barheight = unit(.25, "cm"), title.position = "top")) + labs(title = "Good and bad periods: each group of nine calendar years against the nine on each side", x = "Year at the centre of the group. Right: average change of mortality per year. Pale: not clearly different from zero", y = NULL) +
  theme_minimal(base_size = 8) + theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8, colour = ink), axis.text = element_text(colour = ink2, size = 7), axis.text.y = element_text(colour = ink, size = 7.4), axis.title = element_text(colour = ink2, size = 7.4), legend.text = element_text(size = 7, colour = ink), legend.title = element_text(size = 7.2, colour = ink), legend.position = "top", legend.justification = "left", plot.title = element_text(size = 8.6, face = "bold", colour = ink), plot.title.position = "plot")
ggsave("figures/period_map.png", p, width = 19, height = 10, units = "cm", dpi = 300, bg = "white"); say("table and figure written")

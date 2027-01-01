# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 61. Size of the population error in the quantities of the supplement (70 to 72)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31. 59 gives the error of H. the supplement also reports quantities that are not H, and an error in
# the population enters each in its own way. same rule as 59: what the difference between WPP and the WHO
# population would produce alone, root mean square, at least the median of the 11 countries
# trend    yearly change at a given age: slope over years of log(WHO / WPP), age groups held fixed. one number
#          per country and sex
# level    difference between the mean cohort effect of two groups of nine cohorts, `gap` cohorts apart (progress
#          of 71): the same difference in the cohort curve f of 56, over all pairs with both centres in
#          1930-1969. one value per gap found in 53
# period   nine years against the nine on each side (72): the same contrast in the year effects of the fit of 56
# rho      correlation of the period error between centres, by distance, as in 59
# output   output/tables/poperr_supplement.csv, poperr_period_rho.csv
# run      Rscript code/61_population_error_supplement.R      (after 53 and 56; seconds). read by 71 and 72
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "dynamic")) source(paste0("code/", f, "_functions.R")); options(width = 200)
q <- fread("data_inter/pop_who_countries.csv.gz")[country %in% setdiff(who_index_ctrys, "colombia") & age %between% c(20, 75) & year <= 2019 & !is.na(pop_who) & pop_who > 0, .(country, sex, year, age, r = log(pop_who / pop), co = year - age - 2L)]
q[, n := .N, by = .(country, sex, co)]; q <- q[n >= 3]
tr <- q[, .(own = abs(coef(lm(r ~ factor(age) + year))[["year"]]), n = uniqueN(year)), by = .(country, sex)][, `:=`(kind = "trend", gap = NA_integer_)]
R <- fread("output/tables/latam_cohort_ratio.csv")[set == "others"]; gaps <- fread("output/tables/turns_stretches.csv")[country != "colombia", sort(unique(to - from))]
lv <- R[, rbindlist(lapply(gaps, function(g) { m9 <- function(c0) { k <- cohort %in% (c0 - h):(c0 + h); if (sum(k) < 5) NA_real_ else mean(f[k]) }; c0 <- 1930:(1969 - g); v <- vapply(c0 + g, m9, 1) - vapply(c0, m9, 1); data.table(gap = g, own = sqrt(mean(v^2, na.rm = TRUE)), n = sum(!is.na(v))) })), by = .(country, sex)][n >= 8][, kind := "level"]
Y <- q[, { m <- lm(r ~ factor(age) + factor(year) + factor(co)); k <- coef(m)[grepl("year", names(coef(m)))]; k[is.na(k)] <- 0; y <- sort(unique(year)); full <- min(y):max(y); .(year = full, g = approx(y, residuals(lm(c(0, k) ~ y)), full)$y) }, by = .(country, sex)]
I <- Y[, { cc <- (min(year) + n_grp + h):(max(year) - n_grp - h); if (max(year) - min(year) < 2 * (n_grp + h)) NULL else { mw <- function(s) mean(g[year %in% s]); .(centre = cc, implied = vapply(cc, function(c0) { z <- index_groups(c0, n_grp); mw(z$mid) - (mw(z$lo) + mw(z$hi)) / 2 }, 1)) } }, by = .(country, sex)]
pe <- I[, .(own = sqrt(mean(implied^2)), n = .N), by = .(country, sex)][n >= 8][, `:=`(kind = "period", gap = NA_integer_)]
all <- CJ(country = setdiff(who_index_ctrys, "colombia"), sex = c("m", "f")); fill <- function(d) d[all, on = .(country, sex)]
s <- rbind(fill(tr)[, `:=`(kind = "trend")], fill(pe)[, `:=`(kind = "period")], rbindlist(lapply(gaps, function(g0) fill(lv[gap == g0])[, `:=`(gap = g0, kind = "level")]), use.names = TRUE), use.names = TRUE)
s[, floor := median(own, na.rm = TRUE), by = .(kind, gap)][, sigma := pmax(own, floor, na.rm = TRUE)]; stopifnot(!anyNA(s$sigma)); setcolorder(s, c("kind", "gap", "country", "sex")); fwrite(s, "output/tables/poperr_supplement.csv")
J <- pe[, .(country, sex, own)][I, on = .(country, sex), nomatch = NULL][, u := implied / own]
rho <- J[J, on = .(country, sex), allow.cartesian = TRUE][, .(r = sum(u * i.u) / sqrt(sum(u^2) * sum(i.u^2)), n = .N), by = .(lag = abs(centre - i.centre))][order(lag)]; fwrite(rho, "output/tables/poperr_period_rho.csv")
say("trend, % a year"); print(dcast(s[kind == "trend"], country ~ sex, value.var = c("own", "sigma"), fun.aggregate = function(x) round(100 * x, 3))); say("period, log points x 100"); print(dcast(s[kind == "period"], country ~ sex, value.var = c("own", "sigma", "n"), fun.aggregate = function(x) round(100 * x, 2)))
say("level, by gap: floor"); print(unique(s[kind == "level", .(gap, floor = round(100 * floor, 2))])); print(dcast(s[kind == "level" & gap %in% c(12, 16, 22)], country + sex ~ gap, value.var = "own", fun.aggregate = function(x) round(100 * x, 2))); say("period, correlation by distance:", rho[, paste0(lag, ": ", round(r, 2), " (", n, ")", collapse = ", ")])

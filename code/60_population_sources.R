# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 60. Latin America: H with every population source at hand
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# as 56: a population larger than WPP by f(c) in cohort c gives H - contrast of f. sources
#   who      reported to WHO (56; DANE in Colombia): official estimates, years to 1986-1996
#   census   counts of the censuses, five-year ages, from LAMBdA (files put there by the user, 2026-12-31; Colombia:
#            copy kept with colombia_homicidios): no projection, but undercount and age heaping. Mexico
#            and Brazil: no files yet. census dates against 1 July of WPP: up to half a year, left as they are
#   gbd      GBD 2019 (IHME), single ages, every third year 1990-2017 and 2019: another reconstruction, partly of the same censuses
#   hmd      Chile only, exposures of the Human Mortality Database, 1992-2019: built from the censuses, not from the
#            official projections. the models of Chile are also fitted again with them (refit), beside WPP in the same years
# f        who, gbd, hmd: cohort means after an additive age, year and cohort fit. census: few cells, so a
#          smooth cohort term (REML) beside free ages and years; ages 20-79, cohorts of the middle of the
#          five years. a constant undercount or heaping by age goes to age, not to f
# pool     mean of H over the sources, WPP included. band: noise of deaths (x 1.25) + sigma^2; sigma: root mean
#          square over the centres of the standard deviation between sources, at least the median of the 11 other
#          countries (59); critical value of 59. only with two or more sources besides WPP. the sources share
#          censuses, so sigma can still be too small
# spread   largest minus smallest H over the sources, WPP included
# agree    all sources (two or more besides WPP, otherwise not known) give H of the same sign, at least half of the WPP one
# the LAMBdA and GBD files are not in the repository (their terms): only f and H are written
# output   data_inter/gbd_pop_latam.rds (not in git), output/tables/popsource_{cohort,scan,groups,chile_refit,chile_relative}.csv, figures/popsource_scan.png
# run      Rscript code/60_population_sources.R     (after 55, 56, 57 and 59; 1 min, 3 more the first time, when it reads GBD)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "dynamic", "latam")) source(paste0("code/", f, "_functions.R")); options(width = 200)
dir_lam <- "C:/Users/kikep/gits/apc_cod/data/lambda/"; dir_col <- "C:/Users/kikep/gits/colombia_homicidios/data_input/historical/"; dir_gbd <- "I:/My Drive/gits_drive/violent_mort/data_input/pop/"
w <- fread(paste0(dir_wpp, "WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz"), select = c("ISO3_code", "Time", "AgeGrpStart", "PopMale", "PopFemale"), encoding = "UTF-8")[ISO3_code %in% latam_iso3 & Time %between% c(1979, 2019) & AgeGrpStart %between% c(20, 79)]
w <- melt(w, id.vars = c("ISO3_code", "Time", "AgeGrpStart"), value.name = "wpp")[, .(country = names(latam_iso3)[match(ISO3_code, latam_iso3)], year = Time, sex = fifelse(variable == "PopMale", "m", "f"), age = as.integer(AgeGrpStart), wpp = 1000 * wpp)]
line_out <- function(co, f) residuals(lm(f ~ co))
# ---- censuses ------------------------------------------------------------------------------------
lf <- CJ(country = c("argentina", "chile", "costa_rica", "uruguay", "colombia", "mexico", "brazil"), sex = c("m", "f"))[, file := paste0(fifelse(country == "colombia", paste0(dir_col, "lambda_"), dir_lam), c(argentina = "Arg", chile = "Chi", costa_rica = "Cos", uruguay = "Uru", colombia = "Col", mexico = "Mex", brazil = "Bra")[country], "_Pop", sex, ".txt")][file.exists(file)]
cs <- rbindlist(lapply(seq_len(nrow(lf)), function(i) { x <- unique(fread(lf$file[i])); setnames(x, c("year", "age", "pop")); stopifnot(x[year >= 1980, .N, by = .(year, age)][, all(N == 1)]); cbind(lf[i, .(country, sex)], x[year %between% c(1980, 2019) & age %between% c(20, 75)]) }))   # the Chilean file of women repeats every row
stopifnot(cs$age %% 5 == 0, cs[, .N, by = .(country, sex, year)][, all(N == 12)]); cs <- w[, .(wpp = sum(wpp)), by = .(country, sex, year, age = 5L * (age %/% 5L))][cs, on = .(country, sex, year, age)][, `:=`(r = log(pop / wpp), co = year - age - 2.5)]
say("censuses:"); print(cs[, .(censuses = paste(sort(unique(year)), collapse = " "), total_ratio = paste(round(tapply(pop, year, sum) / tapply(wpp, year, sum), 2), collapse = " ")), by = .(country, sex)])
FC <- cs[, { m <- mgcv::gam(r ~ factor(age) + factor(year) + s(co, k = 12), method = "REML"); g <- ceiling(min(co)):floor(max(co)); p <- as.vector(predict(m, data.frame(age = 20, year = year[1], co = g), type = "terms", terms = "s(co)")); .(cohort = as.integer(g), f = line_out(g, p), edf = sum(m$edf) - length(unique(age)) - length(unique(year)) + 1, resid_sd = sqrt(m$sig2)) }, by = .(country, sex)]
say("cohort term of the censuses"); print(unique(FC[, .(country, sex, edf = round(edf, 1), resid_pct = round(100 * resid_sd, 1), range_pct = round(100 * (max(f) - min(f)), 1)), by = .(country, sex)][, .(country, sex, edf, resid_pct, range_pct)]))
# ---- GBD 2019 -------------------------------------------------------------------------------------
ys <- c(seq(1990L, 2017L, 3L), 2019L); td <- tempfile(); dir.create(td); gn <- c(uruguay = "Uruguay", costa_rica = "Costa Rica", chile = "Chile", argentina = "Argentina", mexico = "Mexico", colombia = "Colombia", brazil = "Brazil")
gf <- "data_inter/gbd_pop_latam.rds"; if (!file.exists(gf)) saveRDS(rbindlist(lapply(ys, function(y) { z <- paste0(dir_gbd, "IHME_GBD_2019_POP_", 10L * (y %/% 10L), "_", 10L * (y %/% 10L) + 9L, "_SYA.zip"); f <- utils::unzip(z, files = paste0("IHME_GBD_2019_POP_SYA_", y, "_Y2021M01D28.CSV"), exdir = td); x <- fread(f, showProgress = FALSE)[location_name %in% gn & sex_name %in% c("male", "female", "Male", "Female")]; unlink(f); x[, .(country = names(gn)[match(location_name, gn)], sex = tolower(substr(sex_name, 1, 1)), year = as.integer(year_id), age = suppressWarnings(as.integer(sub(" .*", "", age_group_name))), pop = val)] }))[age %between% c(20, 79)], gf); G <- readRDS(gf)
stopifnot(G[, .N, by = .(country, sex, year)][, all(N == 60) & .N == 14 * length(ys)]); G <- w[G, on = .(country, sex, year, age)][, `:=`(r = log(pop / wpp), co = year - age)]
add_f <- function(G) G[, .SD[co %in% as.integer(names(which(table(co) >= 3)))], by = .(country, sex)][, { m <- lm(r ~ factor(age) + factor(year) + factor(co)); k <- coef(m)[grepl("co", names(coef(m)))]; k[is.na(k)] <- 0; g <- sort(unique(co)); .(cohort = g, f = line_out(g, c(0, k))) }, by = .(country, sex)]
# ---- HMD, Chile ------------------------------------------------------------------------------------
HM <- fread("C:/Users/kikep/gits/apc_cod/data/hmd/Exposures_1x1.txt", skip = 2, colClasses = "character")[, Age := as.integer(sub("\\+", "", Age))][Age %between% c(20, 79) & as.integer(Year) <= 2019]
HM <- melt(HM, id.vars = c("Year", "Age"), measure.vars = c("Female", "Male"), value.name = "pop")[, .(country = "chile", sex = fifelse(variable == "Male", "m", "f"), year = as.integer(Year), age = Age, pop = as.numeric(pop))]; stopifnot(nrow(HM) == 2 * 60 * 28, !anyNA(HM$pop))
HM <- w[HM, on = .(country, sex, year, age)][, `:=`(r = log(pop / wpp), co = year - age)]; FG <- add_f(G); FH <- add_f(HM)
FW <- fread("output/tables/latam_cohort_ratio.csv")[set == "latam", .(country, sex, cohort, f)]
A <- rbindlist(list(who = FW, census = FC[, .(country, sex, cohort, f)], gbd = FG, hmd = FH), idcol = "source"); fwrite(A, "output/tables/popsource_cohort.csv")
# ---- H with every source --------------------------------------------------------------------------
sc <- fread("output/tables/latam_scan.csv")[version == "main", .(country, sex, centre, wpp = H, H_se, crit)]
src <- c("who", "census", "gbd", "hmd"); for (s in src) sc[, (s) := { x <- A[source == s & country == .BY$country & sex == .BY$sex]; wpp - vapply(centre, function(c0) { z <- index_groups(c0, n_grp); if (!nrow(x) || !all(vapply(z, function(k) sum(k %in% x$cohort) >= 5, TRUE))) return(NA_real_); v <- function(k) mean(x[cohort %in% k, f]); v(z$mid) - (v(z$lo) + v(z$hi)) / 2 }, 1) }, by = .(country, sex)]
fwrite(sc, "output/tables/popsource_scan.csv"); r1 <- function(x) round(100 * x, 1)
g <- sc[fread("output/tables/latam_groups.csv")[version == "main", .(country, sex, centre, sign, complete)], on = .(country, sex, centre)]; q <- as.matrix(g[, ..src]); ok <- q * g$sign >= .5 * abs(g$wpp)
g[, `:=`(sources = rowSums(!is.na(q)), spread = apply(cbind(wpp, q), 1, function(x) diff(range(x, na.rm = TRUE))), agree = fifelse(rowSums(!is.na(q)) >= 2, rowSums(!ok, na.rm = TRUE) == 0, NA))]
all_s <- c("wpp", src); fl <- fread("output/tables/poperr_sigma.csv")[set == "others", floor[1]]; sc[, `:=`(k = rowSums(!is.na(.SD)), pool = rowMeans(.SD, na.rm = TRUE), v = apply(.SD, 1, var, na.rm = TRUE)), .SDcols = all_s]; sc[, sigma := pmax(fl, sqrt(mean(v[k >= 3]))), by = .(country, sex)]
cp <- fread("output/tables/poperr_scan.csv")[set == "latam", .(country, sex, centre, se_deaths, crit_pop)]; sc <- cp[sc, on = .(country, sex, centre)]; stopifnot(sc[, max(abs(se_deaths - H_se))] < 1e-8); sc[k >= 3, `:=`(pool_lo = pool - crit_pop * sqrt(se_deaths^2 + sigma^2), pool_hi = pool + crit_pop * sqrt(se_deaths^2 + sigma^2))]; fwrite(sc, "output/tables/popsource_scan.csv")
g <- sc[, .(country, sex, centre, sigma, pool = fifelse(k >= 3, pool, NA_real_), pool_lo, pool_hi)][g, on = .(country, sex, centre)][, pool_holds := pool_lo * pool_hi > 0]; fwrite(g, "output/tables/popsource_groups.csv")
say("H with every population, log points x 100"); print(g[complete == TRUE, .(country, sex, centre, wpp = r1(wpp), who = r1(who), census = r1(census), gbd = r1(gbd), hmd = r1(hmd), agree, pool = r1(pool), lo = r1(pool_lo), hi = r1(pool_hi), pool_holds, spread = r1(spread))], nrows = 60)
say("root mean square of H over centres 1935-1960, by source"); print(sc[centre %between% c(1935, 1960), lapply(.SD, function(x) r1(sqrt(mean(x^2, na.rm = TRUE)))), by = .(country, sex), .SDcols = all_s])
say("groups of cohorts of the pooled H outside its band"); print(sc[k >= 3][, `:=`(side = fcase(pool_lo > 0, "penalised", pool_hi < 0, "advantaged", default = "")), by = .(country, sex)][, r := rleid(country, sex, side)][side != "", { j <- which.max(abs(pool)); .(from = min(centre), to = max(centre), centre = centre[j], pool = r1(pool[j]), lo = r1(pool_lo[j]), hi = r1(pool_hi[j])) }, by = .(country, sex, side, r)][, !"r"])
# ---- Chile, models fitted again -----------------------------------------------------------------------
inp <- readRDS("data_inter/latam_input.rds"); ch <- inp$data[version == "main" & country == "chile" & year >= 1992]; h5 <- HM[, .(hp = sum(pop)), by = .(country, sex, year, age = 5L * (age %/% 5L))]
two <- list(wpp = list(data = ch, icd10 = inp$icd10), hmd = list(data = h5[ch, on = .(country, sex, year, age)][, pop := hp][, hp := NULL], icd10 = inp$icd10)); stopifnot(!anyNA(two$hmd$data$pop))
FT <- lapply(two, function(d) lapply(c(m = "m", f = "f"), function(sx) { m <- dyn_fit(latam_dyn_input(d, "chile", sx)); m$V <- m$V * se_scale^2; m }))
RF <- rbindlist(lapply(names(FT), function(p) rbindlist(lapply(FT[[p]], function(m) { dyn_scan(m)$sc[, population := p] })))); fwrite(RF, "output/tables/popsource_chile_refit.csv")
say("Chile, models of 1992-2019 with each population"); print(dcast(RF[centre %in% c(1936, 1938, 1942, 1946, 1950, 1953, 1958, 1962, 1964, 1968)], sex + centre ~ population, value.var = c("H", "state"), fun.aggregate = function(x) if (is.numeric(x)) r1(x) else x))
# each cause against all causes (R of 57) with both populations: how much of a population error really cancels
RR <- rbindlist(lapply(names(FT), function(p) rbindlist(lapply(c("m", "f"), function(sx) { m <- FT[[p]][[sx]]
  rbindlist(lapply(seq(min(m$xs) + n_grp + h, max(m$xs) - n_grp - h), function(c0) { g <- index_groups(c0, n_grp); k <- as.vector(index_contrast(m$xs, g$lo, g$mid, g$hi) %*% m$UC %*% m$b); w <- as.vector(index_group_weights(m$D, g)); data.table(population = p, sex = sx, centre = c0, cause = colnames(m$b), w, H = sum(w * k), R = k - sum(w * k)) })) }))))
RR <- dcast(RR[w >= .02], sex + centre + cause ~ population, value.var = c("H", "R")); fwrite(RR, "output/tables/popsource_chile_relative.csv")
say("Chile, change of H and of R from WPP to HMD, root mean square; by cause"); print(RR[!is.na(R_hmd + R_wpp), .(cor_R = round(cor(R_hmd, R_wpp), 2), d_R = r1(sqrt(mean((R_hmd - R_wpp)^2))), d_H = r1(sqrt(mean((H_hmd - H_wpp)^2)))), by = sex])
print(dcast(RR[!is.na(R_hmd + R_wpp), .(d = r1(sqrt(mean((R_hmd - R_wpp)^2)))), by = .(sex, cause)], cause ~ sex, value.var = "d"))
pk <- fread("output/tables/latam_relative_peaks.csv")[set == "latam" & country == "chile", .(sex, cause, centre, R57 = r1(R))]; print(RR[pk, on = .(sex, cause, centre), .(sex, cause, centre, R57, wpp = r1(R_wpp), hmd = r1(R_hmd))])
nms <- c(wpp = "WPP 2024", who = "Reported to WHO (Colombia: DANE)", census = "Census counts", gbd = "GBD 2019", hmd = "HMD (Chile)"); ink <- "#191919"; ink2 <- "#666666"
z <- melt(sc, id.vars = c("country", "sex", "centre"), measure.vars = names(nms), variable.name = "src")[!is.na(value)][, `:=`(src = factor(nms[as.character(src)], nms), ctry = factor(latam_names[country], latam_names), sx = factor(sex, c("m", "f"), c("Men", "Women")))]
p <- ggplot(z, aes(centre, 100 * value, colour = src, linewidth = src)) + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_line() + facet_grid(sx ~ ctry) + scale_colour_manual(values = setNames(c(ink, "#f47230", "#257de0", "#00b894", "#9c2f86"), nms), name = NULL) + scale_linewidth_manual(values = setNames(c(1.1, .5, .6, .5, .6), nms), name = NULL) + scale_x_continuous(breaks = c(1935, 1950, 1965), labels = c("1935", "'50", "'65")) + labs(x = "Birth cohort at the centre of each group of 9", y = "H (log points x 100)") +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", size = 7.4, colour = ink), axis.text = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.4), legend.position = "top", legend.justification = "left", panel.spacing.x = unit(7, "pt"))
ggsave("figures/popsource_scan.png", p, width = 19, height = 11, units = "cm", dpi = 300, bg = "white"); say("figure written")

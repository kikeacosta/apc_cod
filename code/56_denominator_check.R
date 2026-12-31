# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 56. Is H of a cohort an error in the size of that cohort? WPP against WHO populations
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# an error in the estimated size of a cohort changes its rates by the same factor in every cause. it looks
# like a penalty (cohort counted too small) or an advantage (too large) shared by all causes
# shift    log(population reported to WHO / WPP), ages 20-79, by single years and 5-year age groups, = age +
#          year + cohort f(c). a denominator larger by f(c) moves every cause curve, and H, by -f(c): so
#          with the WHO population H would be H - contrast of f, with the same groups of 9 cohorts.
#          lines in f cancel, as in H. f: mean of the residuals by single cohort, from
#          an additive fit (age, year, cohort)
# reading  the WHO population is another estimate, not the truth: a large shift says that H
#          depends on the source, not which one is right. it covers few years in
#          Latin America (to 1986-1996), so centres need cohorts seen in 3 cells or more
# Colombia the WHO population covers too few years: DANE projections instead (census of 2018, single ages, 1950-),
#          kept with colombia_homicidios. there the models are also fitted again with the DANE
#          population (H_refit), to check that the shift gives the right answer
# same     weight of the causes (of H) that have the sign of H: near 1 when all move together
# input    WHO mort_pop, data_inter/{latam_input,latam_models,H_models_min4}.rds,
#          output/tables/{latam,turns}_groups.csv
# output   output/tables/latam_{denominators,cohort_ratio,denominator_scan}.csv, figures/latam_denominators.png
# run      Rscript code/56_denominator_check.R      (after 55 tables; 1 min)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "dynamic", "latam")) source(paste0("code/", f, "_functions.R")); options(width = 200)
td <- tempfile(); dir.create(td); p <- fread(utils::unzip(file_who_pop, exdir = td), colClasses = "character")[Country %in% names(latam_codes) & Admin1 == "" & SubDiv == "" & Frmat %in% c("00", "01", "02") & Sex %in% c("1", "2") & as.integer(Year) <= 2019]; unlink(td, recursive = TRUE)
p <- melt(p, id.vars = c("Country", "Year", "Sex"), measure.vars = paste0("Pop", 10:21), value.name = "w")[, .(country = latam_codes[Country], year = as.integer(Year), sex = fifelse(Sex == "1", "m", "f"), age = 5L * (as.integer(sub("Pop", "", variable)) - 6L), pop_who = as.numeric(w))]
dane <- fread("C:/Users/kikep/gits/colombia_homicidios/data_input/reference/dane_proyecciones_nacional_1950-2070.csv")[area == "total" & year %between% c(1979, 2019) & age %between% c(20, 79), .(pop_who = sum(population)), by = .(year, sex = substr(sex, 1, 1), age = 5L * (age %/% 5L))][, country := "colombia"]
p <- rbind(p[country != "colombia"], dane, use.names = TRUE); inp <- readRDS("data_inter/latam_input.rds")
a <- p[unique(inp$data[version == "main", .(country, sex, year, age, pop)]), on = .(country, sex, year, age), nomatch = NULL][, set := "latam"]
b <- fread("data_inter/pop_who_countries.csv.gz")[country %in% setdiff(who_index_ctrys, "colombia") & age %between% c(20, 75) & year <= 2019, .(country, sex, year, age, pop, pop_who, set = "others")]
q <- rbind(a, b, use.names = TRUE)[!is.na(pop_who) & pop_who > 0][, `:=`(r = log(pop_who / pop), co = year - age - 2L)]
q[, n := .N, by = .(country, sex, co)]; q <- q[n >= 3]
R <- q[, { m <- lm(r ~ factor(age) + factor(year) + factor(co)); k <- coef(m)[grepl("co", names(coef(m)))]; k[is.na(k)] <- 0; g <- sort(unique(co)); f <- c(0, k); f <- residuals(lm(f ~ g)); .(cohort = g, f = f, years = uniqueN(year), last_year = max(year)) }, by = .(set, country, sex)]
fwrite(R, "output/tables/latam_cohort_ratio.csv")
g <- rbind(fread("output/tables/latam_groups.csv")[version == "main", .(set = "latam", country, sex, centre, sign, H, H_se, crit, complete)], fread("output/tables/turns_groups.csv")[country != "colombia", .(set = "others", country, sex, centre, sign, H, H_se, crit, complete)])
M <- c(setNames(readRDS("data_inter/latam_models.rds"), NULL)[0], { z <- readRDS("data_inter/latam_models.rds"); z <- z[grepl("^main", names(z))]; names(z) <- sub("main", "latam", names(z)); z }, { z <- readRDS("data_inter/H_models_min4.rds"); names(z) <- paste("others", names(z)); z })
for (i in seq_len(nrow(g))) {
  x <- R[set == g$set[i] & country == g$country[i] & sex == g$sex[i]]; z <- index_groups(g$centre[i], n_grp); v <- function(s) mean(x[cohort %in% s, f]); full <- all(vapply(z, function(s) sum(s %in% x$cohort) >= 5, TRUE))
  m <- M[[g[i, paste(set, country, sex)]]]; e <- as.vector(as.vector(index_contrast(m$xs, z$lo, z$mid, z$hi) %*% m$UC) %*% m$b); w <- as.vector(index_group_weights(m$D, z)); stopifnot(abs(sum(w * e) - g$H[i]) < 1e-8)
  set(g, i, "shift", if (full) -(v(z$mid) - (v(z$lo) + v(z$hi)) / 2) else NA_real_); set(g, i, "same", sum(w[sign(e) == g$sign[i]])); set(g, i, "who_to", x$last_year[1])
}
alt <- list(data = p[country == "colombia"][inp$data[version == "main" & country == "colombia"], on = .(country, sex, year, age)][, pop := pop_who][, pop_who := NULL], icd10 = inp$icd10); stopifnot(!anyNA(alt$data$pop)); g[, H_refit := NA_real_]
for (sx in c("m", "f")) { m <- dyn_fit(latam_dyn_input(alt, "colombia", sx)); m$V <- m$V * se_scale^2; z <- dyn_scan(m)$sc; g[set == "latam" & country == "colombia" & sex == sx, H_refit := z$H[match(centre, z$centre)]]; say("Colombia", sx, "with DANE: runs outside the band"); print(z[, r := rleid(state)][state != "neither", { j <- which.max(abs(H)); .(from = min(centre), to = max(centre), centre = centre[j], H = round(100 * H[j], 1)) }, by = .(state, r)]) }
g[, H_who := H + shift][, changed := sign * H_who < crit * H_se]; fwrite(g, "output/tables/latam_denominators.csv")
r1 <- function(x) round(100 * x, 1); say("H with WPP and with the WHO population"); print(g[country == "colombia", .(set, country, sex, centre, H = r1(H), shift = r1(shift), H_who = r1(H_who), H_refit = r1(H_refit), same = round(same, 2), who_to, changed)], nrows = 200)
print(g[, .(groups = .N, tested = sum(!is.na(shift)), lost = sum(changed, na.rm = TRUE), median_abs_shift = r1(median(abs(shift), na.rm = TRUE)), median_abs_H = r1(median(abs(H[!is.na(shift)]))), cor = round(cor(H, -shift, use = "complete.obs"), 2), same = round(median(same), 2)), by = set])
# ---- figure: H of every group of cohorts, and the H that the difference between the two populations would produce -----
sc <- fread("output/tables/latam_scan.csv")[version == "main"]
sc[, implied := { x <- R[set == "latam" & country == .BY$country & sex == .BY$sex]; vapply(centre, function(c0) { z <- index_groups(c0, n_grp); if (!nrow(x) || !all(vapply(z, function(s) sum(s %in% x$cohort) >= 5, TRUE))) return(NA_real_); v <- function(s) mean(x[cohort %in% s, f]); v(z$mid) - (v(z$lo) + v(z$hi)) / 2 }, 1) }, by = .(country, sex)]
fwrite(sc[, .(country, sex, centre, H, H_se, crit, implied)], "output/tables/latam_denominator_scan.csv")
z <- sc[country %in% sc[!is.na(implied), unique(country)]][, `:=`(ctry = factor(latam_names[country], latam_names), sx = factor(sex, c("m", "f"), c("Men", "Women")))]; ink <- "#191919"; ink2 <- "#666666"
z2 <- melt(z, id.vars = c("ctry", "sx", "centre"), measure.vars = c("H", "implied"), variable.name = "line")[!is.na(value)][, line := factor(line, c("H", "implied"), c("H with the WPP population", "Expected only from the difference between the two populations"))]
p <- ggplot(z, aes(centre)) + geom_ribbon(aes(ymin = 100 * (H - crit * H_se), ymax = 100 * (H + crit * H_se)), fill = "#d9d9d9") + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_line(data = z2, aes(y = 100 * value, colour = line, linewidth = line)) +
  scale_colour_manual(values = c(ink, "#f47230"), name = NULL) + scale_linewidth_manual(values = c(.45, .9), name = NULL) + facet_grid(sx ~ ctry) + scale_x_continuous(breaks = c(1935, 1950, 1965), labels = c("1935", "'50", "'65")) +
  labs(x = "Birth cohort at the centre of each group of 9", y = "Log points x 100", caption = "Second population: WHO file (Colombia: DANE). Where both lines coincide, H can be an error in the size of the cohorts.") +
  theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", size = 7.6, colour = ink), axis.text = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.4), legend.position = "top", legend.justification = "left", plot.caption = element_text(colour = ink2, size = 6.4, hjust = 0), panel.spacing.x = unit(8, "pt"))
ggsave("figures/latam_denominators.png", p, width = 19, height = 10, units = "cm", dpi = 300, bg = "white"); say("figure written")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 13. Input for the APC models, WHO countries: deaths by country, sex, cause,
#     year and age group (0, 1-4, 5-9, ..., 80-84, 85+), with WPP exposures
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# same rules as 04_prepare.R: deaths of unknown age, and then of unknown sex,
# are distributed in proportion to the known deaths of the same country,
# year, cause (and sex), so that totals are kept (fallback for cells with no
# known-age death: the age pattern of the same cause, pooled over sexes and
# years). the grid of each country's observed years is filled with zeros.
# age is the lower bound of the group; age_width 1, 4, 5, ..., NA for 85+
# output  data_inter/apc_input_who.rds
#           (country, sex, cause, year, age, age_width, deaths, pop, pop_who);
#           cause "all" added
#         data_inter/apc_input_who.csv.gz (same, for use outside R)
#         output/tables/who_unknown_age_sex.csv (share redistributed)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
d <- fread("data_inter/deaths_who.csv.gz")
pop <- fread("data_inter/pop_who_countries.csv.gz")

unk <- d[, .(deaths = sum(deaths), unknown_age = sum(deaths[is.na(age)]), unknown_sex = sum(deaths[sex == "u"])), by = .(country, year)]
unk[, `:=`(pct_age = round(100 * unknown_age / deaths, 3), pct_sex = round(100 * unknown_sex / deaths, 3))]
fwrite(unk, "output/tables/who_unknown_age_sex.csv")
print(unk[, .(max_pct_age = max(pct_age), max_pct_sex = max(pct_sex)), by = country])

# grid of all cells, only the years each country has
yrs <- unique(d[, .(country, year)])
g <- yrs[, CJ(sex = c("m", "f", "u"), cause = who_causes, age = who_ages), by = .(country, year)]
known <- d[!is.na(age)][g, on = .(country, year, sex, cause, age)][is.na(deaths), deaths := 0]
miss_age <- d[is.na(age), .(miss = sum(deaths)), by = .(country, sex, cause, year)]

# 1. unknown age -> age groups
known[, w := deaths / sum(deaths), by = .(country, sex, cause, year)]
known[, w_all := { s <- tapply(deaths, age, sum); as.numeric(s[as.character(age)] / sum(s)) }, by = .(country, cause)]
known[, w_all := w_all / sum(w_all), by = .(country, sex, cause, year)]
known[is.na(w) | !is.finite(w), w := w_all]
known <- miss_age[known, on = .(country, sex, cause, year)][is.na(miss), miss := 0]
known[, deaths := deaths + miss * fcoalesce(w, 0)]
known[, c("w", "w_all", "miss") := NULL]

# 2. unknown sex -> m/f, within country, cause, year, age
ms <- known[sex != "u"]; us <- known[sex == "u", .(country, cause, year, age, u = deaths)]
ms <- us[ms, on = .(country, cause, year, age)]
ms[, sh := { t <- sum(deaths); if (t > 0) deaths / t else 0.5 }, by = .(country, cause, year, age)]
ms[, deaths := deaths + u * sh][, c("u", "sh") := NULL]

stopifnot(abs(ms[, sum(deaths)] - d[, sum(deaths)]) < 1e-6 * d[, sum(deaths)])
ms <- rbind(ms, ms[, .(cause = "all", deaths = sum(deaths)), by = .(country, sex, year, age)])
ms <- pop[ms, on = .(country, sex, year, age)]
stopifnot(!anyNA(ms$pop))
ms[, age_width := fifelse(age == 85L, NA_integer_, diff(c(who_ages, NA))[match(age, who_ages)])]
setcolorder(ms, c("country", "sex", "cause", "year", "age", "age_width", "deaths", "pop", "pop_who"))
setorder(ms, country, sex, cause, year, age)
saveRDS(ms, "data_inter/apc_input_who.rds")
fwrite(ms, "data_inter/apc_input_who.csv.gz")

say("cells", nrow(ms), "| deaths", round(ms[cause != "all", sum(deaths)]))
# crude check: age-standardised-free all-cause crude death rate per 1000, a few years
cdr <- ms[cause == "all", .(cdr = round(1000 * sum(deaths) / sum(pop), 2)), by = .(country, year)]
print(dcast(cdr[year %in% c(1980, 1990, 2000, 2010, 2019, 2020, 2021, 2023)], year ~ country, value.var = "cdr"))
# share of deaths by cause, 2019
sh <- ms[cause != "all" & year == 2019, .(d = sum(deaths)), by = .(country, cause)][, pct := round(100 * d / sum(d), 1), by = country]
print(dcast(sh, cause ~ country, value.var = "pct"))

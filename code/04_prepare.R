# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 04. Input for the APC models: deaths by country, sex, cause, single year of
#     age (0-100, 100 = 100+) and year, with the WPP exposures
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# deaths of unknown age, and then of unknown sex, are distributed in
# proportion to the known deaths of the same country, year, cause (and sex),
# so that totals are kept. the complete grid is filled with zeros.
# output  data_inter/apc_input.rds
#           (country, sex, cause, year, age, deaths, pop); cause "all" added
#         output/tables/unknown_age_sex.csv (share redistributed)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
d <- rbind(fread("data_inter/deaths_brazil.csv.gz"), fread("data_inter/deaths_mexico.csv.gz"))
pop <- fread("data_inter/pop_wpp.csv.gz")

unk <- d[, .(deaths = sum(deaths), unknown_age = sum(deaths[is.na(age)]), unknown_sex = sum(deaths[sex == "u"])), by = .(country, year)]
unk[, `:=`(pct_age = round(100 * unknown_age / deaths, 2), pct_sex = round(100 * unknown_sex / deaths, 2))]
fwrite(unk, "output/tables/unknown_age_sex.csv")

# grid of all cells
g <- CJ(country = c("brazil", "mexico"), sex = c("m", "f", "u"), cause = causes, year = 1979:2024, age = 0:100)
g <- g[!(country == "mexico" & year < 1990) & !(country == "brazil" & year > 2020)]
known <- d[!is.na(age)][g, on = .(country, sex, cause, year, age)][is.na(deaths), deaths := 0]
miss_age <- d[is.na(age), .(miss = sum(deaths)), by = .(country, sex, cause, year)]

# 1. unknown age -> ages, within country, sex, cause, year (all-cause age
#    pattern of the cause, pooled, where the cell has no known-age death)
known[, w := deaths / sum(deaths), by = .(country, sex, cause, year)]
# fallback: the age pattern of the SAME cause, pooled over sexes and years
# (an all-cause pattern would put suicides or homicides at ages 0-4)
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

stopifnot(abs(ms[, sum(deaths)] - d[, sum(deaths)]) < 1e-3 * d[, sum(deaths)])
ms <- rbind(ms, ms[, .(cause = "all", deaths = sum(deaths)), by = .(country, sex, year, age)])
ms <- pop[ms, on = .(country, sex, year, age)]
stopifnot(!anyNA(ms$pop))
setcolorder(ms, c("country", "sex", "cause", "year", "age", "deaths", "pop"))
setorder(ms, country, sex, cause, year, age)
saveRDS(ms, "data_inter/apc_input.rds")

say("cells", nrow(ms), "| deaths", round(ms[cause != "all", sum(deaths)]))
print(dcast(ms[cause != "all", .(deaths = round(sum(deaths))), by = .(country, cause)], cause ~ country, value.var = "deaths"))

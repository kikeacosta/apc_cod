# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 12. Exposures for the WHO countries: WPP 2024 mid-year (1 July) population
#     by sex and the WHO age groups (0, 1-4, 5-9, ..., 80-84, 85+), 1979-2024,
#     and, for comparison, the population of the WHO Mortality Database
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   WPP2024_PopulationBySingleAgeSex_Medium_*.csv.gz (dir_wpp)
#         file_who_pop (WHO mort_pop, Feb 2026; national rows, formats 00-02)
# WPP is the main denominator: the WHO population stops early for some
# countries (USA 2007, Canada 2005, Colombia 1994). WPP France is the whole
# country incl. overseas departments, UK = GBR (incl. Northern Ireland)
# output  data_inter/pop_who_countries.csv.gz (country, year, sex, age, pop, pop_who)
#         output/tables/who_pop_vs_wpp.csv (ratio of totals by country and year)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
rd <- function(f) fread(paste0(dir_wpp, f), select = c("ISO3_code", "Time", "AgeGrpStart", "PopMale", "PopFemale"),
                        encoding = "UTF-8")[ISO3_code %in% who_iso3 & Time %between% c(1979, 2024)]
w <- rbind(rd("WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz"),
           rd("WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz"))
w <- melt(w, id.vars = c("ISO3_code", "Time", "AgeGrpStart"), variable.name = "sex", value.name = "pop")
stopifnot(w[, .N, by = .(ISO3_code, Time, sex)][, all(N == 101)])
w <- w[, .(pop = 1000 * sum(pop)), by = .(country = names(who_iso3)[match(ISO3_code, who_iso3)], year = Time,
                                          sex = fifelse(sex == "PopMale", "m", "f"), age = age_group(AgeGrpStart))]

# WHO population, same age layout as the deaths (Pop2 = 0, 3-6 = 1-4, 7-25 = 5..95, 26 unknown)
td <- tempfile(); dir.create(td)
p <- fread(utils::unzip(file_who_pop, exdir = td), colClasses = "character")[Country %in% names(who_countries) &
                                                                              Admin1 == "" & SubDiv == "" &
                                                                              Frmat %in% c("00", "01", "02") &
                                                                              Sex %in% c("1", "2")]
unlink(td, recursive = TRUE)
pcols <- paste0("Pop", 2:26)
p <- melt(p, id.vars = c("Country", "Year", "Sex"), measure.vars = pcols, variable.name = "k", value.name = "pop")
p <- p[pop != ""][, `:=`(k = as.integer(sub("Pop", "", k)), pop = as.numeric(pop))]
p <- p[k <= 25] # unknown age (Pop26) is zero or blank in these countries
p[, age := age_group(fcase(k == 2, 0L, k <= 6, k - 2L, default = 5L * (k - 6L)))]
p <- p[, .(pop_who = sum(pop)), by = .(country = who_countries[Country], year = as.integer(Year),
                                       sex = fifelse(Sex == "1", "m", "f"), age)]
w <- p[w, on = .(country, year, sex, age)]
setcolorder(w, c("country", "year", "sex", "age", "pop", "pop_who"))
setorder(w, country, year, sex, age)
fwrite(w, "data_inter/pop_who_countries.csv.gz")

cmp <- w[, .(wpp_millions = round(sum(pop) / 1e6, 2), ratio_who_wpp = round(sum(pop_who) / sum(pop), 3)), by = .(country, year)]
fwrite(cmp, "output/tables/who_pop_vs_wpp.csv")
print(dcast(cmp[year %% 5 == 0 | year == 2024], year ~ country, value.var = "ratio_who_wpp"))

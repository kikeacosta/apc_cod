# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 03. Exposures: WPP 2024 mid-year (1 July) population by single age and sex,
#     Brazil and Mexico, 1979-2024. age 100 = 100+
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz and
#         _2024-2100.csv.gz (UN, population.un.org/wpp), kept in chess_apc/raw/wpp
# output  data_inter/pop_wpp.csv.gz (country, year, sex, age, pop)
# NB WPP populations are themselves estimated with deaths from these
# registries (corrected for under-registration), so rates are on the
# registered-deaths scale divided by a completeness-corrected denominator.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
rd <- function(f) fread(paste0(dir_wpp, f), select = c("ISO3_code", "Time", "AgeGrpStart", "PopMale", "PopFemale"),
                        encoding = "UTF-8")[ISO3_code %in% c("BRA", "MEX") & Time %between% c(1979, 2024)]
w <- rbind(rd("WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz"),
           rd("WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz"))
w <- melt(w, id.vars = c("ISO3_code", "Time", "AgeGrpStart"), variable.name = "sex", value.name = "pop")
w <- w[, .(country = fifelse(ISO3_code == "BRA", "brazil", "mexico"), year = Time, sex = fifelse(sex == "PopMale", "m", "f"),
           age = AgeGrpStart, pop = 1000 * pop)]
stopifnot(w[, .N, by = .(country, year, sex)][, all(N == 101)])
setorder(w, country, year, sex, age)
fwrite(w, "data_inter/pop_wpp.csv.gz")
print(w[age == 0 | TRUE, .(pop_millions = round(sum(pop) / 1e6, 1)), by = .(country, year)][year %% 5 == 0])

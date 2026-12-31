# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 54. Latin American cluster: deaths by cause and exposures, seven countries
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31: countries are analysed by clusters, and Colombia not together with
# European countries (a very different epidemiological transition). first cluster:
#   early transition  Uruguay, Costa Rica, Chile, Argentina
#   late transition   Mexico, Colombia, Brazil
# input    as 11 and 12 (WHO Mortality Database, WPP 2024). own files, nothing of 11-14 changes.
#          checked here: with the 16 causes of 11, Argentina, Brazil, Mexico and Colombia
#          give exactly the deaths of data_inter/deaths_who.csv.gz
# years    to 2019. without usable ages: Argentina 1980-81, Chile 1983, Costa Rica 1984.
#          no data: Uruguay 1991, 1992 and 2011; Colombia before 1984
# causes   list 09A of ICD-9 does not name HIV/AIDS nor drug poisoning. HIV is inside B18
#          (endocrine, metabolic, immunity), so a series of HIV alone starts at ICD-10
#          with a false rise from zero. main version, 15 causes with one definition all along:
#            hiv            HIV/AIDS + endocrine, nutritional and immunity disorders, without diabetes:
#                           B18 - B181 + B19 | B20-B24, D80-D89, E00-E07, E15-E90.
#                           the name is kept because dyn_fit() gives it the temporary age x period term
#            other_external includes drug poisoning
# versions  main | hiv_apart (the 16 causes used for Colombia until now) | ill_spread (main, ill-defined
#          deaths shared among the natural causes of the same year, sex and age) | from1990 (main, 1990-2019)
# output   data_inter/latam_input.rds (version, country, sex, cause, year, age, deaths, pop)
#          output/tables/latam_coverage.csv (years, deaths, ill-defined)
# run      Rscript code/54_latam_prepare.R      (1 min)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/latam_functions.R")
dc <- paste0("Deaths", 1:26)
rd <- function(z) { td <- tempfile(); dir.create(td); f <- utils::unzip(paste0(dir_who, z), exdir = td); f <- f[grepl("^Mort", basename(f), ignore.case = TRUE)]; x <- fread(f, colClasses = "character", showProgress = FALSE)[Country %in% names(latam_codes) & Admin1 == "" & SubDiv == "" & as.integer(Year) %between% c(1979L, 2019L)]; unlink(td, recursive = TRUE); x }
d <- rbindlist(lapply(c("morticd09.zip", paste0("morticd10_part", 1:6, ".zip")), rd)); stopifnot(d[, .N, by = .(Country, Year, List, Cause, Sex)][, all(N == 1)], d$List %in% c("09A", "104"))
d[, (dc) := lapply(.SD, function(v) fcoalesce(as.numeric(v), 0)), .SDcols = dc]; d[, icd := fifelse(List == "09A", 9L, 10L)]
# ICD-9: 2-digit groups, sub-items moved out of their group (as 11), B19 apart from other
btl <- function(code) { n <- as.integer(substr(code, 2, 3)); fcase(code == "B181", "diabetes", code %in% c("B184", "B185"), "hiv", code == "B101", "lung_cancer", code == "B347", "liver", code == "B480", "overdose", code == "B569", "homicide",
  n <= 7, "infectious", n <= 17, "other_neoplasms", n <= 19, "endocrine", n %in% 25:30, "circulatory", n %in% 31:32, "respiratory", n %in% 33:34, "other_digestive", n == 46, "ill_defined", n == 47, "transport", n == 54, "suicide", n == 55, "homicide", n >= 48, "other_external", default = "other") }
mv <- c("B101", "B181", "B184", "B185", "B347", "B480", "B569"); b <- d[icd == 9 & (grepl("^B[0-9]{2}$", Cause) | Cause %in% mv) & Cause != "B00"]
s <- b[Cause %in% mv][, Cause := substr(Cause, 1, 3)]; s[, (dc) := lapply(.SD, `-`), .SDcols = dc]; b <- rbind(b, s)[, cause := btl(Cause)]
x <- d[icd == 10 & Cause != "AAA"]; x[, c3 := substr(Cause, 1, 3)]
x[, cause := split_icd10(Cause, fcase(c3 %in% c("U01", "U02"), "homicide", c3 == "U03", "suicide", default = cause_icd10(Cause)))]
x[cause == "other" & (c3 %in% sprintf("D%02d", 80:89) | (substr(c3, 1, 1) == "E" & !c3 %in% sprintf("E%02d", 10:14))), cause := "endocrine"]
tot <- d[Cause %in% c("B00", "AAA"), .(tot = sum(Deaths1)), by = .(Country, Year)]; d <- rbind(b, x[, c3 := NULL])
stopifnot(d[, .(s = sum(Deaths1)), by = .(Country, Year)][tot, on = .(Country, Year), all(abs(s - tot) <= 1e-4 * tot + .5)])
bad <- unique(d[!Frmat %in% c("00", "01", "02"), .(Country, Year, Frmat)]); say("years without usable ages:", bad[, paste(latam_codes[Country], Year, collapse = ", ")])
icd10 <- d[icd == 10, .(y0 = min(as.integer(Year))), by = .(country = latam_codes[Country])]
l <- melt(d[Frmat %in% c("00", "01", "02")], id.vars = c("Country", "Year", "Sex", "cause"), measure.vars = dc[-1], variable.name = "k", value.name = "deaths"); l[, k := as.integer(sub("Deaths", "", k))]
l[, age := age_group(fcase(k == 2, 0L, k <= 6, k - 2L, k <= 25, 5L * (k - 6L), default = NA_integer_))]
l <- l[, .(deaths = sum(deaths)), by = .(country = latam_codes[Country], year = as.integer(Year), sex = fcase(Sex == "1", "m", Sex == "2", "f", default = "u"), age, cause)]
stopifnot(l$deaths > -1e-9)
# same deaths as 11 with the same causes
old <- fread("data_inter/deaths_who.csv.gz")[country %in% latam_codes & year <= 2019]; new <- copy(l)[cause == "endocrine", cause := "other"][, .(new = sum(deaths)), by = .(country, year, sex, age, cause)]
chk <- merge(new[country %in% old$country & new != 0], old, by = c("country", "year", "sex", "age", "cause"), all = TRUE); stopifnot(!anyNA(chk$new), !anyNA(chk$deaths), abs(chk$new - chk$deaths) < 1e-6); say("same deaths as 11 in", paste(unique(old$country), collapse = ", "), "| cells", nrow(chk))
# unknown age, then unknown sex, in proportion to the known deaths (as 13)
kn <- l[!is.na(age)]; g <- unique(l[, .(country, year)])[, CJ(sex = c("m", "f", "u"), cause = unique(l$cause), age = who_ages), by = .(country, year)]; kn <- kn[g, on = .(country, year, sex, cause, age)][is.na(deaths), deaths := 0]
kn <- l[is.na(age), .(country, year, sex, cause, miss = deaths)][kn, on = .(country, year, sex, cause)][is.na(miss), miss := 0]; kn[, pat := sum(deaths), by = .(country, cause, age)][, pat := pat / sum(pat), by = .(country, year, sex, cause)]
kn[, w := if (sum(deaths) > 0) deaths / sum(deaths) else pat, by = .(country, year, sex, cause)][, deaths := deaths + miss * fcoalesce(w, 0)]
u <- kn[sex == "u", .(country, year, cause, age, u = deaths)]; m <- u[kn[sex != "u", .(country, year, sex, cause, age, deaths)], on = .(country, year, cause, age)]; m[, deaths := deaths + u * (if (sum(deaths) > 0) deaths / sum(deaths) else .5), by = .(country, year, cause, age)][, u := NULL]
stopifnot(abs(sum(m$deaths) / sum(l$deaths) - 1) < 1e-9)
# population, ages 20-79
w <- fread(paste0(dir_wpp, "WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz"), select = c("ISO3_code", "Time", "AgeGrpStart", "PopMale", "PopFemale"), encoding = "UTF-8")[ISO3_code %in% latam_iso3 & Time %between% c(1979, 2019)]
w <- melt(w, id.vars = c("ISO3_code", "Time", "AgeGrpStart"), value.name = "pop")[, .(pop = 1000 * sum(pop)), by = .(country = names(latam_iso3)[match(ISO3_code, latam_iso3)], year = Time, sex = fifelse(variable == "PopMale", "m", "f"), age = age_group(AgeGrpStart))]
op <- fread("data_inter/pop_who_countries.csv.gz")[w, on = .(country, year, sex, age), nomatch = NULL]; stopifnot(nrow(op) > 0, abs(op$pop / op$i.pop - 1) < 1e-9)
m <- w[m, on = .(country, year, sex, age)][age >= 20 & age < 80]; stopifnot(!anyNA(m$pop))
agg <- function(z, f) copy(z)[, cause := f(cause)][, .(deaths = sum(deaths)), by = .(country, sex, cause, year, age, pop)]
main <- agg(m, function(k) fcase(k == "endocrine", "hiv", k == "overdose", "other_external", rep(TRUE, length(k)), k)); apart <- agg(m, function(k) fifelse(k == "endocrine", "other", k))
ill <- copy(main); ext <- c("transport", "suicide", "homicide", "other_external"); ill[, r := sum(deaths[cause == "ill_defined"]) / sum(deaths[!cause %in% c(ext, "ill_defined")]), by = .(country, sex, year, age)][!cause %in% c(ext, "ill_defined"), deaths := deaths * (1 + r)]; ill <- ill[cause != "ill_defined"][, r := NULL]; stopifnot(abs(sum(ill$deaths) / sum(main$deaths) - 1) < 1e-9)
out <- rbindlist(list(main = main, hiv_apart = apart, ill_spread = ill, from1990 = main[year >= 1990]), idcol = "version"); setorder(out, version, country, sex, cause, year, age)
saveRDS(list(data = out, icd10 = icd10), "data_inter/latam_input.rds")
cv <- main[, .(from = min(year), years = uniqueN(year), missing = paste(setdiff(min(year):2019, year), collapse = " "), deaths_per_year = round(sum(deaths) / uniqueN(year)), ill_80s = round(100 * sum(deaths[cause == "ill_defined" & year < 1990]) / sum(deaths[year < 1990]), 1), ill_2010s = round(100 * sum(deaths[cause == "ill_defined" & year >= 2010]) / sum(deaths[year >= 2010]), 1)), by = .(country, sex)][icd10, on = "country"]
setnames(cv, "y0", "icd10_from"); fwrite(cv, "output/tables/latam_coverage.csv"); options(width = 200); print(cv)
say("step at ICD-10: deaths of the group HIV + endocrine and of HIV alone, ages 20-79"); print(dcast(rbind(main[cause == "hiv", .(v = "group", country, year, deaths)], apart[cause == "hiv", .(v = "alone", country, year, deaths)])[icd10, on = "country"][(year - y0) %in% -3:2, .(n = round(sum(deaths))), by = .(country, v, t = year - y0)], country + v ~ t, value.var = "n"))

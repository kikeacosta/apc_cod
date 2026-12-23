# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 11. WHO Mortality Database: deaths by country, year, sex, five-year age
#     group and cause group for the USA, France, UK, Italy, Spain, Canada,
#     Colombia, the Netherlands, Belgium, Brazil, Mexico, Japan, Russia,
#     Argentina, Ukraine, Australia and Hungary, 1979-2024 (Russia and Ukraine: condensed
#     lists 09N and 101, mapped below)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   dir_who/morticd09.zip (ICD-9, Basic Tabulation List, lists 09A/09B)
#         dir_who/morticd10_part1-6.zip (ICD-10: list 104 = detailed codes;
#           also 10M, Netherlands 1996-99, detailed, and 103, Belgium 1998-99,
#           3-character codes; all mutually exclusive)
#         release of Feb 2026. national rows only (no Admin1 / SubDiv)
# cause   ICD-10 list 104: rows are mutually exclusive 3/4-character codes
#           (their sum equals the AAA total) -> cause_icd10() of 00_setup.R;
#           in addition U01-U02 (terrorism, USA) -> homicide, U03 -> suicide;
#           neoplasms and digestive split by split_icd10() (who_causes)
#         ICD-9 BTL: B00 = all causes = sum of the 2-digit groups B01-B56;
#           3-digit items (B181...) are sub-items of their group, and the
#           numeric codes of list 09B (140, 1410, ...) are extra detail
#           outside the B00 sum. both are dropped, except
#             B181 (250 diabetes) moved from B18 to diabetes
#             B184, B185 (279.5, 279.6 HIV/AIDS) moved from B18 to hiv
#               as B20-B24 in ICD-10 (not in Colombia's list 09A,
#               where HIV stays in other until 1996)
#             B101 (162 lung cancer) moved from B10 to lung_cancer
#             B347 (571 chronic liver disease, cirrhosis) moved from B34 to liver
#             B480 (E850-E858 accidental drug poisoning) moved from B48 to
#               overdose
#             B569 (E970-E978 legal intervention, remainder of B56) moved
#               from other violence to homicide
#           B01-B07 infectious, B08-B17 other neoplasms, B25-B30 circulatory,
#           B31-B32 respiratory, B33-B34 other digestive, B46 ill-defined,
#           B47 transport, B54 suicide, B55 homicide, B48-B53 and B56 (rest)
#           other external, everything else other
# age     WHO formats 00/01/02 -> 0, 1-4, 5-9, ..., 80-84, 85+ (Deaths26 =
#         unknown -> NA). other formats (Colombia 1979-81, format 09, no
#         ages) are dropped. Colombia has no data for 1982-83
# sex     1 m, 2 f, 9 u
# UK      4308; in 2000 (missing for 4308) the sum of 4310 + 4320 + 4330
# output  data_inter/deaths_who.csv.gz (country, year, sex, age, cause, deaths)
#         output/tables/who_coverage.csv (years, ICD, list, age format)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
codes <- c(names(who_countries), "4310", "4320", "4330")

read_who_zip <- function(z) {
  td <- tempfile(); dir.create(td)
  f <- utils::unzip(paste0(dir_who, z), exdir = td)
  f <- f[grepl("^Mort", basename(f), ignore.case = TRUE)]
  x <- fread(f, colClasses = "character", showProgress = FALSE)[Country %in% codes & Admin1 == "" & SubDiv == ""]
  unlink(td, recursive = TRUE)
  say(z, "| rows kept", nrow(x))
  x
}
d <- rbindlist(lapply(c("morticd09.zip", paste0("morticd10_part", 1:6, ".zip")), read_who_zip))
stopifnot(d[, .N, by = .(Country, Year, List, Cause, Sex)][, all(N == 1)])

# ---- UK: 4308, or the sum of its three parts where 4308 is missing --------
uk_parts <- d[Country %in% c("4310", "4320", "4330")]
uk_years <- unique(d[Country == "4308", Year])
fill <- uk_parts[!Year %in% uk_years]
say("UK years built from the constituent countries:", paste(unique(fill$Year), collapse = " "),
    "| lists", paste(unique(paste(fill$Country, fill$List)), collapse = ", "))
fill[, Country := "4308"]
d <- rbind(d[!Country %in% c("4310", "4320", "4330")], fill)

# ---- cause groups ------------------------------------------------------------
cause_btl <- function(code) {
  n <- as.integer(substr(code, 2, 3))
  fcase(code == "B181", "diabetes",
        code %in% c("B184", "B185"), "hiv",
        code == "B101", "lung_cancer",
        code == "B347", "liver",
        code == "B480", "overdose",
        code == "B569", "homicide",
        n >= 1 & n <= 7, "infectious",
        n >= 8 & n <= 17, "other_neoplasms",
        n >= 25 & n <= 30, "circulatory",
        n >= 31 & n <= 32, "respiratory",
        n >= 33 & n <= 34, "other_digestive",
        n == 46, "ill_defined",
        n == 47, "transport",
        n == 54, "suicide",
        n == 55, "homicide",
        n >= 48 & n <= 56, "other_external",
        default = "other")
}

d[, icd := fifelse(List %in% c("09A", "09B", "09N"), 9L, 10L)]
stopifnot(d[icd == 10, all(List %in% c("104", "10M", "103", "101"))])
condensed <- c("09N", "101")   # Russia, Ukraine: mapped from chapter totals below
# ICD-9: keep the 2-digit groups (B01-B56) and the sub-items moved out of
# their group; subtract those sub-items from their parent group
dcols <- paste0("Deaths", 1:26)
moved <- c("B101", "B181", "B184", "B185", "B347", "B480", "B569")
d[, (dcols) := lapply(.SD, function(v) as.numeric(fifelse(v == "", NA_character_, v))), .SDcols = dcols]
b <- d[icd == 9 & !List %in% condensed & (grepl("^B[0-9]{2}$", Cause) | Cause %in% moved) & Cause != "B00"]
sub <- b[Cause %in% moved][, Cause := substr(Cause, 1, 3)]
sub[, (dcols) := lapply(.SD, function(v) -fcoalesce(v, 0)), .SDcols = dcols]
b <- rbind(b, sub)
b[, cause := cause_btl(Cause)]
# check: ICD-9 groups add up to B00
tot9 <- d[icd == 9 & !List %in% condensed & Cause == "B00", .(b00 = sum(Deaths1)), by = .(Country, Year)]
chk9 <- b[, .(grp = sum(Deaths1, na.rm = TRUE)), by = .(Country, Year)][tot9, on = .(Country, Year)]
if (nrow(chk9[abs(b00 - grp) >= 0.5])) { say("ICD-9 groups differ from B00 (in the source):"); print(chk9[abs(b00 - grp) >= 0.5]) }
stopifnot(chk9[, all(abs(b00 - grp) <= 1e-4 * b00 + 0.5)])

x <- d[icd == 10 & !List %in% condensed & Cause != "AAA"]
x[, cause := fcase(substr(Cause, 1, 3) %in% c("U01", "U02"), "homicide",
                   substr(Cause, 1, 3) == "U03", "suicide",
                   default = cause_icd10(Cause))]
x[, cause := split_icd10(Cause, cause)]
# drug poisoning by intent (ICD-10 only; for the all-intent sensitivity, 17)
x[, od := fcase(substr(Cause, 1, 3) %in% sprintf("X%d", 40:44), "accidental", substr(Cause, 1, 3) %in% sprintf("X%d", 60:64), "suicide",
               substr(Cause, 1, 3) == "X85", "assault", substr(Cause, 1, 3) %in% sprintf("Y%d", 10:14), "undetermined",
               default = NA_character_)]
b[, od := NA_character_]
tot10 <- d[icd == 10 & !List %in% condensed & Cause == "AAA", .(aaa = sum(Deaths1)), by = .(Country, Year)]
chk10 <- x[, .(rest = sum(Deaths1, na.rm = TRUE)), by = .(Country, Year)][tot10, on = .(Country, Year)]
if (nrow(chk10[abs(aaa - rest) >= 0.5])) { say("ICD-10 codes differ from AAA (in the source):"); print(chk10[abs(aaa - rest) >= 0.5]) }
stopifnot(chk10[, all(abs(aaa - rest) <= 1e-4 * aaa + 0.5)])

# ---- condensed lists of Russia and Ukraine: 09N (ICD-9, Russia 1980-98,
# Ukraine 1981-2004) and 101 (ICD-10 Mortality Tabulation List 1, Russia
# 1999-, Ukraine 2005-). each cause = items added (+) and subtracted (-);
# "other" = total minus the chapters used (CH chapters add up to B00, the
# 101 chapters to 1000). overdose cannot be separated (09N has no B480; 101
# item 1100 X40-X49 includes alcohol poisoning): it stays in other_external.
# liver is broader than elsewhere (09N S347 = 570-573, 576, 575.2-579.9;
# 101 item 1080 = K70-K76). HIV: B184 (Ukraine 2001-04 only), 1020 (B20-B24)
map_n <- list(infectious = "+CH01", hiv = "+B184", lung_cancer = "+B101", other_neoplasms = c("+CH02", "-B101"),
              diabetes = "+B181", circulatory = "+CH07", respiratory = "+CH08", liver = "+S347",
              other_digestive = c("+CH09", "-S347"), ill_defined = "+CH16", transport = "+B47", suicide = "+B54",
              homicide = "+B55", other_external = c("+CH17", "-B47", "-B54", "-B55"),
              other = c("+B00", "-CH01", "-CH02", "-B181", "-B184", "-CH07", "-CH08", "-CH09", "-CH16", "-CH17"))
map_1 <- list(infectious = c("+1001", "-1020"), hiv = "+1020", lung_cancer = "+1034", other_neoplasms = c("+1026", "-1034"),
              diabetes = "+1052", circulatory = "+1064", respiratory = "+1072", liver = "+1080",
              other_digestive = c("+1078", "-1080"), ill_defined = "+1094", transport = "+1096", suicide = "+1101",
              homicide = "+1102", other_external = c("+1095", "-1096", "-1101", "-1102"), covid = "+1903",
              other = c("+1000", "-1001", "-1026", "-1052", "-1064", "-1072", "-1078", "-1094", "-1095", "-1901", "-1902",
                        "-1903"))
mk_map <- function(m, lst) rbindlist(lapply(names(m), function(k) data.table(List = lst, cause = k, Cause = substring(m[[k]], 2),
                                                                              sign = ifelse(substr(m[[k]], 1, 1) == "+", 1, -1))))
mtab <- rbind(mk_map(map_n, "09N"), mk_map(map_1, "101"))
cn <- d[List %in% condensed]
# Russia 1983-84 (09N): suicide (B54) and homicide (B55) not reported -> years dropped
req_n <- c("B00", sprintf("CH%02d", 1:17), "B101", "B181", "S347", "B47", "B54", "B55")
req_1 <- c("1000", "1001", "1020", "1026", "1034", "1052", "1064", "1072", "1078", "1080", "1094", "1095", "1096", "1101", "1102")
miss <- cn[, .(ok = all(if (List[1] == "09N") req_n %in% Cause else req_1 %in% Cause)), by = .(Country, Year)][ok == FALSE]
if (nrow(miss)) say("condensed-list years dropped (items missing):", paste(who_countries[miss$Country], miss$Year, collapse = "; "))
cn <- cn[!miss, on = .(Country, Year)]
totc <- cn[Cause %in% c("B00", "1000"), .(tot = sum(Deaths1)), by = .(Country, Year)]
cn <- mtab[cn, on = .(List, Cause), nomatch = NULL, allow.cartesian = TRUE]
cn[, (dcols) := lapply(.SD, function(v) sign * fcoalesce(v, 0)), .SDcols = dcols][, sign := NULL]
cn[, od := NA_character_]
chkc <- cn[, .(grp = sum(Deaths1)), by = .(Country, Year)][totc, on = .(Country, Year)]
stopifnot(chkc[, all(abs(tot - grp) <= 0.5)])
negc <- cn[, .(v = sum(Deaths1)), by = .(Country, Year, Sex, cause)][v < -0.5]   # a subtracted item larger than its parent
if (nrow(negc)) print(negc)
stopifnot(!nrow(negc))
setcolorder(cn, names(x))
x <- rbind(x, cn)

d <- rbind(b, x)
stopifnot(all(d$cause %in% who_causes))

# ---- coverage table, before dropping unusable age formats ----------------------
cov <- d[, .(list = List[1], frmat = Frmat[1]), by = .(Country, Year)][order(Country, Year)]
cov <- cov[, .(from = min(Year), to = max(Year), n_years = .N), by = .(Country, list, frmat, rleid(list, frmat))][, rleid := NULL]
cov[, country := who_countries[Country]]
fwrite(cov, "output/tables/who_coverage.csv")
print(cov)
bad <- d[!Frmat %in% c("00", "01", "02")]
if (nrow(bad)) say("dropped (age format without ages):", paste(unique(paste(who_countries[bad$Country], bad$Year, "format", bad$Frmat)), collapse = "; "))
d <- d[Frmat %in% c("00", "01", "02")]

# ---- ages: Deaths2 = 0, 3-6 = 1-4, 7-25 = 5, 10, ..., 95; 26 unknown ----------
stopifnot(d[, all(abs(Deaths1 - rowSums(.SD, na.rm = TRUE)) < 0.5), .SDcols = dcols[-1]])
long <- melt(d, id.vars = c("Country", "Year", "Sex", "cause", "od"), measure.vars = dcols[-1], variable.name = "k",
             value.name = "deaths", na.rm = TRUE)
long[, k := as.integer(sub("Deaths", "", k))]
long[, age := fcase(k == 2, 0L, k <= 6, k - 2L, k <= 25, 5L * (k - 6L), default = NA_integer_)]
long[, age := age_group(age)]
out <- long[, .(deaths = sum(deaths)), by = .(country = who_countries[Country], year = as.integer(Year),
                                             sex = fcase(Sex == "1", "m", Sex == "2", "f", default = "u"), age, cause)]
out <- out[deaths != 0]
stopifnot(out[, all(deaths > -1e-9)])
setcolorder(out, c("country", "year", "sex", "age", "cause", "deaths"))
setorder(out, country, year, sex, age, cause)
fwrite(out, "data_inter/deaths_who.csv.gz")

# drug poisonings by intent, ICD-10 years (X40-X44 accidental = cause
# "overdose"; X60-X64 within suicide, X85 within homicide, Y10-Y14 within
# other external)
od <- long[!is.na(od), .(deaths = sum(deaths)), by = .(country = who_countries[Country], year = as.integer(Year),
                                                      sex = fcase(Sex == "1", "m", Sex == "2", "f", default = "u"), age, intent = od)]
od <- od[deaths != 0]
setorder(od, country, year, sex, age, intent)
fwrite(od, "data_inter/deaths_who_drug_intent.csv.gz")
print(dcast(od[year %in% c(2005, 2019), .(deaths = round(sum(deaths))), by = .(country, year, intent)], country + year ~ intent,
            value.var = "deaths", fill = 0))

say("deaths", sum(out$deaths), "| unknown age", sum(out[is.na(age), deaths]), "| unknown sex", sum(out[sex == "u", deaths]))
print(out[, .(from = min(year), to = max(year), n_years = uniqueN(year), deaths_millions = round(sum(deaths) / 1e6, 1)), by = country])
print(dcast(out[, .(deaths = round(sum(deaths) / 1e3)), by = .(country, cause)], cause ~ country, value.var = "deaths"))

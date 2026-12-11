# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 01. Brazil: national deaths by year, sex, single year of age and cause
#     group, 1979-2020, from the SIM microdata
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   D:/data/brazil_mortality/sim_cid9_1979_1989/DORBR<yy>.dbc (ICD-9)
#         D:/data/brazil_mortality/Mortalidade_Geral_<year>.csv (1990-2020;
#         ICD-9 to 1995, ICD-10 from 1996)
# year    year of the file (files are by year of death)
# sex     SEXO 1 m, 2 f, other u
# age     IDADE, three digits; first = unit: 0-3 under one year (age 0),
#         4 years (00-99), 5 = 100 + value (coded 100, the open interval).
#         "000" is the code for unknown age in 1979-1995 (all unit-0 records
#         are exactly "000", ~6,000 a year); from 1996 unknown is blank.
#         anything else NA (unknown)
# all deaths are kept whatever the residence (national totals, residents
# abroad are a handful); fetal deaths (TIPOBITO 1) dropped. broken lines of
# 1991, 1997, 1999 are dropped and counted.
# output  data_inter/deaths_brazil.csv.gz (country, year, sex, age, cause, deaths)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
years <- 1979:2020

age_sim <- function(idade) {
  u <- substr(idade, 1, 1); v <- suppressWarnings(as.integer(substr(idade, 2, 3)))
  fcase(nchar(idade) != 3 | is.na(v) | idade == "000", NA_integer_,
        u %in% c("0", "1", "2", "3"), 0L,
        u == "4", v,
        u == "5", 100L,
        default = NA_integer_)
}

aggregate_year <- function(x, y, dropped) {
  n0 <- nrow(x)
  x <- x[is.na(TIPOBITO) | TIPOBITO != "1"]
  x[, sex := fcase(SEXO == "1", "m", SEXO == "2", "f", default = "u")]
  x[, age := age_sim(IDADE)]
  x[, cause := if (y <= 1995) cause_icd9(CAUSABAS) else cause_icd10(CAUSABAS)]
  out <- x[, .(deaths = .N), by = .(sex, age, cause)][, year := y]
  say(y, "| records", n0, "| broken lines", dropped, "| fetal", n0 - nrow(x), "| unknown sex", sum(x$sex == "u"),
      "| unknown age", sum(is.na(x$age)), "| ill-defined %", round(100 * mean(x$cause == "ill_defined"), 1))
  out
}

read_year <- function(y) {
  if (y <= 1989) {
    x <- as.data.table(microdatasus::read_dbc(sprintf("%ssim_cid9_1979_1989/DORBR%02d.dbc", dir_bra, y %% 100)))
    x <- x[, .(SEXO = as.character(SEXO), IDADE = as.character(IDADE), CAUSABAS = as.character(CAUSABAS),
               TIPOBITO = as.character(TIPOBITO))]
    return(aggregate_year(x, y, 0))
  }
  f <- paste0(dir_bra, "Mortalidade_Geral_", y, ".csv")
  h <- names(fread(f, nrows = 0, sep = ";"))
  sel <- c("SEXO", "IDADE", "CAUSABAS", intersect("TIPOBITO", h))
  dropped <- 0
  x <- tryCatch(fread(f, sep = ";", select = sel, colClasses = "character", showProgress = FALSE),
                warning = function(w) NULL)
  if (is.null(x)) { # broken lines stop fread: keep lines with the header's number of fields
    l <- fread(f, sep = "\n", header = FALSE, quote = "", showProgress = FALSE)[[1]]
    ok <- stringi::stri_count_fixed(l, ";") == stringi::stri_count_fixed(l[1], ";")
    dropped <- sum(!ok)
    x <- fread(text = l[ok], sep = ";", select = sel, colClasses = "character", showProgress = FALSE)
    rm(l); gc()
  }
  if (!"TIPOBITO" %in% names(x)) x[, TIPOBITO := NA_character_]
  aggregate_year(x, y, dropped)
}

d <- rbindlist(lapply(years, read_year))
d[, country := "brazil"]
setcolorder(d, c("country", "year", "sex", "age", "cause", "deaths"))
setorder(d, year, sex, age, cause)
fwrite(d, "data_inter/deaths_brazil.csv.gz")
print(dcast(d[, .(deaths = sum(deaths)), by = .(year, cause)], year ~ cause, value.var = "deaths", fill = 0))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 02. Mexico: national deaths by year of occurrence, sex, single year of age
#     and cause group, 1990-2024, from the INEGI microdata
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   one dbf per year of REGISTRATION (DEFUNyy.dbf), 1990-2025, inside
#         the INEGI zips in D:/data/mexico_mortality (see its README).
#         each file is extracted to a temporary folder, read and deleted
# year    year of OCCURRENCE (anio_ocur: two digits to 1997, four later; 99 /
#         9999 unknown -> year of registration). all registration files are
#         read and deaths re-sorted by year of occurrence. 2025 is left out
#         (late registrations still to come); 2024 lacks only the late
#         registrations after the 2025 file (small)
# sex     sexo 1 m, 2 f, other u
# age     edad, four digits; first = unit: 1-3 under one year (age 0),
#         4 years (000-130; >= 100 coded 100), 4998 unknown -> NA
# cause   causa_def: ICD-9 in registration years 1990-1997, ICD-10 from 1998
# output  data_inter/deaths_mexico.csv.gz (country, year, sex, age, cause, deaths)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
reg_years <- 1990:2025
keep_years <- 1990:2024
vars <- c("sexo", "edad", "anio_ocur", "anio_regis", "causa_def")

age_inegi <- function(edad) {
  u <- substr(edad, 1, 1); v <- suppressWarnings(as.integer(substr(edad, 2, 4)))
  fcase(nchar(edad) != 4 | is.na(v), NA_integer_,
        u %in% c("1", "2", "3"), 0L,
        u == "4" & v <= 130, pmin(v, 100L),
        default = NA_integer_)
}

aggregate_file <- function(x, ry) {
  for (v in names(x)) set(x, j = v, value = trimws(x[[v]]))
  yo <- suppressWarnings(as.integer(x$anio_ocur))
  if (ry <= 1997) yo <- ifelse(yo == 99, NA, 1900L + yo)
  yo[yo == 9999 | yo < 1900] <- NA
  x[, year := fcoalesce(yo, as.integer(ry))]
  x[, sex := fcase(sexo == "1", "m", sexo == "2", "f", default = "u")]
  x[, age := age_inegi(edad)]
  x[, cause := if (ry <= 1997) cause_icd9(causa_def) else cause_icd10(causa_def)]
  say("registered", ry, "| records", nrow(x), "| year of occurrence unknown", sum(is.na(yo)),
      "| occurred before 1990", sum(x$year < 1990), "| unknown sex", sum(x$sex == "u"), "| unknown age", sum(is.na(x$age)),
      "| ill-defined %", round(100 * mean(x$cause == "ill_defined"), 1))
  x[year %in% keep_years, .(deaths = .N), by = .(year, sex, age, cause)]
}

td <- file.path(tempdir(), "inegi"); dir.create(td, showWarnings = FALSE)
zips <- list.files(dir_mex, pattern = "^defunciones_.*_dbf[.]zip$", full.names = TRUE)
where <- rbindlist(lapply(zips, function(z) data.table(zip = z, entry = unzip(z, list = TRUE)$Name)))
parts <- lapply(reg_years, function(y) {
  e <- where[grepl(sprintf("(^|/)DEFUN%02d[.]dbf$", y %% 100), entry, ignore.case = TRUE)]
  stopifnot(nrow(e) == 1)
  f <- unzip(e$zip, files = e$entry, exdir = td, junkpaths = TRUE)
  x <- foreign::read.dbf(f, as.is = TRUE); unlink(f)
  names(x) <- tolower(names(x))
  stopifnot(all(vars %in% names(x)))
  aggregate_file(as.data.table(lapply(x[vars], as.character)), y)
})
unlink(td, recursive = TRUE)

d <- rbindlist(parts)[, .(deaths = sum(deaths)), by = .(year, sex, age, cause)]
d[, country := "mexico"]
setcolorder(d, c("country", "year", "sex", "age", "cause", "deaths"))
setorder(d, year, sex, age, cause)
fwrite(d, "data_inter/deaths_mexico.csv.gz")
print(dcast(d[, .(deaths = sum(deaths)), by = .(year, cause)], year ~ cause, value.var = "deaths", fill = 0))

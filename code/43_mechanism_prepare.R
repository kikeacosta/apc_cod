# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 43. Fits for the list of 42 causes (WHO_CAUSES=mech): three more causes split
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# three causes of the finer list mix mechanisms (tobacco, viral infection...).
# they are split where both the ICD-9 list (BTL, WHO documentation) and ICD-10
# allow it (mech_groups of 00_setup.R):
#   respiratory  copd       B323 B324 B325 (490-496)     J40-J47  chronic lower respiratory, asthma included
#                resp_rest  rest: pneumonia, influenza, dust diseases...
#   infectious   hepatitis  B046 (070)                   B15-B19  viral hepatitis
#                infect_rest
#   circulatory  ihd        B27 (410-414)                I20-I25  ischaemic heart disease
#                stroke     B29 (430-438)                I60-I69
#                circ_rest
# drugs are not taken out of drugs_mental: at ICD-10 drug use disorders jump by
# 500-600 % in the USA (part was coded with other mental disorders). tried on
# 2026-12-25: overdose + drugs changes by 0.3 points at most, H by 0.2
# cells of the old cause are divided by the shares of the new ones (as 37), so
# the deaths add up. fits: model of 14; the other 35 causes and "all" are
# copied from fits_who_fine.rds
# jump: rate just after against just before the change to ICD-10 (as 36)
# run     WHO_CAUSES=mech Rscript code/43_mechanism_prepare.R     (after 37; 3 workers, 1-2 min)
#         then WHO_CAUSES=mech Rscript code/33_index_main.R real 3, and 44
# output  data_inter/fits_who_mech.rds, output/tables/mechanism_jumps.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); stopifnot(who_mech); options(width = 200); sp <- mech_groups
icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
parts <- c("4310", "4320", "4330"); codes <- c(names(who_countries)[who_countries %in% fine_ctrys], parts); dc <- paste0("Deaths", 1:26)
read_who <- function(z, codes, dir, dc) {
  library(data.table); setDTthreads(1); td <- tempfile(); dir.create(td); on.exit(unlink(td, recursive = TRUE)); f <- utils::unzip(paste0(dir, z), exdir = td)
  x <- fread(f[grepl("^Mort", basename(f), ignore.case = TRUE)], colClasses = "character", showProgress = FALSE, select = c("Country", "Admin1", "SubDiv", "Year", "List", "Cause", "Sex", dc))[Country %in% codes & Admin1 == "" & SubDiv == ""]
  x9 <- x[List %in% c("09A", "09B")][Cause %in% c(sprintf("B%02d", c(1:7, 25:32)), "B046", "B323", "B324", "B325")]; x10 <- x[!List %in% c("09A", "09B") & Cause != "AAA"][substr(Cause, 1, 1) %in% c("A", "B", "I", "J")]; c3 <- function(v) as.integer(substr(v, 2, 3)); l1 <- function(v) substr(v, 1, 1)
  # ICD-9: sign -1 takes the named item out of the rest of its group
  a <- rbind(x9[Cause %in% sprintf("B%02d", 1:7)][, `:=`(k = "infect_rest", s = 1)], x9[Cause == "B046"][, `:=`(k = "hepatitis", s = 1)], x9[Cause == "B046"][, `:=`(k = "infect_rest", s = -1)],
    x9[Cause %in% c("B31", "B32")][, `:=`(k = "resp_rest", s = 1)], x9[Cause %in% c("B323", "B324", "B325")][, `:=`(k = "copd", s = 1)], x9[Cause %in% c("B323", "B324", "B325")][, `:=`(k = "resp_rest", s = -1)],
    x9[Cause %in% sprintf("B%02d", 25:30)][, `:=`(k = fcase(Cause == "B27", "ihd", Cause == "B29", "stroke", default = "circ_rest"), s = 1)],
    x10[!(l1(Cause) == "B" & c3(Cause) %in% 20:24)][, `:=`(k = fcase(l1(Cause) == "J" & c3(Cause) %in% 40:47, "copd", l1(Cause) == "J", "resp_rest", l1(Cause) == "I" & c3(Cause) %in% 20:25, "ihd", l1(Cause) == "I" & c3(Cause) %in% 60:69, "stroke", l1(Cause) == "I", "circ_rest", l1(Cause) == "B" & c3(Cause) %in% 15:19, "hepatitis", default = "infect_rest"), s = 1)])
  a[, (dc) := lapply(.SD, function(v) { v <- as.numeric(v); v[is.na(v)] <- 0; v * s }), .SDcols = dc]; a[, lapply(.SD, sum), by = .(Country, Year, Sex, k), .SDcols = dc[7:22]]   # ages 5-84
}
cl <- parallel::makeCluster(3); d <- rbindlist(parallel::clusterApplyLB(cl, c("morticd09.zip", paste0("morticd10_part", 1:6, ".zip")), read_who, codes = codes, dir = dir_who, dc = dc)); parallel::stopCluster(cl)
d <- rbind(d[!Country %in% parts], d[Country %in% parts & !Year %in% unique(d[Country == "4308", Year])][, Country := "4308"])
l <- melt(d, id.vars = c("Country", "Year", "Sex", "k"), variable.name = "a", value.name = "n")[Sex %in% c("1", "2")]; l <- l[, .(n = sum(n)), by = .(country = who_countries[Country], year = as.integer(Year), sex = ifelse(Sex == "1", "m", "f"), age = 5L * (as.integer(sub("Deaths", "", a)) - 6L), k)][age %between% c(20, 75) & year <= 2019]
par <- data.table(k = unlist(sp, use.names = FALSE), parent = rep(names(sp), lengths(sp))); l <- par[l, on = "k"]; stopifnot(!anyNA(l$parent)); if (l[, min(n)] < 0) { say("negative cells:"); print(l[n < 0]) }
old <- fread("data_inter/deaths_who.csv.gz")[sex != "u" & country %in% fine_ctrys & cause %in% names(sp) & age %between% c(20, 75) & year <= 2019]
ck <- merge(l[, .(n = sum(n)), by = .(country, year, sex, age, cause = parent)], old, by = c("country", "year", "sex", "age", "cause"), all = TRUE); ck[is.na(n), n := 0][is.na(deaths), deaths := 0]
say("cells", nrow(ck), "| largest difference from deaths_who.csv.gz", ck[, max(abs(n - deaths))]); stopifnot(ck[, max(abs(n - deaths))] < 1e-6)

# ---- jumps at the change to ICD-10 ---------------------------------------------------------
pp <- fread("data_inter/pop_who_countries.csv.gz"); g <- pp[l, on = .(country, sex, year, age), nomatch = NULL][icd10, on = "country", y0 := i.y0][year %between% list(y0 - 5L, y0 + 4L)]; stopifnot("pop" %in% names(g))
j <- g[, { f <- suppressWarnings(glm(n ~ factor(age) + I(year - y0) + I(year >= y0), offset = log(pop), family = quasipoisson(), data = .SD)); .(jump = round(100 * (exp(tail(coef(f), 1)) - 1))) }, by = .(country, sex, k)]; fwrite(j, "output/tables/mechanism_jumps.csv")
say("jump at ICD-10 (%), median of absolute values and range"); print(j[, .(median = median(abs(jump)), min = min(jump), max = max(jump)), by = k])

# ---- fits: the split causes, and the others copied ---------------------------------------------
old <- readRDS("data_inter/fits_who_fine.rds"); s3 <- tstrsplit(names(old), "|", fixed = TRUE); shr <- l[, .(country, sex, year, age, parent, k, n)][, s := sum(n), by = .(country, sex, year, age, parent)]
dt <- rbindlist(lapply(which(s3[[3]] %in% names(sp)), function(i) { d <- old[[i]]$data; x <- CJ(row = seq_len(nrow(d)), k = sp[[s3[[3]][i]]], sorted = FALSE); x[, `:=`(country = s3[[1]][i], sex = s3[[2]][i], parent = s3[[3]][i], year = d$year[row], age = d$age[row], tot = d$deaths[row], pop = d$pop[row])] }))
x <- shr[dt[, .(country, sex, year, age0 = age - 2, age, parent, k, tot, pop)], on = .(country, sex, year, age = age0, parent, k), .(country, sex, cause = k, year, age = i.age, deaths = fcase(!is.na(n) & s > 0, tot * n / s, default = 0), pop)]
stopifnot(abs(x[, sum(deaths)] - sum(vapply(old[s3[[3]] %in% names(sp)], function(f) sum(f$data$deaths), 1))) < 1e-3)
ls <- split(x, by = c("country", "sex", "cause"), sep = "|", keep.by = FALSE); ls <- ls[vapply(ls, function(z) sum(z$deaths) > 0, TRUE)]
cl <- parallel::makeCluster(3); invisible(parallel::clusterEvalQ(cl, { source("code/00_setup.R"); source("code/apc_functions.R"); setDTthreads(1) }))
new <- parallel::parLapplyLB(cl, ls, function(z) suppressWarnings(apc_fit(z, apc_spec(z, age_basis = "factor"))), chunk.size = 8); parallel::stopCluster(cl)
stopifnot(all(vapply(names(new), function(n) { q <- strsplit(n, "|", fixed = TRUE)[[1]]; o <- old[[paste(q[1], q[2], "all", sep = "|")]]$data; identical(o$age, new[[n]]$data$age) && identical(o$year, new[[n]]$data$year) }, TRUE)))
saveRDS(c(old[!s3[[3]] %in% names(sp)], new), "data_inter/fits_who_mech.rds"); say("new fits", length(new), "| not converged", sum(!vapply(new, `[[`, TRUE, "converged")), "| copied", sum(!s3[[3]] %in% names(sp)))

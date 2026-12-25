# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 36. What is inside other_neoplasms and other: the finest items that exist in
#     both the ICD-9 list and ICD-10, the proposed groups, deaths and jumps
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   WHO zips as in 11; data_inter/deaths_who.csv.gz (to check the sums);
#         data_inter/pop_who_countries.csv.gz
# items   item_map below. ICD-9: items of the Basic Tabulation List (WHO
#         documentation, annex; checked against the extra ICD-9 codes 140-239 of
#         list 09B, which add up to them). ICD-10: 3-character codes, because
#         Belgium 1998-99 has no more. an item with rest9 takes what is left
#         of that 2-digit group after the named items
#         the extra codes 140-239 are not used: Belgium lacks them in 1985 and
#         1987-91, and Colombia always
#         C22 (liver) is 155.0-155.2, but the list only names 155.0: 155.1 and
#         155.2 are in the rest of B09 (gallbladder, other digestive)
#         C50 in men is in the rest of B11 in ICD-9 (B113 = female breast)
# groups  fine_groups of 00_setup.R: items joined where the coding change moved
#         deaths between them, or too few deaths; reasons in txt below
# jump    rate just after against just before the change to ICD-10, ages 20-79:
#         quasi-Poisson, 5 years each side, age group + linear year + step
# run     Rscript code/36_finer_items.R        (3 workers)
# output  data_inter/deaths_who_items.csv.gz (country, year, sex, age, parent, item, deaths)
#         output/tables/finer_items.csv      (items and groups: deaths, share, jump by population)
#         output/tables/finer_cause_list.csv (proposed list: codes, reason, meaning, range of jumps)
#         output/tables/finer_items_colombia.csv (items named in Colombia's list 09A)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); options(width = 230); stopifnot(!who_fine)
it <- function(parent, item, btl, icd10, rest9 = "") data.table(parent, item, btl, icd10, rest9)
N <- "other_neoplasms"; O <- "other"
item_map <- rbind(
  it(N, "mouth_pharynx", "B08", "C00-C14"), it(N, "oesophagus", "B090", "C15"), it(N, "stomach", "B091", "C16"), it(N, "small_intestine", "B092", "C17"),
  it(N, "colorectal", "B093 B094", "C18-C21"), it(N, "liver_primary", "B095", "C22"), it(N, "pancreas", "B096", "C25"),
  it(N, "biliary_oth_digestive", "", "C23-C24 C26 C48", "B09"), it(N, "larynx", "B100", "C32"), it(N, "pleura_oth_thorax", "", "C30-C31 C37-C39 C45", "B10"),
  it(N, "bone", "B110", "C40-C41"), it(N, "melanoma", "B111", "C43"), it(N, "other_skin", "B112", "C44 C46"), it(N, "breast_f", "B113", "C50"),
  it(N, "soft_tissue", "", "C47 C49", "B11"), it(N, "cervix", "B120", "C53"), it(N, "placenta", "B121", "C58"), it(N, "uterus_other", "B122", "C54-C55"),
  it(N, "ovary", "B123", "C56-C57"), it(N, "prostate", "B124", "C61"), it(N, "testis", "B125", "C62"), it(N, "bladder", "B126", "C67"),
  it(N, "kidney_oth_genital", "", "C51-C52 C60 C63-C66 C68", "B12"), it(N, "brain", "B130", "C71"), it(N, "site_unknown_oth", "", "C69-C70 C72-C80 C97", "B13"),
  it(N, "leukaemia", "B141", "C91-C95"), it(N, "lymphoma_myeloma", "", "C81-C90 C96", "B14"), it(N, "benign_uncertain", "B15 B16 B17", "D00-D48"),
  it(O, "endocrine", "", "E00-E09 E15-E39 E65-E90", "B18"), it(O, "nutrition", "B19", "E40-E64"), it(O, "blood", "B20", "D50-D89 U04 U12"),
  it(O, "dementia", "B210", "F00-F03"), it(O, "alcohol", "B215", "F10"), it(O, "drugs", "B216", "F11-F19"), it(O, "oth_mental", "", "F04-F09 F20-F99", "B21"),
  it(O, "parkinson", "B221", "G20-G22"), it(O, "alzheimer_mnd_oth", "B222", "G10-G14 G23-G26 G30-G32 G95"), it(O, "multiple_sclerosis", "B223", "G35"),
  it(O, "epilepsy", "B225", "G40-G41"), it(O, "oth_nervous", "", "G00-G09 G36-G37 G43-G94 G96-G99", "B22"), it(O, "eye_ear", "B23 B24", "H00-H95"),
  it(O, "kidney_disease", "B350", "N00-N08 N17-N19 N25-N27"), it(O, "oth_urinary", "", "N10-N16 N20-N23 N28-N39", "B35"), it(O, "genital", "B36 B37", "N40-N99"),
  it(O, "maternal", "B38 B39 B40 B41", "O00-O99"), it(O, "skin", "B42", "L00-L99"), it(O, "musculoskeletal", "B43", "M00-M99"),
  it(O, "congenital", "B44", "Q00-Q99"), it(O, "perinatal", "B45", "P00-P96"))
stopifnot(setequal(fine_map$item, item_map$item), !anyDuplicated(fine_map$item), fine_map[item_map, on = .(item), all(parent == i.parent)])
sp <- function(s) strsplit(s, " ")[[1]]
exp10 <- function(s) unlist(lapply(sp(s), function(r) { p <- strsplit(r, "-")[[1]]; if (length(p) == 1) p else sprintf("%s%02d", substr(r, 1, 1), as.integer(substr(p[1], 2, 3)):as.integer(substr(p[2], 2, 3))) }))
m10 <- item_map[, .(c3 = exp10(icd10)), by = .(parent, item)]; stopifnot(!anyDuplicated(m10$c3))
m9 <- item_map[btl != "", .(code = sp(btl)), by = .(parent, item)]; r9 <- item_map[rest9 != "", .(parent, item, code = rest9)]

# ---- raw rows, report countries and those of the finer list (UK 2000 = sum of its parts, as in 11) -------
ctrys <- union(who_report_ctrys, fine_ctrys); codes <- names(who_countries)[who_countries %in% ctrys]; parts <- c("4310", "4320", "4330"); dcols <- paste0("Deaths", 1:26); by9 <- c("Country", "Year", "Sex", "parent", "item")
read_who <- function(z, codes, dir, dcols) {
  library(data.table); setDTthreads(1); td <- tempfile(); dir.create(td); on.exit(unlink(td, recursive = TRUE)); f <- utils::unzip(paste0(dir, z), exdir = td)
  x <- fread(f[grepl("^Mort", basename(f), ignore.case = TRUE)], colClasses = "character", showProgress = FALSE, select = c("Country", "Admin1", "SubDiv", "Year", "List", "Cause", "Sex", "Frmat", dcols))
  x[Country %in% codes & Admin1 == "" & SubDiv == "" & Frmat %in% c("00", "01", "02")][, c("Admin1", "SubDiv") := NULL]
}
cl <- parallel::makeCluster(3); d <- rbindlist(parallel::clusterApplyLB(cl, c("morticd09.zip", paste0("morticd10_part", 1:6, ".zip")), read_who, codes = c(codes, parts), dir = dir_who, dcols = dcols)); say("rows", nrow(d))
fill <- d[Country %in% parts & !Year %in% unique(d[Country == "4308", Year])][, Country := "4308"]; d <- rbind(d[!Country %in% parts], fill); nine <- c("09A", "09B")
# ICD-10: classify each code once; keep only the rows of the two groups
u <- unique(d[!List %in% nine & Cause != "AAA", .(Cause)]); u[, `:=`(c3 = substr(Cause, 1, 3), parent = split_icd10(Cause, cause_icd10(Cause)))]
u <- u[parent %in% c(N, O) & !c3 %in% c("U01", "U02", "U03")]; u[m10, on = .(c3), item := i.item]; if (u[, anyNA(item)]) { print(u[is.na(item)]); stop("codes outside the map") }
b <- d[List %in% nine]; x <- u[d[!List %in% nine], on = .(Cause), nomatch = NULL]; x[c3 == "C50" & Sex != "2", item := "soft_tissue"]
num <- function(z) z[, (dcols) := lapply(.SD, function(v) fcoalesce(as.numeric(fifelse(v == "", NA_character_, v)), 0)), .SDcols = dcols]; num(b); num(x)
# ICD-9: named items; the rest of each 2-digit group = group minus its named items
cols <- c(by9, dcols); named <- c(m9$code, "B101", "B181", "B184", "B185")
x1 <- b[m9, on = .(Cause = code), nomatch = NULL][, ..cols]; x2 <- b[r9, on = .(Cause = code), nomatch = NULL][, ..cols]
sb <- b[Cause %in% named & nchar(Cause) == 4][, code := substr(Cause, 1, 3)][r9, on = .(code), nomatch = NULL][, ..cols]; sb[, (dcols) := lapply(.SD, `-`), .SDcols = dcols]
z <- rbind(x1, x2, sb, x[, ..cols])[, lapply(.SD, sum), by = by9, .SDcols = dcols[-1]]

# ---- ages as in 11; check: items add up to the current groups, cell by cell -----------
l <- melt(z, id.vars = by9, variable.name = "k", value.name = "deaths")[deaths != 0]; l[, k := as.integer(sub("Deaths", "", k))]
l[, age := age_group(fcase(k == 2, 0L, k <= 6, k - 2L, k <= 25, 5L * (k - 6L), default = NA_integer_))]
o <- l[, .(deaths = sum(deaths)), by = .(country = who_countries[Country], year = as.integer(Year), sex = fcase(Sex == "1", "m", Sex == "2", "f", default = "u"), age, parent, item)][abs(deaths) > 1e-9]
if (nrow(o[deaths < 0])) { say("negative cells (sub-item larger than its group):"); print(o[deaths < 0]) }
old <- fread("data_inter/deaths_who.csv.gz"); ky <- c("country", "year", "sex", "age", "cause")
ck <- merge(o[, .(new = sum(deaths)), by = .(country, year, sex, age, cause = parent)], old[country %in% ctrys & cause %in% c(N, O)], by = ky, all = TRUE); ck[is.na(new), new := 0][is.na(deaths), deaths := 0]
say("cells of the two groups", nrow(ck), "| largest difference from deaths_who.csv.gz", ck[, max(abs(new - deaths))]); stopifnot(ck[, max(abs(new - deaths))] < 1e-6)
setorder(o, country, year, sex, age, parent, item); fwrite(o, "data_inter/deaths_who_items.csv.gz")

# ---- deaths, shares and jumps, ages 20-79, to 2019, for items and groups ------------------
pop <- fread("data_inter/pop_who_countries.csv.gz"); y10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]; bo <- 1946:1964
s <- o[year <= 2019 & age %between% c(20, 75) & sex != "u"][fine_map, on = .(item), group := i.group]
s <- rbind(s[, .(level = "item", name = item, country, year, sex, age, deaths)], s[, .(level = "group", name = group, country, year, sex, age, deaths)])[, .(deaths = sum(deaths)), by = .(level, name, country, year, sex, age)]
nm <- unique(s[, .(level, name)]); g <- unique(o[year <= 2019, .(country, year)])[, CJ(i = seq_len(nrow(nm)), sex = c("m", "f"), age = seq(20L, 75L, 5L)), by = .(country, year)]; g[, `:=`(level = nm$level[i], name = nm$name[i], i = NULL)]
g <- y10[pop[s[g, on = .(level, name, country, year, sex, age)], on = .(country, sex, year, age)], on = "country"][is.na(deaths), deaths := 0]
jump <- function(q) {
  q <- q[year >= y0 - 5 & year < y0 + 5]; if (min(sum(q$deaths[q$year < q$y0]), sum(q$deaths[q$year >= q$y0])) < 25) return(NULL)
  m <- summary(suppressWarnings(glm(deaths ~ factor(age) + I(year - y0) + I(year >= y0), offset = log(pop), family = quasipoisson(), data = q)))$coefficients
  data.table(q[1, .(country, sex, level, name)], jump = m[nrow(m), 1], jump_se = m[nrow(m), 2])
}
invisible(parallel::clusterEvalQ(cl, library(data.table))); jp <- rbindlist(parallel::parLapplyLB(cl, split(g, by = c("country", "sex", "level", "name")), jump, chunk.size = 60)); parallel::stopCluster(cl)
tot <- old[year <= 2019 & age %between% c(20, 75) & sex != "u", .(all_boom = sum(deaths[(year - age - 2) %in% bo])), by = .(country, sex)]
tb <- g[, .(deaths = sum(deaths), per_year = sum(deaths) / uniqueN(year), boom = sum(deaths[(year - age - 2) %in% bo])), by = .(country, sex, level, name)]
tb <- jp[tot[tb, on = .(country, sex)], on = .(country, sex, level, name)][, pct_boom := 100 * boom / all_boom][, all_boom := NULL]
tb <- merge(tb, rbind(item_map[, .(name = item, parent, level = "item")], unique(fine_map[, .(name = group, parent, level = "group")])), by = c("name", "level")); setorder(tb, level, parent, name, country, sex)
setcolorder(tb, c("level", "parent", "name", "country", "sex", "deaths", "per_year", "boom", "pct_boom", "jump", "jump_se")); fwrite(tb, "output/tables/finer_items.csv")
col <- unique(b[Country == "2130", Cause]); fwrite(item_map[, .(parent, item, named_in_09A = btl != "" & vapply(btl, function(v) all(sp(v) %in% col), TRUE)), ], "output/tables/finer_items_colombia.csv")

# ---- the proposed list -----------------------------------------------------------------
txt <- rbindlist(list(
  list("upper_aerodig", "Mouth, pharynx, oesophagus, larynx", "joined: same causes, no jump", "smoking and alcohol"),
  list("stomach", "Stomach", "kept: many deaths, no jump", "H. pylori infection, diet; falling over cohorts"),
  list("colorectal", "Colon, rectum, anus", "kept: many deaths, no jump", "diet, obesity, alcohol; screening since the 2000s"),
  list("liver_biliary", "Liver, bile ducts, gallbladder, other digestive", "joined: the ICD-9 list names only part of liver cancer; alone it jumps by 19 to 236 %", "alcohol, hepatitis B and C"),
  list("pancreas", "Pancreas", "kept: many deaths, no jump", "smoking, obesity"),
  list("breast", "Breast (women)", "kept: largest cancer in women, no jump; men in rest", "fertility, hormones; screening and treatment"),
  list("uterus", "Cervix and rest of uterus", "joined: part of uterus not stated in up to 80 % of deaths, and this share changes", "HPV infection and screening (cervix); obesity (body)"),
  list("ovary", "Ovary and tubes", "kept: no jump", "fertility, contraceptive pill"),
  list("prostate", "Prostate", "kept: no jump; few deaths of these cohorts so far", "screening and treatment"),
  list("bladder_kidney", "Bladder, kidney, other urinary, penis, vulva and vagina", "joined: the list has no item for kidney", "smoking"),
  list("melanoma", "Melanoma of skin", "kept: no jump; few deaths in small countries", "sun exposure"),
  list("brain", "Brain", "kept: no jump", "diagnosis; no known cohort cause"),
  list("lymph_leuk", "Lymphoma, myeloma, leukaemia", "joined: smaller jump together in Canada and the Netherlands; can be split", "treatment; HIV and other infections"),
  list("unknown_site", "Unknown or secondary site, pleura and other chest, eye, meninges, thyroid", "joined: in France the change moved deaths from chest to unknown site; still jumps", "mixed: undiagnosed cancers (many smoking-related), asbestos (pleura)"),
  list("benign_uncertain", "Benign, in situ and uncertain tumours", "kept apart because it jumps (myelodysplastic syndromes)", "coding; do not interpret"),
  list("neopl_rest", "Bone, soft tissue, other skin, small intestine, testis, placenta, male breast", "joined: too few deaths each", "mixed; includes Kaposi sarcoma"),
  list("alcohol", "Alcohol use disorders", "kept for its meaning; jumps in some countries", "alcohol (only the part coded as a mental disorder)"),
  list("drugs_mental", "Drug use and other mental disorders", "joined: the change moved deaths from other mental to drugs; still jumps", "drugs (heroin); coding"),
  list("neurodegen", "Dementia, Alzheimer, Parkinson, motor neurone disease", "joined: deaths move between mental and nervous chapters; still jumps", "old age, diagnosis"),
  list("nervous_rest", "Epilepsy, multiple sclerosis, other nervous", "joined: jumps", "mixed"),
  list("endocrine_nutr", "Endocrine, metabolic and nutritional, without diabetes", "joined: few nutrition deaths", "obesity, lipids"),
  list("genitourinary", "Kidney disease, urinary infections, genital", "joined: kidney jumps, the sum hardly", "diabetes and blood pressure"),
  list("musc_skin", "Musculoskeletal and skin", "joined: few deaths; jumps", "mixed"),
  list("other_rest", "Blood and immune, congenital, maternal, perinatal, eye and ear", "joined: few deaths; blood loses deaths to uncertain tumours", "mixed")))
setnames(txt, c("group", "content", "why", "could_mean")); stopifnot(setequal(txt$group, fine_map$group))
cd <- item_map[fine_map, on = .(item)][, .(parent = parent[1], items = paste(item, collapse = " + "), icd9_list = paste(trimws(paste(btl, ifelse(rest9 == "", "", paste("rest of", rest9)))), collapse = ", "), icd10 = paste(icd10, collapse = " ")), by = group]
w8 <- tb[level == "group" & country != "colombia"]; rg <- w8[, .(pct_boom_min = round(min(pct_boom[deaths > 0]), 1), pct_boom_max = round(max(pct_boom), 1), min_deaths_per_year = round(min(per_year[deaths > 0])), jump_min = round(100 * (exp(min(jump, na.rm = TRUE)) - 1)), jump_max = round(100 * (exp(max(jump, na.rm = TRUE)) - 1)), median_abs_jump = round(100 * median(abs(exp(jump) - 1), na.rm = TRUE))), by = .(group = name)]
pl <- rg[cd[txt, on = "group"], on = "group"]; setcolorder(pl, c("parent", "group", "content", "icd9_list", "icd10", "why", "could_mean")); fwrite(pl, "output/tables/finer_cause_list.csv")
print(pl[, !c("items", "why", "could_mean", "content", "icd10", "icd9_list")]); say("done")

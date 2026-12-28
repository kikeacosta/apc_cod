# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 00. Setup: paths, packages and the cause classification
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Run every script from the project root with R 4.5.x (the Brazilian dbc files
# of 1979-1989 are read with microdatasus::read_dbc, installed there).
# The microdata are read IN PLACE from D:/data (see D:/data/README.txt) and
# only aggregated tables are written into the project.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
suppressPackageStartupMessages({
  library(data.table)
  library(splines)
  library(ggplot2)
  library(patchwork)
})

dir_bra <- "D:/data/brazil_mortality/"
dir_mex <- "D:/data/mexico_mortality/"
dir_wpp <- "C:/Users/kikep/gits/chess_apc/raw/wpp/"
# WHO Mortality Database, release of Feb 2026 (ICD-9 and ICD-10 parts 1-6) and
# its population file (same release, kept with colombia_homicidios)
dir_who <- "I:/My Drive/gits_drive/who_mortdb/data_input/"
file_who_pop <- "C:/Users/kikep/gits/colombia_homicidios/data_input/who_mdb/mort_pop.zip"

# WHO countries used (WHO code -> name). UK = 4308, built from England and
# Wales (4310), Northern Ireland (4320) and Scotland (4330) where 4308 is
# missing (2000)
who_countries <- c("2450" = "usa", "4080" = "france", "4308" = "uk", "4180" = "italy", "4280" = "spain",
                   "2090" = "canada", "2130" = "colombia", "4210" = "netherlands", "4020" = "belgium",
                   "2070" = "brazil", "2310" = "mexico", "3160" = "japan", "4272" = "russia", "2020" = "argentina",
                   "4303" = "ukraine", "5020" = "australia", "4150" = "hungary")
who_iso3 <- c(usa = "USA", france = "FRA", uk = "GBR", italy = "ITA", spain = "ESP", canada = "CAN", colombia = "COL",
              netherlands = "NLD", belgium = "BEL", brazil = "BRA", mexico = "MEX", japan = "JPN", russia = "RUS",
              argentina = "ARG", ukraine = "UKR", australia = "AUS", hungary = "HUN")
# countries of the report's WHO sections (15-21): the original 9 (user,
# 2026-12-11). 14 fits every country of who_iso3; env WHO_CTRYS=all runs
# 15-21 on all of them, outputs suffixed "_all"
who_report_ctrys <- c("usa", "france", "uk", "italy", "spain", "canada", "colombia", "netherlands", "belgium")
# countries of H and of the method comparison (33, 35b): the 9 plus three added
# by the user on 2026-12-24. 15-32 stay on the 9
who_index_ctrys <- c(who_report_ctrys, "australia", "japan", "hungary")
who_ctrys <- if (Sys.getenv("WHO_CTRYS") == "all") names(who_iso3) else who_report_ctrys
who_ctry_sfx <- if (identical(who_ctrys, who_report_ctrys)) "" else "_all"
# countries whose all-cause fits (both sexes) observe every cohort of xs: the
# cohort-window analyses (16, 18-21, xs = 1915-1995) need them all. leaves
# out Ukraine (no 2013 and 2016 in the WHO file: cohort 1994 is never
# observed with ages 20-79); the 9 report countries all pass
who_core_ctrys <- function(fits, ctrys, xs = 1915:1995) {
  ok <- vapply(ctrys, function(ct) all(vapply(c("m", "f"), function(sx) {
    f <- fits[[paste(ct, sx, "all", sep = "|")]]
    !is.null(f) && all(xs %in% (f$data$year - f$data$age))
  }, logical(1))), logical(1))
  if (any(!ok)) say("left out (not every cohort", min(xs), "-", max(xs), "observed):", paste(ctrys[!ok], collapse = ", "))
  ctrys[ok]
}

# Harmonised WHO age groups: 0, 1-4, 5-9, ..., 80-84, 85+ (lower bound). The
# ICD-9 years are coded to 85+ only (WHO age formats 01/02)
who_ages <- c(0L, 1L, seq(5L, 85L, 5L))

# Age window of the WHO APC models (14 onwards): [lower, upper) in exact
# ages. Main: 20-80, the groups 20-24, ..., 75-79 (decided 2026-12-11).
# Env WHO_AGES=0-84 refits on 0, 1-4, ..., 80-84 (the earlier main window);
# its outputs get the suffix "_a0_84" (archived in output/archive_a0_84)
who_age_lim <- if (Sys.getenv("WHO_AGES") == "0-84") c(0L, 85L) else c(20L, 80L)
who_age_sfx <- if (identical(who_age_lim, c(20L, 80L))) "" else "_a0_84"
who_sfx <- paste0(who_age_sfx, who_ctry_sfx)   # outputs of 15-21
# Curve on which 18-21 detect the disadvantaged cohorts (2026-12-11):
#   "causes" (main)  G, the all-cause cohort curvature implied by the cause
#                    models (decompose_apc). The all-cause APC model has a
#                    cohort curvature of its own even when no cause has one:
#                    the log of a sum of causes with different drifts is
#                    convex in the cohort (22_additivity_checks.R). G is free
#                    of that composition term and its cause split is exact
#   "allcause"       the all-cause model's own curvature (the earlier
#                    version); env WHO_TARGET=allcause, outputs "_allc"
who_target <- if (Sys.getenv("WHO_TARGET") == "allcause") "allcause" else "causes"
who_tgt_sfx <- if (who_target == "allcause") "_allc" else ""
who_age_lab <- sprintf("ages %d-%d", who_age_lim[1], who_age_lim[2] - 1L)
who_e_lab <- sprintf("e(%d-%d)", who_age_lim[1], who_age_lim[2])
who_e_rng <- sprintf("%d-%d", who_age_lim[1], who_age_lim[2])
# abridged life table over the window (19, 20): group widths n_x and
# separation factors a_x; a0 and 4a1 from Coale-Demeny West when the window
# starts at 0, n/2 elsewhere
who_lb <- who_ages[who_ages >= who_age_lim[1] & who_ages < who_age_lim[2]]
who_nx <- diff(c(who_lb, who_age_lim[2])); who_ng <- length(who_lb)
who_ax <- function(m, sx) {
  a <- matrix(who_nx / 2, who_ng, ncol(m))
  if (who_lb[1] == 0L) {
    m0 <- m[1, ]
    a[1, ] <- if (sx == "m") ifelse(m0 >= 0.107, 0.330, 0.045 + 2.684 * m0) else ifelse(m0 >= 0.107, 0.350, 0.053 + 2.800 * m0)
    a[2, ] <- if (sx == "m") ifelse(m0 >= 0.107, 1.352, 1.651 - 2.816 * m0) else ifelse(m0 >= 0.107, 1.361, 1.522 - 1.518 * m0)
  }
  a
}

# WHO cause groups: the 13 of `causes` with neoplasms and digestive split
#   lung_cancer      C33-C34            162 (BTL B101)
#   other_neoplasms  rest of C00-D48    rest of 140-239
#   liver            K70, K73-K74       571 (BTL B347) chronic liver
#                                       disease and cirrhosis
#   other_digestive  rest of K00-K93    rest of 520-579
# and drug overdoses taken out of other external causes
#   overdose         X40-X44            E850-E858 (BTL B480) accidental
#                                       poisoning by drugs, medicaments and
#                                       biologicals
# accidental intent only: the ICD-9 list does not separate drug poisonings
# of suicidal (stay in suicide) or undetermined intent (stay in other
# external), so the ICD-10 years are kept on the same definition
who_causes <- c("infectious", "hiv", "lung_cancer", "other_neoplasms", "diabetes", "circulatory", "respiratory", "liver",
                "other_digestive", "ill_defined", "transport", "overdose", "suicide", "homicide", "other_external", "covid",
                "other")

# Finer causes (2026-12-23): env WHO_CAUSES=fine splits other_neoplasms
# and other into the groups below (items of 36; codes and reasons in
# output/tables/finer_cause_list.csv). they add up exactly to the two groups.
# inputs and outputs get the suffix "_fine". Colombia is left out: its ICD-9
# list (09A) does not name pancreas, ovary, brain, lymphoma, Parkinson or other nervous
# items (Australia, Japan and Hungary have them). only 33, 36-41, 43 and 44 know the switch; the others stop, so
# that no existing table is overwritten
fine_groups <- list(
  other_neoplasms = list(upper_aerodig = c("mouth_pharynx", "oesophagus", "larynx"), stomach = "stomach", colorectal = "colorectal",
    liver_biliary = c("liver_primary", "biliary_oth_digestive"), pancreas = "pancreas", breast = "breast_f", uterus = c("cervix", "uterus_other"),
    ovary = "ovary", prostate = "prostate", bladder_kidney = c("bladder", "kidney_oth_genital"), melanoma = "melanoma", brain = "brain",
    lymph_leuk = c("leukaemia", "lymphoma_myeloma"), unknown_site = c("site_unknown_oth", "pleura_oth_thorax"), benign_uncertain = "benign_uncertain",
    neopl_rest = c("small_intestine", "bone", "other_skin", "soft_tissue", "placenta", "testis")),
  other = list(alcohol = "alcohol", drugs_mental = c("drugs", "oth_mental"), neurodegen = c("dementia", "alzheimer_mnd_oth", "parkinson"),
    nervous_rest = c("multiple_sclerosis", "epilepsy", "oth_nervous"), endocrine_nutr = c("endocrine", "nutrition"),
    genitourinary = c("kidney_disease", "oth_urinary", "genital"), musc_skin = c("musculoskeletal", "skin"),
    other_rest = c("blood", "eye_ear", "maternal", "congenital", "perinatal")))
fine_map <- rbindlist(lapply(names(fine_groups), function(p) rbindlist(lapply(names(fine_groups[[p]]), function(g) data.table(parent = p, group = g, item = fine_groups[[p]][[g]])))))
fine_ctrys <- setdiff(if (exists("who_index_ctrys")) who_index_ctrys else who_report_ctrys, "colombia")   # who_index_ctrys: 12 countries of 33, on the method-comparison branch
# WHO_CAUSES=mech: the finer list with three more causes split, to group causes by mechanism (43); suffix "_mech"
mech_groups <- list(respiratory = c("copd", "resp_rest"), infectious = c("hepatitis", "infect_rest"), circulatory = c("ihd", "stroke", "circ_rest"))
# weights of H. main version since 2026-12-26 (user decision): H_WEIGHTS=symmetric, half the cause shares of the target cohorts and half those of
# their neighbours; tables with suffix "_sym". without it, the shares of cohorts 1946-1964 alone: main version until then, now one of the versions of h_versions()
h_sym <- Sys.getenv("H_WEIGHTS") == "symmetric"; h_sfx <- if (h_sym) "_sym" else ""; stopifnot(Sys.getenv("H_WEIGHTS") %in% c("", "target", "symmetric"))
# H of 33 in every version, one choice changed at a time. with symmetric weights the former ones are one more version, "w_1946_64". causes: "", "_fine" or "_mech"
h_versions <- function(causes = "") {
  f <- function(s) data.table::fread(paste0("output/tables/refine_H_main", causes, s, ".csv")); if (h_sym) rbind(f(h_sfx), f("")[version == "main"][, version := "w_1946_64"]) else f("")
}
who_mech <- Sys.getenv("WHO_CAUSES") == "mech"; who_fine <- who_mech || Sys.getenv("WHO_CAUSES") == "fine"; who_cause_sfx <- if (who_mech) "_mech" else if (who_fine) "_fine" else ""
if (who_fine) {
  script <- basename(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
  if (length(script) && !grepl(if (who_mech) "^(33|41|43|44)_" else "^(33|36|37|38|39|40|41)_", script)) stop(script, " does not know WHO_CAUSES=", Sys.getenv("WHO_CAUSES"))
  who_causes <- c(setdiff(who_causes, c("covid", names(fine_groups))), unique(fine_map$group), "covid")
  if (who_mech) who_causes <- c(setdiff(who_causes, c("covid", names(mech_groups))), unlist(mech_groups, use.names = FALSE), "covid")
  who_ctrys <- who_report_ctrys <- who_index_ctrys <- fine_ctrys   # who_index_ctrys: country list of 33 on the method-comparison branch
}
split_icd10 <- function(code, cause) {
  c3 <- substr(toupper(gsub("[^A-Za-z0-9]", "", code)), 1, 3)
  fcase(c3 %in% c("X40", "X41", "X42", "X43", "X44"), "overdose",
        c3 %in% c("B20", "B21", "B22", "B23", "B24"), "hiv",
        cause == "neoplasms" & c3 %in% c("C33", "C34"), "lung_cancer",
        cause == "neoplasms", "other_neoplasms",
        cause == "digestive" & c3 %in% c("K70", "K73", "K74"), "liver",
        cause == "digestive", "other_digestive",
        default = cause)
}
age_group <- function(a) who_ages[findInterval(a, who_ages)]

for (d in c("data_inter", "output/tables", "output/fits", "figures")) dir.create(d, recursive = TRUE, showWarnings = FALSE)

say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")

# ---------------------------------------------------------------------------
# Cause groups (underlying cause). Same 13 groups in ICD-9 and ICD-10:
#   infectious      A00-B99                 001-139
#   neoplasms       C00-D48                 140-239
#   diabetes        E10-E14                 250
#   circulatory     I00-I99                 390-459
#   respiratory     J00-J99                 460-519
#   digestive       K00-K93                 520-579
#   ill_defined     R00-R99                 780-799
#   transport       V01-V99                 E800-E848
#   suicide         X60-X84, Y87.0          E950-E959
#   homicide        X85-Y09, Y87.1, Y35,    E960-E978 (assault and legal
#                   Y89.0                   intervention)
#   other_external  the rest of V01-Y98     the rest of E800-E999
#                   (incl. undetermined intent)
#   covid           U07.1, U07.2, U09, U10  -
#   other           everything else (maternal, perinatal, congenital, ...)
# ICD-9 external causes come without the letter E (e.g. 9654) in both SIM
# and INEGI: an underlying cause is never a nature-of-injury code, so 800-999
# are external causes.
# ---------------------------------------------------------------------------
causes <- c("infectious", "neoplasms", "diabetes", "circulatory", "respiratory", "digestive", "ill_defined",
            "transport", "suicide", "homicide", "other_external", "covid", "other")

cause_icd9 <- function(code) {
  code <- gsub("[^0-9]", "", code)
  n <- suppressWarnings(as.integer(substr(code, 1, 3)))
  fcase(is.na(n), "other",
        n <= 139, "infectious",
        n <= 239, "neoplasms",
        n == 250, "diabetes",
        n >= 390 & n <= 459, "circulatory",
        n >= 460 & n <= 519, "respiratory",
        n >= 520 & n <= 579, "digestive",
        n >= 780 & n <= 799, "ill_defined",
        n >= 800 & n <= 848, "transport",
        n >= 950 & n <= 959, "suicide",
        n >= 960 & n <= 978, "homicide",
        n >= 800, "other_external",
        default = "other")
}

cause_icd10 <- function(code) {
  code <- toupper(gsub("[^A-Za-z0-9]", "", code))
  l <- substr(code, 1, 1); n <- suppressWarnings(as.integer(substr(code, 2, 3))); c4 <- substr(code, 1, 4)
  fcase(is.na(n), "other",
        c4 == "Y870", "suicide",
        c4 %in% c("Y871", "Y890"), "homicide",
        l == "U" & n %in% c(7L, 9L, 10L), "covid",
        l %in% c("A", "B"), "infectious",
        l == "C" | (l == "D" & n <= 48), "neoplasms",
        l == "E" & n >= 10 & n <= 14, "diabetes",
        l == "I", "circulatory",
        l == "J", "respiratory",
        l == "K", "digestive",
        l == "R", "ill_defined",
        l == "V", "transport",
        l == "X" & n >= 60 & n <= 84, "suicide",
        (l == "X" & n >= 85) | (l == "Y" & n <= 9) | (l == "Y" & n == 35), "homicide",
        l %in% c("W", "X", "Y"), "other_external",
        default = "other")
}

# cause groups for the share charts (16, 18): 11 groups, palette validated for
# adjacent-pair CVD separation on white (grey = residual group)
cause_grp <- c(circulatory = "Circulatory & diabetes", diabetes = "Circulatory & diabetes", lung_cancer = "Lung cancer",
               other_neoplasms = "Other neoplasms", liver = "Liver (cirrhosis)", overdose = "Drug overdose",
               suicide = "Suicide", homicide = "Homicide", transport = "Transport & other external",
               other_external = "Transport & other external", hiv = "HIV/AIDS",
               infectious = "Other infectious & respiratory", respiratory = "Other infectious & respiratory",
               other_digestive = "Other (incl. other digestive, ill-defined)", ill_defined = "Other (incl. other digestive, ill-defined)",
               other = "Other (incl. other digestive, ill-defined)")
cause_grp_order <- c("Circulatory & diabetes", "Lung cancer", "Other neoplasms", "Liver (cirrhosis)", "Drug overdose", "Suicide",
                     "Homicide", "Transport & other external", "HIV/AIDS", "Other infectious & respiratory",
                     "Other (incl. other digestive, ill-defined)")
cause_grp_pal <- setNames(c("#257de0", "#f47230", "#00b894", "#6a4ce2", "#ec4647", "#f2a600", "#a8501c", "#26b5e8", "#ee7fac",
                            "#9c2f86", "#999999"), cause_grp_order)
cause_grp_txt <- setNames(c("#ffffff", "#ffffff", "#ffffff", "#ffffff", "#ffffff", "#191919", "#ffffff", "#191919", "#191919",
                            "#ffffff", "#191919"), cause_grp_order)

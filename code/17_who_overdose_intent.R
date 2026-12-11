# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 17. Sensitivity: drug overdoses of all intents vs accidental only,
#     ICD-10 years
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# definitions
#   A accidental   X40-X44 (cause "overdose" of the main fits; the only one
#                  available in the ICD-9 years)
#   B all intents  X40-X44, X60-X64 (taken from suicide), X85 (from
#                  homicide), Y10-Y14 (from other external)
# window   each country's ICD-10 years to 2019 (canada 2000, colombia 1997,
#          france 2000, italy 2003, spain 1999, uk 2001, usa 1999,
#          netherlands 1996, belgium 1998), ages 0-84 in 5-year groups
# model    as in 14 (apc_functions.R, grouped ages); both definitions fitted
#          on the same window, so they differ only in the definition
# moves    deaths of known age and sex (unknown age/sex of the drug codes
#          are < 0.1 % in these countries; their redistributed share stays
#          in the cause of origin)
# output   output/tables/overdose_intent_shares.csv  (deaths by intent)
#          output/tables/overdose_intent_compare.csv (drift, cohort curvature
#            correlation, 1950s penalty of overdose, by definition)
#          output/tables/overdose_intent_boomer.csv  (contributions to the
#            cohort hump detected in 16, both rules, both definitions; the
#            ICD-10-window fits, with the hump bounds of the main fits)
#          figures/overdose_intent_cohort.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
inp <- readRDS("data_inter/apc_input_who.rds")
od <- fread("data_inter/deaths_who_drug_intent.csv.gz")
cov <- fread("output/tables/who_coverage.csv", colClasses = list(character = c("Country", "list", "frmat")))
start10 <- cov[list %in% c("104", "10M", "103"), .(start = min(from)), by = country]
cs <- setdiff(who_causes, "covid")

# ---- shares by intent ------------------------------------------------------------
sh <- od[start10, on = "country"][year >= start & year <= 2019, .(deaths = sum(deaths)), by = .(country, intent)]
sh[, pct := round(100 * deaths / sum(deaths), 1), by = country]
fwrite(sh, paste0("output/tables/overdose_intent_shares", who_sfx, ".csv"))
print(dcast(sh, country ~ intent, value.var = "pct", fill = 0))

# ---- the two inputs ------------------------------------------------------------
base <- inp[start10, on = "country"][year >= start & year <= 2019 & age >= who_age_lim[1] & age < who_age_lim[2]][country %in% who_ctrys][, start := NULL]
mv <- od[!is.na(age) & sex %in% c("m", "f") & age >= who_age_lim[1] & age < who_age_lim[2] & intent != "accidental",
         .(moved = sum(deaths)), by = .(country, year, sex, age, cause = fcase(intent == "suicide", "suicide",
                                                                              intent == "assault", "homicide",
                                                                              default = "other_external"))]
B <- mv[copy(base), on = .(country, year, sex, age, cause)][is.na(moved), moved := 0]
B[, deaths := deaths - moved]
stopifnot(B[, min(deaths)] > -1e-6)
B[, deaths := pmax(deaths, 0)]
add <- mv[, .(moved = sum(moved)), by = .(country, year, sex, age)]
B <- add[B, on = .(country, year, sex, age)][is.na(moved), moved := 0]
B[cause == "overdose", deaths := deaths + moved][, moved := NULL]
stopifnot(abs(B[cause != "all", sum(deaths)] - base[cause != "all", sum(deaths)]) < 1e-6 * base[cause != "all", sum(deaths)])

prep <- function(dt) dt[, .(year, age = fifelse(age == 0L, 0L, fifelse(age == 1L, 2L, age + 2L)), deaths, pop)]
changed <- c("overdose", "suicide", "homicide", "other_external")
fits <- list(A = list(), B = list())
for (ctry in unique(base$country)) for (sx in c("m", "f")) for (k in c("all", cs)) {
  key <- paste(ctry, sx, k, sep = "|")
  dA <- prep(base[country == ctry & sex == sx & cause == k])
  fits$A[[key]] <- apc_fit(dA, apc_spec(dA, age_basis = "factor"))
  fits$B[[key]] <- if (k %in% changed) {
    dB <- prep(B[country == ctry & sex == sx & cause == k]); apc_fit(dB, apc_spec(dB, age_basis = "factor"))
  } else fits$A[[key]]
}
say("fits done:", length(fits$A), "per definition")
saveRDS(fits, paste0("data_inter/fits_who_overdose_intent", who_sfx, ".rds"))

# ---- comparison of the overdose models ---------------------------------------
windows <- list(core = 1950:1959, left = 1935:1944, right = 1965:1974)
weights <- function(x) (x %in% windows$core) / 10 - 0.5 * (x %in% windows$left) / 10 - 0.5 * (x %in% windows$right) / 10
penalty <- function(f) {
  ic <- which(f$block == "C"); a <- as.vector(weights(f$spec$cohort_grid) %*% f$bases$C)
  c(est = sum(a * f$coef[ic]), se = sqrt(as.numeric(t(a) %*% f$vcov[ic, ic] %*% a)))
}
cmp <- rbindlist(lapply(unique(base$country), function(ctry) rbindlist(lapply(c("m", "f"), function(sx) {
  key <- paste(ctry, sx, "overdose", sep = "|"); a <- apc_components(fits$A[[key]]); b <- apc_components(fits$B[[key]])
  ca <- a$cohort_curv[x %between% c(1935, 1995)]; cb <- b$cohort_curv[x %between% c(1935, 1995)]
  pa <- penalty(fits$A[[key]]); pb <- penalty(fits$B[[key]])
  data.table(country = ctry, sex = sx, deaths_A = sum(fits$A[[key]]$data$deaths), deaths_B = sum(fits$B[[key]]$data$deaths),
             drift_A = a$drift$est, drift_B = b$drift$est, cohort_cor = cor(detrend(ca$x, ca$est), detrend(cb$x, cb$est)),
             penalty_A = pa["est"], penalty_A_se = pa["se"], penalty_B = pb["est"], penalty_B_se = pb["se"])
}))))
fwrite(cmp, paste0("output/tables/overdose_intent_compare", who_sfx, ".csv"))
print(cmp[, .(country, sex, share_accidental = round(deaths_A / deaths_B, 2), drift_A = round(100 * drift_A, 1),
              drift_B = round(100 * drift_B, 1), cohort_cor = round(cohort_cor, 2),
              pen_A = round(100 * penalty_A, 1), pen_B = round(100 * penalty_B, 1))])

# ---- contributions to the cohort hump of 16, both definitions -------------------
# same weights as 16: on cohorts 1915-1995, "troughs" = mean inside minus mean
# of the two troughs; "crossing" = mean inside of the curve detrended over
# 1915-1995
xs_core <- 1915:1995
Lc <- cbind(1, xs_core - mean(xs_core)); M <- diag(length(xs_core)) - Lc %*% solve(crossprod(Lc), t(Lc))
rule_weights <- function(rule, v1, v2) {
  inside <- as.numeric(xs_core > v1 & xs_core < v2) / sum(xs_core > v1 & xs_core < v2)
  if (rule == "troughs") inside - 0.5 * (xs_core == v1) - 0.5 * (xs_core == v2) else as.vector(M %*% inside)
}
sel <- fread(paste0("output/tables/boomer_humps", who_sfx, ".csv"))[hump == TRUE][country %in% unique(base$country)]  # ICD-10 detailed-list countries only
bm <- rbindlist(lapply(c("A", "B"), function(v) rbindlist(lapply(seq_len(nrow(sel)), function(i) {
  h <- sel[i]
  dd <- decompose_apc(fits[[v]], h$country, h$sex, cs, "cohort")$by_cause[x %in% xs_core]
  wv <- rule_weights(h$rule, h$v1, h$v2)
  out <- dd[, .(contrib = sum(wv[match(x, xs_core)] * kappa)), by = .(country, sex, cause)]
  rbind(out, out[, .(cause = "total", contrib = sum(contrib)), by = .(country, sex)])[, `:=`(rule = h$rule, definition = v)]
}))))
bm[, share := contrib / contrib[cause == "total"], by = .(rule, definition, country, sex)]
fwrite(bm, paste0("output/tables/overdose_intent_boomer", who_sfx, ".csv"))
print(dcast(bm[cause %in% c(changed, "total")], rule + country + sex + cause ~ definition, value.var = "share",
            fun.aggregate = function(v) round(100 * v, 1)))

# ---- figure: overdose cohort curvature, both definitions ------------------------
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
cc <- rbindlist(lapply(c("A", "B"), function(v) rbindlist(lapply(names(fits[[v]])[grepl("\\|overdose$", names(fits[[v]]))], function(k) {
  p <- strsplit(k, "|", fixed = TRUE)[[1]]
  apc_components(fits[[v]][[k]])$cohort_curv[, `:=`(country = p[1], sex = p[2], definition = v)]
}))))
cc <- cc[x %between% c(1920, 2000) & country != "colombia"]
cc[, country := factor(country, names(lab_ctry), lab_ctry)]
cc[, sex := factor(sex, c("m", "f"), c("Men", "Women"))]
cc[, definition := factor(definition, c("A", "B"), c("Accidental (X40-X44)", "All intents (X40-X44, X60-X64, X85, Y10-Y14)"))]
ink <- "#191919"; ink2 <- "#666666"
p <- ggplot(cc, aes(x, exp(est), colour = definition, fill = definition, linetype = definition)) +
  annotate("rect", xmin = 1949.5, xmax = 1959.5, ymin = 0, ymax = Inf, fill = "#efefef") +
  geom_hline(yintercept = 1, colour = "#c2c2c2", linewidth = 0.3) +
  geom_ribbon(aes(ymin = exp(lo), ymax = exp(hi)), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.5) +
  facet_grid(sex ~ country) + scale_y_log10() +
  scale_colour_manual(values = c("#257de0", "#f47230")) + scale_fill_manual(values = c("#257de0", "#f47230")) +
  scale_linetype_manual(values = c("solid", "22")) +
  labs(x = "Birth cohort", y = "Rate ratio, detrended (log scale)", colour = NULL, fill = NULL, linetype = NULL,
       title = "Drug overdose: cohort curvature by definition, ICD-10 years to 2019",
       subtitle = paste0("APC models on each country's ICD-10 years (1996-2003 to 2019), ", who_age_lab, ". Shaded: cohorts 1950-59. 95% intervals"),
       caption = "Colombia omitted (too few overdose deaths). WHO Mortality Database and WPP 2024.") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), legend.position = "top",
        legend.justification = "left", strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
ggsave(paste0("figures/overdose_intent_cohort", who_sfx, ".png"), p, width = 18, height = 6, dpi = 200, bg = "white")
say("overdose intent sensitivity written")

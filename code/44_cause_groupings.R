# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 44. Two ways to group the causes of H for the boomer analysis
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# H is a sum over causes, so any grouping of the contributions adds up to the
# same H; groups are made after the models, never by joining deaths
# main causes  the causes with the largest contributions, each on its own. rule: a
#              named cause (no residual such as "other external") that adds at least
#              1 point (log points x 100) in at least 2 of the populations whose 95%
#              interval is above zero in every version of 33
# mechanisms   groups by the main risk factor behind the cause (table `gr`); causes
#              without one dominant risk factor stay in two grey groups
# se of a group from the joint covariance of the cause contributions (H_cov_mech.rds of 33)
# tobacco and alcohol act on many causes, so they get two totals: narrow (causes
# due mostly to them) and wide (adds the causes they share)
# env H_WEIGHTS=symmetric (00_setup.R): the main version since 2026-12-26. tables with suffix "_sym", and the
#              former weights count as one more version in the rule. without it the figures get the suffix "_1946_64"
# run     H_WEIGHTS=symmetric WHO_CAUSES=mech Rscript code/44_cause_groupings.R    (after 43 and 33 real; 5 s)
# output  output/tables/grouping_{map,causes,mechanisms,rule,ranges,coherence}.csv (map: ICD codes of every cause and both groupings)
#         figures/boomer_main_causes.png, boomer_mechanisms.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); stopifnot(who_mech); options(width = 200)
o <- readRDS(paste0("data_inter/H_cov_mech", h_sfx, ".rds")); out <- function(n) paste0("output/tables/grouping_", n, h_sfx, ".csv"); png_of <- function(n) paste0("figures/boomer_", n, if (!h_sym) "_1946_64", ".png")
r <- rbindlist(lapply(o, function(z) data.table(country = z$country, sex = z$sex, cause = z$cause, w = z$w, est = 100 * z$est)))

# ---- mechanism of each cause ------------------------------------------------------------------
# codes: ICD-10; ICD-9, three digits; ICD-9 as in the data (WHO basic tabulation list, Bxx or Bxxx)
gr <- rbindlist(list(
  list("lung_cancer", "Lung cancer", "Tobacco", "C33-C34", "162", "B101"),
  list("copd", "COPD, asthma", "Tobacco", "J40-J47", "490-496", "B323-B325"),
  list("upper_aerodig", "Mouth, throat & oesophageal cancer", "Tobacco & alcohol", "C00-C15 C32", "140-150 161", "B08 B090 B100"),
  list("liver", "Liver cirrhosis", "Alcohol", "K70 K73-K74", "571", "B347"),
  list("alcohol", "Alcohol use disorders", "Alcohol", "F10", "303", "B215"),
  list("overdose", "Drug overdose, accidental", "Drugs", "X40-X44", "E850-E858", "B480"),
  list("drugs_mental", "Drug use, other mental disorders", "Drugs", "F04-F09 F11-F99", "291-302 304-319", "B21 except B210, B215"),
  list("suicide", "Suicide", "Suicide, violence & accidents", "X60-X84 Y87.0", "E950-E959", "B54"),
  list("homicide", "Homicide", "Suicide, violence & accidents", "X85-Y09 Y35 Y87.1 Y89.0", "E960-E978", "B55 B569"),
  list("transport", "Transport accidents", "Suicide, violence & accidents", "V01-V99", "E800-E848", "B47"),
  list("other_external", "Other external causes", "Suicide, violence & accidents", "W00-X39 X45-X59 Y10-Y34 Y36-Y86 Y87.2 Y88 Y89.1 Y89.9 Y90-Y98", "E860-E949 E980-E999", "B48-B53 B56 except B480, B569"),
  list("hiv", "HIV/AIDS", "HIV & viral hepatitis", "B20-B24", "279.5-279.6", "B184 B185"),
  list("hepatitis", "Viral hepatitis", "HIV & viral hepatitis", "B15-B19", "070", "B046"),
  list("ihd", "Ischaemic heart disease", "Heart, stroke & diabetes", "I20-I25", "410-414", "B27"),
  list("stroke", "Stroke", "Heart, stroke & diabetes", "I60-I69", "430-438", "B29"),
  list("circ_rest", "Other circulatory", "Heart, stroke & diabetes", "I00-I15 I26-I52 I70-I99", "390-405 415-429 440-459", "B25 B26 B28 B30"),
  list("diabetes", "Diabetes", "Heart, stroke & diabetes", "E10-E14", "250", "B181"),
  list("breast", "Breast cancer", "Breast & reproductive cancers", "C50, women", "174", "B113"),
  list("uterus", "Cancer of cervix, uterus", "Breast & reproductive cancers", "C53-C55", "179 180 182", "B120 B122"),
  list("ovary", "Ovarian cancer", "Breast & reproductive cancers", "C56-C57", "183", "B123"),
  list("prostate", "Prostate cancer", "Breast & reproductive cancers", "C61", "185", "B124"),
  list("stomach", "Stomach cancer", "Other cancers", "C16", "151", "B091"),
  list("colorectal", "Colorectal cancer", "Other cancers", "C18-C21", "153-154", "B093 B094"),
  list("liver_biliary", "Cancer of liver, bile ducts, other digestive", "Other cancers", "C22-C24 C26 C48", "155-156 158-159", "B095, rest of B09"),
  list("pancreas", "Pancreatic cancer", "Other cancers", "C25", "157", "B096"),
  list("bladder_kidney", "Cancer of bladder, kidney", "Other cancers", "C51-C52 C60 C63-C68", "184 187-189", "B126, rest of B12"),
  list("melanoma", "Melanoma", "Other cancers", "C43", "172", "B111"),
  list("brain", "Brain cancer", "Other cancers", "C71", "191", "B130"),
  list("lymph_leuk", "Lymphoma, leukaemia", "Other cancers", "C81-C96", "200-208", "B14"),
  list("unknown_site", "Cancer, site unknown or pleura", "Other cancers", "C30-C31 C37-C39 C45 C69-C70 C72-C80 C97", "160 163-165 190 192-199", "rest of B10, B13"),
  list("neopl_rest", "Other named cancers", "Other cancers", "C17 C40-C41 C44 C46-C47 C49 C50, men C58 C62", "152 170-171 173 175 181 186", "B092 B110 B112 B121 B125, rest of B11"),
  list("benign_uncertain", "Benign or uncertain tumours", "Other cancers", "D00-D48", "210-239", "B15-B17"),
  list("resp_rest", "Pneumonia, other respiratory", "Other causes", "J00-J39 J60-J99", "460-487 500-519", "B31 B32 except B323-B325"),
  list("infect_rest", "Other infections", "Other causes", "A00-B09 B25-B99", "001-069 071-139", "B01-B07 except B046"),
  list("other_digestive", "Other digestive", "Other causes", "K00-K67 K71-K72 K75-K93", "520-570 572-579", "B33 B34 except B347"),
  list("neurodegen", "Dementia, Parkinson, motor neurone", "Other causes", "F00-F03 G10-G14 G20-G26 G30-G32 G95", "290 330-336", "B210 B221 B222"),
  list("nervous_rest", "Other nervous system", "Other causes", "G00-G09 G35-G37 G40-G94 G96-G99", "320-326 337-359", "B22 except B221, B222"),
  list("endocrine_nutr", "Endocrine, nutritional", "Other causes", "E00-E07 E15-E90", "240-246 251-278 279.0-279.4 279.8-279.9", "B18 B19 except B181, B184, B185"),
  list("genitourinary", "Genitourinary", "Other causes", "N00-N99", "580-629", "B35-B37"),
  list("musc_skin", "Musculoskeletal, skin", "Other causes", "L00-M99", "680-739", "B42 B43"),
  list("ill_defined", "Ill-defined", "Other causes", "R00-R99", "780-799", "B46"),
  list("other_rest", "Blood, eye, ear, maternal, congenital", "Other causes", "D50-D89 H00-H95 O00-Q99", "280-289 360-389 630-676 740-779", "B20 B23 B24 B38-B41 B44 B45")))
setnames(gr, c("cause", "label", "mechanism", "icd10", "icd9", "btl")); stopifnot(setequal(gr$cause, r$cause), !anyDuplicated(gr$cause))
resid <- c("other_external", "other_digestive", "ill_defined", "circ_rest", "resp_rest", "infect_rest", "nervous_rest", "drugs_mental", "other_rest", "neopl_rest", "unknown_site", "benign_uncertain", "endocrine_nutr", "genitourinary", "musc_skin"); stopifnot(resid %in% gr$cause); gr[, residual := cause %in% resid]

# ---- main causes ----------------------------------------------------------------------------
m <- h_versions("_mech"); rob <- m[, .(all = all(est - 1.96 * se > 0)), by = .(country, sex)]; r <- rob[r, on = .(country, sex)]
rule <- r[all == TRUE, .(mean = sum(est) / rob[, sum(all)], max = max(est), n_over_1 = sum(est >= 1)), by = cause][order(-mean)]   # a cause with no deaths, or of the other sex, counts as 0
rule[, share := 100 * cumsum(mean) / sum(mean)]; rule <- gr[, .(cause, label, residual)][rule, on = "cause"][, main := !residual & n_over_1 >= 2]; fwrite(rule, out("rule")); print(rule[1:24], digits = 2)
top <- rule[main == TRUE, cause]; stopifnot(length(top) <= 8); gr[, main := fcase(cause %in% top, label, mechanism %in% c("Other cancers", "Breast & reproductive cancers"), "Other cancers", default = "Other causes")]; fwrite(gr, out("map"))

# ---- groups with their se; tobacco and alcohol, narrow and wide ----------------------------------
add <- function(z, g) { L <- sapply(unique(g[z$cause]), function(k) as.numeric(g[z$cause] == k)); data.table(country = z$country, sex = z$sex, group = colnames(L), est = 100 * as.vector(z$est %*% L), se = 100 * sqrt(pmax(0, diag(t(L) %*% z$V %*% L)))) }
by_main <- rbindlist(lapply(o, add, g = gr[, setNames(main, cause)])); by_mech <- rbindlist(lapply(o, add, g = gr[, setNames(mechanism, cause)]))
fwrite(by_main, out("causes")); fwrite(by_mech, out("mechanisms"))
rg <- list(tobacco_narrow = c("lung_cancer", "copd"), tobacco_wide = c("lung_cancer", "copd", "upper_aerodig", "bladder_kidney", "pancreas"), alcohol_narrow = c("liver", "alcohol"), alcohol_wide = c("liver", "alcohol", "upper_aerodig", "liver_biliary"),
           either = c("lung_cancer", "copd", "upper_aerodig", "liver", "alcohol"))
rr <- rbindlist(lapply(names(rg), function(n) rbindlist(lapply(o, function(z) { v <- as.numeric(z$cause %in% rg[[n]]); data.table(country = z$country, sex = z$sex, set = n, est = 100 * sum(v * z$est), se = 100 * sqrt(sum(v * (z$V %*% v))), H = 100 * sum(z$est)) })))); fwrite(rr, out("ranges"))
H <- r[, .(H = sum(est)), by = .(country, sex)]; for (b in list(by_main, by_mech)) stopifnot(max(abs(b[, .(s = sum(est)), by = .(country, sex)][H, on = .(country, sex), s - H])) < 1e-9)

# ---- figures --------------------------------------------------------------------------------
nm <- c(hungary = "Hungary", spain = "Spain", netherlands = "Netherlands", belgium = "Belgium", france = "France", italy = "Italy", usa = "United States", japan = "Japan", canada = "Canada", australia = "Australia", uk = "United Kingdom"); stopifnot(setequal(names(nm), fine_ctrys))
ink <- "#191919"; ink2 <- "#666666"   # order checked for colour-blind readers
tot <- rbindlist(lapply(o, function(z) data.table(country = z$country, sex = z$sex, H = 100 * sum(z$est), se = 100 * sqrt(sum(z$V)))))[rob, on = .(country, sex)]
draw <- function(b, pal, file) {
  lb <- function(d) d[, `:=`(ctry = factor(nm[country], rev(nm)), sx = factor(sex, c("m", "f"), c("Men", "Women")))]; g <- lb(copy(b)[, group := factor(group, names(pal))]); stopifnot(!anyNA(g$group)); t <- lb(copy(tot))
  t <- t[g[, .(up = sum(pmax(est, 0))), by = .(country, sex)], on = .(country, sex)][, `:=`(x = pmax(up, H + 1.96 * se) + .8, lab = sprintf("%+.0f%%", 100 * (exp(H / 100) - 1)))][lab %in% c("+0%", "-0%"), lab := "0%"]
  p <- ggplot(g, aes(est, ctry)) + geom_col(aes(fill = group), width = .68, colour = "white", linewidth = .2, orientation = "y", position = position_stack(reverse = TRUE)) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) +
    geom_linerange(data = t, aes(y = ctry, xmin = H - 1.96 * se, xmax = H + 1.96 * se), inherit.aes = FALSE, linewidth = .45, colour = ink) + geom_point(data = t, aes(H, ctry, shape = all), size = 1.7, stroke = .5, colour = ink, fill = "white") + scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), guide = "none") +
    geom_text(data = t, aes(x, ctry, label = lab, fontface = ifelse(all, "bold", "plain")), hjust = 0, size = 2.4, colour = ink) + facet_wrap(~sx, nrow = 1) + scale_fill_manual(values = pal) + scale_x_continuous(breaks = seq(-20, 60, 10), expand = expansion(mult = c(.03, .1))) +
    labs(x = "Contribution to H, cohorts 1946-1964 against their neighbours (log points x 100)", y = NULL, fill = NULL) + theme_minimal(base_size = 8) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = .25, colour = "#e6e6e6"), panel.spacing.x = unit(12, "pt"), strip.text = element_text(face = "bold", hjust = 0, size = 8.5, colour = ink),
          axis.text.x = element_text(colour = ink2, size = 7), axis.text.y = element_text(colour = ink, size = 7.6), axis.title.x = element_text(size = 7.2, colour = ink2), legend.position = "bottom", legend.text = element_text(size = 7.2, colour = ink), legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0)) +
    guides(fill = guide_legend(nrow = 3, byrow = TRUE))
  ggsave(file, p, width = 18, height = 11, units = "cm", dpi = 300, bg = "white"); say(file, "written")
}
# orders of colours checked for colour-blind readers; a hue keeps its meaning in both figures (tobacco orange, tobacco & alcohol purple, alcohol violet, HIV pink, heart blue)
pm <- c("Lung cancer" = "#f47230", "Mouth, throat & oesophageal cancer" = "#9c2f86", "Liver cirrhosis" = "#6a4ce2", "HIV/AIDS" = "#ee7fac", "Stroke" = "#26b5e8", "Ischaemic heart disease" = "#257de0", "Breast cancer" = "#00b894", "COPD, asthma" = "#ec4647", "Other cancers" = "#7d7d7d", "Other causes" = "#bdbdbd"); pm <- pm[names(pm) %in% gr$main]; stopifnot(setequal(names(pm), gr$main))   # breast cancer does not meet the rule with symmetric weights
pk <- c("Tobacco" = "#f47230", "Tobacco & alcohol" = "#9c2f86", "Alcohol" = "#6a4ce2", "Drugs" = "#ec4647", "Suicide, violence & accidents" = "#26b5e8", "HIV & viral hepatitis" = "#ee7fac", "Heart, stroke & diabetes" = "#257de0", "Breast & reproductive cancers" = "#00b894", "Other cancers" = "#7d7d7d", "Other causes" = "#bdbdbd"); stopifnot(setequal(names(pk), gr$mechanism))
draw(by_main, pm, png_of("main_causes")); draw(by_mech, pk, png_of("mechanisms"))
pr <- function(b, pal) { d <- dcast(b, group ~ paste0(substr(country, 1, 3), "_", sex), value.var = "est", fun.aggregate = function(z) round(z[1], 1)); a <- b[rob, on = .(country, sex)][all == TRUE, .(mean = round(sum(est) / rob[, sum(all)], 1)), by = group]; k <- c("group", H[order(-H), paste0(substr(country, 1, 3), "_", sex)]); print(merge(a, d, by = "group")[match(names(pal), group)][, c("group", "mean", k[-1]), with = FALSE]) }
say("main causes, by population (mean:", rob[, sum(all)], "populations)"); pr(by_main, pm); say("mechanisms"); pr(by_mech, pk)
say("tobacco and alcohol, narrow and wide: mean over the", rob[, sum(all)], "populations and share of H"); print(rr[rob, on = .(country, sex)][all == TRUE, .(mean = round(mean(est), 1), share_of_H = round(100 * sum(est) / sum(H)), min = round(min(est), 1), max = round(max(est), 1)), by = set])

# ---- do the causes of a mechanism move together? -------------------------------------------------
# correlation of the detrended cohort curves (1915-1995) of two causes in the same population,
# averaged over populations: pairs of the same mechanism against pairs of different ones
kp <- gr[!mechanism %in% c("Other cancers", "Other causes")]; pp <- CJ(a = kp$cause, b = kp$cause)[a < b]
cr <- rbindlist(lapply(o, function(z) { q <- suppressWarnings(cor(z$curves)); pp[a %in% z$cause & b %in% z$cause][, .(a, b, r = q[cbind(a, b)])] }))[is.finite(r)]
cr <- cr[, .(r = mean(r), pops = .N), by = .(a, b)][gr, on = .(a = cause), ma := i.mechanism][gr, on = .(b = cause), mb := i.mechanism]; fwrite(cr, out("coherence"))
say("mean correlation of cohort curves: same mechanism", cr[ma == mb, round(mean(r), 2)], "| different", cr[ma != mb, round(mean(r), 2)]); print(cr[ma == mb, .(pairs = .N, r = round(mean(r), 2), lowest = round(min(r), 2)), by = ma])
v <- cr[a == "upper_aerodig" | b == "upper_aerodig"][, .(other = ifelse(a == "upper_aerodig", b, a), r = round(r, 2))][order(-r)]; say("mouth, throat & oesophageal cancer with"); print(head(v, 5))

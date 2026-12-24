# Builds docs/refinement_report.html (self-contained): methods compared on
# real and simulated data. Numbers come from output/tables, written by
# code/18, 24-33, 35, 35b, 35d, 36-41 and 43b. H uses the finer cause list (tables
# "_fine"; Colombia 16 causes); the comparison of methods uses 16 causes. Text: docs/refinement_report_body.html, where {{expr}} is
# R code evaluated here.
# run from the project root: Rscript docs/build_refinement_report.R
source("code/00_setup.R"); source("code/refine_functions.R")
rt <- function(f) fread(paste0("output/tables/", f, ".csv"))
blue <- "#2a78d6"; ink2 <- "#666666"
runs <- rt("disadv_cohorts")[disadvantaged == TRUE]; boom <- runs[type %in% c("boom-era", "partly boom-era")]
rl <- function(d) paste0(lab_ctry[d$country], " ", ifelse(d$sex == "m", "men", "women"), ", ", d$first, "-", d$last)
lab <- setNames(rl(runs), runs$id)

# ---- real data: excess of each run by method -------------------------------------------
un <- rt("refine_uncertainty")[method == "comp"]
real <- rbind(runs[, .(id, method = "All-cause APC model", est = all_cause_model, lo = NA_real_, hi = NA_real_)],
  un[, .(id, method = "Current G", est = excess, lo = excess - 1.96 * se, hi = excess + 1.96 * se)],
  rt("refine_fixed_age_excess")[group == "total" & version == "a30_59", .(id, method = "Fixed-age G (30-59)", est = contrib, lo, hi)],
  rt("refine_joint_excess")[group == "total" & model == "add1", .(id, method = "Joint additive", est = contrib, lo, hi)],
  rt("refine_agecohort_excess")[group == "total" & band == "total", .(id, method = "Age x cohort spline", est = contrib, lo = contrib - 1.96 * se, hi = contrib + 1.96 * se)])[id %in% boom$id]
ml <- c("All-cause APC model", "Current G", "Fixed-age G (30-59)", "Joint additive", "Age x cohort spline")
real[, `:=`(row = factor(lab[id], rev(lab[boom[order(match(country, names(lab_ctry)), -match(sex, c("m", "f")), first), id]])), ml = factor(method, ml))]
real[, st := factor(fifelse(is.na(lo), "No interval computed", fifelse(lo > 0, "Interval above zero", "Interval includes zero")), c("Interval above zero", "Interval includes zero", "No interval computed"))]
p1 <- ggplot(real, aes(100 * est, row)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.4) +
  geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), colour = blue, linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(shape = st), size = 2.3, colour = blue, fill = "white", stroke = 0.8) + facet_wrap(~ml, nrow = 1) +
  scale_shape_manual(values = c(16, 21, 23), name = NULL) +
  labs(x = "Mean excess of the run (log points x 100), 95% interval", y = NULL) + ref_theme + theme(axis.text.y = element_text(colour = "#191919"))
ggsave("figures/report_real_methods.png", p1, width = 12, height = 5, dpi = 160, bg = "white")

# ---- simulated data ----------------------------------------------------------------------
sl <- c(null = "No cohort effect", shared = "All causes equally", single = "Lung cancer only", mixed = "Mixed, one offsetting", agevar = "Changes with age", ageper = "Trap: time change at\nyoung ages only")
s1 <- rt("refine_recovery")[, .(pop, scen, method, est, truth)]; s2 <- rt("refine_recovery_bands")[, .(pop, scen, method, est, truth)]; s3 <- rt("refine_agecohort_recovery")
sim <- rbind(s1, s2[, method := c(observed = "current G", fixed = "fixed-age", young = "bands 20-49", old = "bands 50-79")[method]],
  s3[band == "total" | method == "band fits", .(pop, scen, method = fcase(method == "band fits" & band == "young", "bands 20-49", method == "band fits", "bands 50-79", method == "current G", "current G", default = "age x cohort"), est, truth)])
s4 <- rt("refine_H_sim")[what == "excess" & method == "H" & pop %in% c("usa_m", "spain_m") & scen %in% names(sl), .(pop = sub("_m", "", pop), scen, method, est, truth)]; sim <- rbind(sim, s4)
sm <- c("H" = "H (main measure)", "all-cause model" = "All-cause APC model", "current G" = "Current G", "fixed-age" = "Fixed-age G (30-59)", "joint add" = "Joint additive", "joint lex" = "Joint, age x period terms", "age x cohort" = "Age x cohort spline", "bands 20-49" = "Band fit, ages 20-49", "bands 50-79" = "Band fit, ages 50-79")
S <- sim[, .(n = .N, truth = truth[1], mean = mean(est), bias = mean(est - truth), sd = sd(est), rmse = sqrt(mean((est - truth)^2))), by = .(pop, scen, method)]
S[, `:=`(m = factor(sm[method], rev(sm)), s = factor(sl[scen], sl), popl = factor(pop, c("usa", "spain"), c("US men", "Spanish men")))]
p2 <- ggplot(S, aes(100 * bias, m)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.4) +
  geom_linerange(aes(xmin = 100 * (bias - sd), xmax = 100 * (bias + sd)), colour = blue, linewidth = 0.6) + geom_point(size = 2.2, colour = blue) + facet_grid(popl ~ s) +
  labs(x = "Estimate minus truth (log points x 100): mean and +/- 1 SD over simulated data sets", y = NULL) + ref_theme + theme(axis.text.y = element_text(colour = "#191919"), panel.spacing.x = unit(10, "pt"))
ggsave("figures/report_sim_bias.png", p2, width = 13, height = 5.4, dpi = 160, bg = "white")
p3 <- ggplot(S, aes(s, m, fill = pmin(100 * rmse, 4))) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.1f", 100 * rmse), colour = 100 * rmse > 2.2), size = 3, show.legend = FALSE) + facet_wrap(~popl) +
  scale_fill_gradient(low = "#e8f1fc", high = "#17529a", limits = c(0, 4), breaks = 0:4, labels = c(0:3, "4+"), name = "Typical error (RMSE)") + scale_colour_manual(values = c("#191919", "#ffffff")) +
  scale_x_discrete(labels = function(v) vapply(gsub("\n", " ", v), function(z) paste(strwrap(z, 13), collapse = "\n"), "")) + labs(x = NULL, y = NULL) + ref_theme + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text.x = element_text(colour = "#191919"), axis.text.y = element_text(colour = "#191919"), legend.position = "bottom")
ggsave("figures/report_sim_rmse.png", p3, width = 12, height = 4.9, dpi = 160, bg = "white")

# ---- helpers used in the text --------------------------------------------------------------
n1 <- function(v) sub("^-", "&minus;", sub("^-0.0$", "0.0", sprintf("%.1f", v))); pc <- function(v) sprintf("%.0f%%", 100 * v)
R <- function(i, m) { q <- real[id == i & method == m]; if (is.na(q$lo)) n1(100 * q$est) else sprintf("%s (%s to %s)", n1(100 * q$est), n1(100 * q$lo), n1(100 * q$hi)) }
Q <- function(p, sc, meth, v = "mean") n1(100 * S[pop == p & scen == sc & method == meth][[v]])
avg <- S[scen %in% c("null", "shared", "single", "mixed", "agevar") & method %in% c("all-cause model", "current G", "fixed-age", "joint add", "joint lex"), .(r = 100 * mean(rmse)), by = method]; A <- function(m) n1(avg[method == m, r])
tab <- function(d, num = 2:ncol(d)) paste0("<div class='scroll'><table><thead><tr>", paste0("<th", ifelse(seq_along(d) %in% num, " class='n'", ""), ">", names(d), "</th>", collapse = ""), "</tr></thead><tbody>",
  paste(apply(as.matrix(d), 1, function(r) paste0("<tr>", paste0("<td", ifelse(seq_along(r) %in% num, " class='n'", ""), ">", r, "</td>", collapse = ""), "</tr>")), collapse = "\n"), "</tbody></table></div>")
img <- function(f, alt) sprintf("<div class='scroll'><img alt=\"%s\" src=\"data:image/png;base64,%s\"></div>", alt, gsub("\n", "", jsonlite::base64_enc(readBin(f, "raw", file.size(f)))))
t_real <- { w <- dcast(real, row ~ ml, value.var = "est", fun.aggregate = function(v) n1(100 * v[1])); w <- merge(w, data.table(row = lab[un$id], p = un$p_adj), by = "row"); w <- w[order(-match(row, levels(real$row)))]; w[, p := ifelse(p < .001, "&lt;0.001", sprintf("%.2f", p))]; setnames(w, c("row", "p"), c("Run", "Adjusted p (current G)")); tab(w) }
b <- rt("refine_agecohort_excess")[group == "total" & id %in% boom$id]; bf <- rt("refine_bands_excess")[group == "total" & ref == "own" & band %in% c("young", "old") & id %in% boom$id]
t_band <- { w <- dcast(bf, id ~ band, value.var = c("contrib", "inv")); w <- w[match(boom[order(match(country, names(lab_ctry)), -match(sex, c("m", "f")), first), id], id)]; tab(w[, .(Run = lab[id], `20-49: estimate` = n1(100 * contrib_young), `20-49: if constant` = n1(100 * inv_young), `50-79: estimate` = n1(100 * contrib_old), `50-79: if constant` = n1(100 * inv_old))]) }
sh <- rbind(rt("refine_fixed_age_excess")[version != "a20_79" & group != "total", .(id, group, m = c(observed = "current G", a30_59 = "fixed ages")[version], share_pos)], rt("refine_joint_excess")[model == "add1" & group != "total", .(id, group, m = "joint", share_pos)])
t_share <- { w <- sh[id %in% c("spain_m_1943_1976", "usa_m_1951_1966", "france_f_1947_1976")]; w[, k := factor(paste0(c(spain_m = "Spain m", usa_m = "US m", france_f = "France w")[sub("_19.*", "", id)], ": ", m), as.vector(outer(c("current G", "fixed ages", "joint"), c("Spain m", "US m", "France w"), function(a, b) paste0(b, ": ", a))))]
  w <- dcast(w, group ~ k, value.var = "share_pos", fun.aggregate = function(v) sprintf("%.0f", 100 * v[1])); setnames(w, "group", "Cause group (% of the excess)"); tab(w) }
det <- rt("refine_recovery_detect")[, .(any = mean(any_run), cov = mean(covered)), by = .(pop, scen, se)]; dt <- function(p, sc, s, v) pc(det[pop == p & scen == sc & se == s][[v]])
flip <- boom[all_cause_model <= 0]; w18 <- rt("refine_uncertainty"); ratio <- merge(w18[method == "comp", .(id, a = se)], w18[method == "indep", .(id, b = se)])[, a / b]
cj <- rt("refine_joint_curves"); cj <- dcast(cj, country + sex + x ~ model, value.var = "G_dt")[, .(r = cor(add1, current)), by = .(country, sex)]
vi <- rt("refine_improvement_sim")[cause == "all" & sim > 0, .(truth = truth[1], mean = mean(est), rmse = mean(rmse)), by = .(pop, scen, method)]; V <- function(p, sc, meth, v) n1(100 * vi[pop == p & scen == sc & method == meth][[v]])
vr <- dcast(rt("refine_improvement_real")[, .(y = sum(y)), by = .(country, sex, method, cohort)], country + sex + cohort ~ method, value.var = "y")[, .(r = cor(`current G`, `improvement-rate split`)), by = .(country, sex)]
t_vil <- { w <- vi[method != "all-cause model"]; w[, `:=`(pl = c(usa = "US men", spain = "Spanish men")[pop], sn = sl[scen])]; w <- dcast(w, factor(pop, c("usa", "spain")) + factor(scen, names(sl)) + pl + sn + truth ~ method, value.var = c("mean", "rmse"))
  tab(w[, .(Population = pl, `Planted effect` = sn, Truth = n1(100 * truth), `G: excess` = n1(100 * `mean_current G`), `Improvement split: excess` = n1(100 * `mean_improvement-rate split`), `G: error, all cohorts` = n1(100 * `rmse_current G`), `Improvement split: error, all cohorts` = n1(100 * `rmse_improvement-rate split`))], 3:7) }
# ---- H, the main measure (code/33) -------------------------------------------------------
# finer cause list for all countries but Colombia, which keeps 16 causes; p-values adjusted over the 24 populations
mix <- function(f) rbind(rt(paste0(f, "_fine")), rt(f)[country == "colombia"], fill = TRUE)
h16 <- rt("refine_H_main"); hm <- mix("refine_H_main"); hm[, p_holm := p.adjust(p, "holm"), by = version]; hc <- mix("refine_H_causes"); hg <- mix("refine_H_G"); hgc <- mix("refine_H_G_causes")
hsim <- rt("refine_H_sim_fine"); nsim <- hsim[what == "contrast" & method == "H", c(.N, sum(!conv))]; hsim <- hsim[conv == TRUE]; da <- rt("refine_drift_average")
pn <- function(ct, sx) sprintf("%s %s", lab_ctry[ct], ifelse(sx == "m", "men", "women")); pops <- function(d) paste(pn(d$country, d$sex), collapse = ", ")
ord <- CJ(country = names(lab_ctry)[names(lab_ctry) %in% who_index_ctrys], sex = c("m", "f"), sorted = FALSE); hm <- hm[ord, on = .(country, sex)]
vl <- c(no_step = "No ICD-10 step", w_all = "Weights: all deaths", w_30_59 = "Weights: ages 30-59", near = "Nearer neighbours", old_knots = "Original knots")
rank_h <- hm[version == "main"][order(est), pn(country, sex)]; pl <- function(p) ifelse(grepl("^Colombia", p), paste(p, "(16 causes)"), p); hm[, row := factor(pl(pn(country, sex)), pl(rank_h))]; red <- "#e34948"
p4 <- ggplot(hm[version != "main"], aes(100 * est, row)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.4) +
  geom_point(aes(shape = vl[version]), size = 1.9, colour = "#8a8a8a", stroke = 0.6) + scale_shape_manual(values = c(0, 1, 2, 5, 4), name = NULL) +
  geom_linerange(data = hm[version == "main"], aes(xmin = 100 * (est - 1.96 * se), xmax = 100 * (est + 1.96 * se)), colour = blue, linewidth = 0.8) + geom_point(data = hm[version == "main"], size = 2.8, colour = blue) +
  labs(x = "Cohorts 1946-1964 against 1925-1943 and 1967-1985 (log points x 100). Blue: main version, 95% interval. Grey: one choice changed", y = NULL) + ref_theme + theme(axis.text.y = element_text(colour = "#191919"))
ggsave("figures/report_H_main_fine.png", p4, width = 10, height = 6.6, dpi = 160, bg = "white")
# rows of Figure 7: contributions of the finer causes added up (H is additive)
fg <- c(cause_grp[c("circulatory", "diabetes", "lung_cancer", "liver", "overdose", "suicide", "homicide", "transport", "other_external", "hiv", "infectious", "respiratory")], upper_aerodig = "Cancer: mouth, throat, oesophagus", stomach = "Cancer: stomach", colorectal = "Cancer: colon, rectum",
  liver_biliary = "Cancer: liver, bile ducts, pancreas", pancreas = "Cancer: liver, bile ducts, pancreas", breast = "Cancer: breast", uterus = "Cancer: uterus, ovary, prostate", ovary = "Cancer: uterus, ovary, prostate", prostate = "Cancer: uterus, ovary, prostate",
  neurodegen = "Dementia & nervous system", nervous_rest = "Dementia & nervous system", alcohol = "Alcohol & mental disorders", drugs_mental = "Alcohol & mental disorders")
on <- "Other neoplasms"; ot <- "Other (incl. other digestive, ill-defined)"; k <- setdiff(unique(hc$cause), names(fg)); fg <- c(fg, setNames(ifelse(k %in% c("other_neoplasms", fine_map[parent == "other_neoplasms", group]), on, ot), k))
fg_order <- c("Circulatory & diabetes", "Lung cancer", unique(grep("^Cancer", fg, value = TRUE)), on, "Liver (cirrhosis)", "Alcohol & mental disorders", "Drug overdose", "Suicide", "Homicide", "Transport & other external", "HIV/AIDS", "Other infectious & respiratory", "Dementia & nervous system", ot); stopifnot(setequal(fg, fg_order))
hq2 <- hc[, .(est = sum(est)), by = .(country, sex, group = fg[cause])]; hq2 <- rbind(hq2, hq2[, .(group = "Total (H)", est = sum(est)), by = .(country, sex)])
hq2[, `:=`(col = factor(pn(country, sex), rev(rank_h)), g = factor(group, c("Total (H)", rev(fg_order))))]
p5 <- ggplot(hq2, aes(col, g, fill = pmax(pmin(100 * est, 8), -8))) + geom_tile(data = hq2[g != "Total (H)"], colour = "white", linewidth = 0.8) + geom_text(aes(label = sub("^-0.0$", "0.0", sprintf("%.1f", 100 * est)), fontface = ifelse(g == "Total (H)", "bold", "plain")), size = 2.9, colour = "#191919") +
  scale_fill_gradient2(low = blue, mid = "#efefef", high = red, limits = c(-8, 8), breaks = c(-8, -4, 0, 4, 8), labels = c("-8", "-4", "0", "4", "8"), name = "Log points x 100") + scale_x_discrete(position = "top", labels = function(v) sub(" ", "\n", v)) +
  labs(x = NULL, y = NULL) + ref_theme + theme(panel.grid = element_blank(), panel.grid.major = element_blank(), axis.text = element_text(colour = "#191919"), legend.position = "bottom")
ggsave("figures/report_H_causes_fine.png", p5, width = 15.5, height = 7.2, dpi = 160, bg = "white")
HM <- function(ct, sx, v = "main", ci = TRUE) { q <- hm[country == ct & sex == sx & version == v]; if (ci) sprintf("%s (%s to %s)", n1(100 * q$est), n1(100 * (q$est - 1.96 * q$se)), n1(100 * (q$est + 1.96 * q$se))) else n1(100 * q$est) }
HC <- function(ct, sx, k) n1(100 * hc[country == ct & sex == sx & cause == k, est]); GG <- function(ct, sx, k) n1(100 * hg[country == ct & sex == sx][[k]]); GC <- function(ct, sx, k, w) n1(100 * hgc[country == ct & sex == sx & cause == k][[w]])
hz <- hm[, .(lo = min(est / se), main = est[version == "main"], ph = p_holm[version == "main"]), by = .(country, sex)]; rob_H <- hz[lo > 1.96]; rob16 <- h16[, .(lo = min(est / se)), by = .(country, sex)][lo > 1.96]; weak_H <- hz[lo <= 1.96 & main > 0 & ph < .05]; none_H <- hz[ph >= .05]; neg_H <- hz[main < 0 & ph < .05]
hx1 <- hsim[what == "contrast"]; hb <- hx1[, .(bias = 100 * mean(est - truth), rmse = 100 * sqrt(mean((est - truth)^2))), by = .(scen, method)]; hq <- hb[method == "H"]; hs2 <- hx1[method == "H", .(cover = mean(abs(est - truth) < 1.96 * se)), by = scen]
sl2 <- c(sl[1:5], ageper = "Trap: time change at young ages only", null_icd = "No cohort effect, coding jumps", shared_icd = "All causes equally, coding jumps")
t_Hsim <- { w <- dcast(hb, scen ~ method, value.var = c("bias", "rmse"))[match(names(sl2), scen)]; f <- function(v) ifelse(is.na(v), "", n1(v)); tab(w[, .(`Planted effect` = sl2[scen], `H: bias` = f(bias_H), `H: typical error` = f(rmse_H), `No ICD-10 step: bias` = f(`bias_H without step`), `No ICD-10 step: typical error` = f(`rmse_H without step`), `Original knots: bias` = f(`bias_H, knots of 14`), `Original knots: typical error` = f(`rmse_H, knots of 14`), `H: 95% interval covers truth` = pc(hs2$cover[match(scen, hs2$scen)]))]) }
t_H <- { w <- dcast(hm, row ~ version, value.var = "est"); q <- hm[version == "main"]; q <- q[order(-est)]; w <- w[match(q$row, row)]; tab(data.table(Population = as.character(q$row), `H (main)` = mapply(HM, q$country, q$sex), `Adjusted p` = ifelse(q$p_holm < .001, "&lt;0.001", sprintf("%.3f", q$p_holm)), `H, 16 causes` = n1(100 * h16[version == "main"][q, on = .(country, sex), x.est]), `No ICD-10 step` = n1(100 * w$no_step), `Weights: all deaths` = n1(100 * w$w_all), `Weights: ages 30-59` = n1(100 * w$w_30_59), `Nearer neighbours` = n1(100 * w$near), `Original knots` = n1(100 * w$old_knots))) }
t_drift <- { w <- hg[ord, on = .(country, sex)]; tab(data.table(Population = pn(w$country, w$sex), `H (main)` = n1(100 * hm[version == "main", est]), `All-cause model` = n1(100 * w$allcause), `G: trends in period` = n1(100 * w$period), `G: half in each` = n1(100 * w$half), `G: trends in cohort` = n1(100 * w$cohort), `G: range, all-cause trend shared` = paste(n1(100 * w$dev_low), "to", n1(100 * w$dev_high)))) }
# the finer list itself (36-41): contributions in the populations with a robust penalty, what the list gains and costs, other coding breaks
flab <- c(upper_aerodig = "Mouth, throat, oesophagus, larynx", stomach = "Stomach", colorectal = "Colon, rectum", liver_biliary = "Liver, bile ducts, other digestive", pancreas = "Pancreas", breast = "Breast (women)", uterus = "Cervix, uterus", ovary = "Ovary", prostate = "Prostate", bladder_kidney = "Bladder, kidney", melanoma = "Melanoma", brain = "Brain",
  lymph_leuk = "Lymphoma, leukaemia", unknown_site = "Site unknown, pleura", benign_uncertain = "Benign, uncertain", neopl_rest = "Other named sites", alcohol = "Alcohol use disorders", drugs_mental = "Drug use and other mental disorders", neurodegen = "Dementia, Parkinson, motor neurone", nervous_rest = "Other nervous system", endocrine_nutr = "Endocrine, nutrition",
  genitourinary = "Kidney, urinary, genital", musc_skin = "Bones, joints, skin", other_rest = "Blood, congenital, maternal, other"); stopifnot(setequal(names(flab), fine_map$group))
ff <- unique(fine_map[, .(cause = group, parent)])[hc[country != "colombia"], on = .(cause), nomatch = NULL]; ro <- hz[rob_H, on = .(country, sex)][order(-main)]
t_fine <- { w <- ff[ro[, .(country, sex, o = .I)], on = .(country, sex)][, .(cause, parent, o, v = ifelse(abs(est) > 1.96 * se, paste0("<b>", n1(100 * est), "</b>"), n1(100 * est)))]; w <- dcast(w, parent + cause ~ o, value.var = "v", fill = ""); w <- w[order(parent != "other_neoplasms", match(cause, names(flab)))]
  s <- dcast(ff[ro[, .(country, sex, o = .I)], on = .(country, sex)][, .(v = n1(100 * sum(est))), by = .(parent, o)], parent ~ o, value.var = "v"); s[, cause := parent]; w <- rbind(s[parent == "other_neoplasms"], w[parent == "other_neoplasms"], s[parent == "other"], w[parent == "other"], use.names = TRUE)
  w[, `Finer cause` := fifelse(cause == parent, c(other_neoplasms = "<b>Other neoplasms, all</b>", other = "<b>Other causes, all</b>")[parent], flab[cause])]; w <- w[, c("Finer cause", as.character(seq_len(nrow(ro)))), with = FALSE]; setnames(w, c("Finer cause", pn(ro$country, ro$sex))); tab(w) }
sq <- rt("shorter_list_quick")[what == "distortion", .(d = mean(abs(est)), mx = max(abs(est))), by = list]; ss <- rt("shorter_list_sim")[, .(bias = 100 * mean(est) / mean(truth), rmse = sqrt(mean((est - truth)^2))), by = .(scen, list)]; LS <- function(s, l, v) ss[scen == s & list == l][[v]]
t_list <- { l <- c("two", "seven", "ten", "fine"); tab(data.table(`Other neoplasms and other split into` = c("2 groups (16 causes)", "7 groups", "10 groups", "24 groups (used here)"), `False effect of joining, no noise: mean (largest)` = sprintf("%s (%s)", n1(sq[match(l, list), d]), n1(sq[match(l, list), mx])),
  `Effects as estimated: share recovered` = sprintf("%.0f%%", sapply(l, LS, s = "real", v = "bias")), `Same: typical error` = sprintf("%.2f", sapply(l, LS, s = "real", v = "rmse")), `Small effect in every cause: share recovered` = sprintf("%.0f%%", sapply(l, LS, s = "shared", v = "bias")), `Same: typical error ` = sprintf("%.2f", sapply(l, LS, s = "shared", v = "rmse")))) }
br <- rt("other_breaks_fine"); BR <- function(ct, sx, k = "total", v = "est") n1(100 * br[country == ct & sex == sx & cause == k][[v]]); H16 <- function(ct, sx) n1(100 * h16[country == ct & sex == sx & version == "main", est]); lead <- hc[order(-est), .(cause = cause[1]), by = .(country, sex)][rob_H, on = .(country, sex)]
HF <- function(ct, sx, p) n1(100 * ff[country == ct & sex == sx & parent == p, sum(est)]); mv <- hm[version == "main"][h16[version == "main"], on = .(country, sex), .(country, sex, d = 100 * (x.est - i.est))][order(-d)]; jm <- rt("finer_cause_list"); JM <- function(k) sprintf("%.0f%%", jm[group == k, median_abs_jump])
HS <- function(p, sc, v = "bias") { q <- hsim[what == "contrast" & method == "H" & pop == p & scen == sc]; if (v == "bias") n1(100 * mean(q$truth - q$est)) else if (v == "truth") n1(100 * mean(q$truth)) else pc(mean(abs(q$est - q$truth) < 1.96 * q$se)) }; two_w <- ff[, .(w = sum(w)), by = .(country, sex)][, sprintf("%.0f-%.0f%%", 100 * min(w), 100 * max(w))]
# ---- every method on the comparison of H (code/35b and 35) -------------------------------
mt <- rt("methods_contrast"); mne <- mt[se > .1]; mt <- mt[!mne, on = .(country, sex, method)]; mp <- rt("methods_partition"); mg <- rt("methods_agreement")
mnm <- c(H = "H", G = "G", fixed_age = "Fixed-age G", joint = "Joint model (Camarda)", joint_ap = "Joint, age x period", age_cohort = "Age x cohort spline", coda = "CoDA", allcause = "All-cause APC model", apci = "APC-I", H_quad = "H without quadratic trend", improvement = "Improvement rates (Villegas)")
MT <- function(ct, sx, k) n1(100 * mt[country == ct & sex == sx & method == k, est]); MP <- function(ct, sx, k, m) n1(100 * mp[country == ct & sex == sx & cause == k & method == m, partition])
mh <- merge(mt[!method %in% c("H", "H_quad")], mt[method %in% c("H", "H_quad"), .(country, sex, hm = method, h = est, hse = se)], by = c("country", "sex"), allow.cartesian = TRUE)[hm == ifelse(method == "improvement", "H_quad", "H")]
t_methods <- { w <- dcast(mt, country + sex ~ method, value.var = "est")[order(-H)]; tab(cbind(data.table(Population = pn(w$country, w$sex)), setNames(w[, lapply(.SD, function(v) ifelse(is.na(v), "n.e.", n1(100 * v))), .SDcols = setdiff(names(mnm), "coda")], mnm[setdiff(names(mnm), "coda")]))) }
t_part <- { w <- dcast(mp[, .(v = 100 * mean(partition)), by = .(method, cause)], cause ~ method, value.var = "v")[order(-H)]; k <- setdiff(names(mnm), c("allcause", "apci")); tab(cbind(data.table(Cause = sub("^(.)", "\\U\\1", sub("hiv", "HIV/AIDS", gsub("_", " ", w$cause)), perl = TRUE)), setNames(w[, lapply(.SD, n1), .SDcols = k], mnm[k]))) }
t_agree <- { d <- mh[, .(gap = 100 * mean(est - h), opp = sum(est * h < 0)), by = method]; a <- mg[, .(r = median(r_partition), lo = min(r_partition), mv = 100 * mean(moved), top = sum(top_partition), n = .N), by = method]; k <- setdiff(names(mnm), c("H", "H_quad")); w <- merge(a, d, by = "method", all = TRUE)[match(k, method)]; f <- function(v, s) ifelse(is.na(v), "&ndash;", s)
  tab(data.table(Method = mnm[k], `Total: mean gap to H` = f(w$gap, n1(w$gap)), `Total: opposite sign to H` = f(w$opp, as.character(w$opp)), `Causes: correlation with H, median (lowest)` = f(w$r, sprintf("%.2f (%.2f)", w$r, w$lo)), `Causes: log points moved, mean` = f(w$mv, n1(w$mv)), `Causes: same leading cause` = f(w$top, paste(w$top, "of", w$n)))) }
rbm <- mg[paste(country, sex) %in% rob16[, paste(country, sex)]]; same <- function(m, v) rbm[method == m, paste(sum(get(v)), "of", .N)]
lung <- mp[cause == "lung_cancer" & paste(country, sex) %in% rob16[, paste(country, sex)], .(v = sum(contribution)), by = method]; lung_less <- function(m) sprintf("%.0f%%", 100 * (1 - lung[method == m, v] / lung[method == "H", v]))
# ---- scorecard on simulated data (35d) ------------------------------------------------------
scs <- rt("methods_score"); scc <- rt("methods_score_cells"); sck <- rt("methods_score_checks"); SC <- function(m, v = "overall", tr = "own") sprintf("%.0f", scs[truth == tr & method == m][[v]]); SY <- function(m) SC(m, tr = "own, yardstick of H, without mixed_trend")
CE <- function(m, p, v, s = NULL) scc[method == m & part == p & (is.null(s) | scen %in% s), mean(get(v))]; RW <- function(m) sprintf("%.0f%%", 100 * sck[check == "random weights" & first == m, share]); aln <- function(v) c("no", "one", "two", "three", "four", "five")[v + 1]
t_score <- { k <- c(scs[truth == "own" & !is.na(overall)][order(-overall), method], "coda", "coda_clr", "apci", "allcause"); k <- c(setdiff(k, "zero"), "zero"); nmk <- c(H = "H (main)", G = "G", fixed_age = "Fixed-age G", joint = "Joint (Camarda)", joint_ap = "Joint, age x period", age_cohort = "Age x cohort spline", improvement = "Improvement rates", coda = "CoDA", coda_clr = "CoDA, classical", apci = "APC-I", allcause = "All-cause APC", zero = "Always zero (reference)")
  g <- function(p, v, s = NULL) vapply(k, function(m) CE(m, p, v, s), 1); f2 <- function(v) ifelse(is.na(v), "", n1(v)); nt <- setdiff(unique(scc$scen), "mixed_trend"); ov <- scs[truth == "own"][match(k, method), overall]
  tab(data.table(Method = nmk[k], `Overall score` = ifelse(is.na(ov), "", sprintf("%.0f", ov)), `Size: typical error` = f2(g("size", "error", nt)), `Same, if cause trends are cohort trends` = f2(g("size", "error", "mixed_trend")), `No effect: mean estimate` = f2(g("false", "est")), `Causes: points misplaced` = f2(g("split", "error", nt)), `Same, if cause trends are cohort trends ` = f2(g("split", "error", "mixed_trend")))) }
# ---- five artificial causes (43b) -------------------------------------------------------------
as1 <- rt("artificial_score"); ap1 <- rt("artificial_penalty"); ac1 <- rt("artificial_curves")[step == "full"]; al1 <- rt("artificial_slopes")[step == "full"]; ax1 <- rt("artificial_extra"); AN <- readRDS("data_inter/artificial_sim.rds")$total[world > 0, uniqueN(paste(world, size, step))]
AS <- function(m, r, v = "overall") sprintf("%.0f", as1[method == m & reading == r][[v]]); AP <- function(m, r, s = "full", v = "rmse") ap1[method == m & reading == r & step %in% s, mean(get(v))]; AT <- function(m) AP(m, "period", v = "typical")
AC <- function(q) { v <- ac1[dim == q & model %in% c("separate", "joint"), range(recovered)]; if (diff(round(100 * v)) >= 1) sprintf("%.0f-%.0f%%", 100 * v[1], 100 * v[2]) else pc(mean(v)) }; AL <- function(v) sprintf("%.1f", al1[model == "separate", mean(get(v))]); AX <- function(w, m = "G") ax1[what == w & method == m, value]
ADIF <- as1[reading == "period" & method == "G", sprintf("%.1f points (95%% interval %.1f to %.1f)", H_minus, d_lo, d_hi)]
# mean |true penalty| of H in the scorecard: over populations and the seven situations with an effect (mixed_trend: deaths of mixed)
# RH: |H| of the 24 real populations (Colombia: 16 causes). TX, AX2: largest true penalty in each test
RH <- { z <- rbind(rt("refine_H_main_fine"), rt("refine_H_main")[country == "colombia"])[version == "main"]; stopifnot(nrow(z) == 24, !anyDuplicated(z[, .(country, sex)])); abs(100 * z$est) }
TX <- readRDS("data_inter/methods_sim.rds")$truth[, .(t = abs(100 * sum(H))), by = .(pop, scen)][, max(t)]; AX2 <- readRDS("data_inter/artificial_sim.rds")$truth[world > 0 & step == "full" & reading == "period", .(t = abs(100 * sum(H))), by = .(world, size)][, max(t)]
TS <- { z <- readRDS("data_inter/methods_sim.rds")$truth; z[!scen %in% c("none", "none_icd", "shock", "crisis", "mixed_trend"), .(t = abs(100 * sum(H))), by = .(pop, scen)][, mean(t)] }; nt7 <- setdiff(unique(scc[part == "size", scen]), "mixed_trend")
t_two <- tab(data.table(` ` = c("Deaths start from", "Causes", "Cohort effects", "True penalty, mean size", "True penalty, largest", "Typical error of H, with an effect", "Same, without one", "Score of H / G", "Dimensions checked"),
  `Scorecard (Figure 3)` = c("our fits of real deaths", "16, real sizes", "one bump or block, the same in the causes affected", n1(TS), n1(TX), n1(CE("H", "size", "error", nt7)), n1(CE("H", "false", "error")), paste(SY("H"), "/", SY("G")), "cohort"),
  `Five artificial causes` = c("formulas with random parameters", "5, none rare", "a different curve in every cause", n1(AT("H")), n1(AX2), n1(AP("H", "period")), n1(AP("H", "period", c("linear", "ageper"))), paste(AS("H", "period"), "/", AS("G", "period")), "age, period and cohort")), integer(0))
body <- paste(readLines("docs/refinement_report_body.html", encoding = "UTF-8"), collapse = "\n")
k <- gregexpr("\\{\\{.*?\\}\\}", body, perl = TRUE); ex <- regmatches(body, k)[[1]]
regmatches(body, k) <- list(vapply(ex, function(e) { v <- eval(parse(text = gsub("^\\{\\{|\\}\\}$", "", e))); stopifnot(length(v) == 1, !is.na(v), !grepl("NA", substr(v, 1, 40))); as.character(v) }, ""))
con <- file("docs/refinement_report.html", "wb"); writeBin(charToRaw(enc2utf8(body)), con); close(con)
say("report written:", round(file.size("docs/refinement_report.html") / 1e6, 1), "MB |", length(ex), "values filled in"); options(width = 200)
print(dcast(S, m ~ popl + scen, value.var = "rmse", fun.aggregate = function(v) round(100 * v[1], 1))); print(avg); print(flip[, .(id, all_cause_model, excess)])

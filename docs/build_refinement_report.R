# Builds docs/refinement_report.html (self-contained): methods compared on
# real and simulated data. Numbers come from output/tables, written by
# code/18 and 24-29. Text: docs/refinement_report_body.html, where {{expr}} is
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
sm <- c("all-cause model" = "All-cause APC model", "current G" = "Current G", "fixed-age" = "Fixed-age G (30-59)", "joint add" = "Joint additive", "joint lex" = "Joint, age x period terms", "age x cohort" = "Age x cohort spline", "bands 20-49" = "Band fit, ages 20-49", "bands 50-79" = "Band fit, ages 50-79")
S <- sim[, .(n = .N, truth = truth[1], mean = mean(est), bias = mean(est - truth), sd = sd(est), rmse = sqrt(mean((est - truth)^2))), by = .(pop, scen, method)]
S[, `:=`(m = factor(sm[method], rev(sm)), s = factor(sl[scen], sl), popl = factor(pop, c("usa", "spain"), c("US men", "Spanish men")))]
p2 <- ggplot(S, aes(100 * bias, m)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.4) +
  geom_linerange(aes(xmin = 100 * (bias - sd), xmax = 100 * (bias + sd)), colour = blue, linewidth = 0.6) + geom_point(size = 2.2, colour = blue) + facet_grid(popl ~ s) +
  labs(x = "Estimate minus truth (log points x 100): mean and +/- 1 SD over simulated data sets", y = NULL) + ref_theme + theme(axis.text.y = element_text(colour = "#191919"), panel.spacing.x = unit(10, "pt"))
ggsave("figures/report_sim_bias.png", p2, width = 13, height = 5.4, dpi = 160, bg = "white")
p3 <- ggplot(S, aes(s, m, fill = pmin(100 * rmse, 4))) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.1f", 100 * rmse), colour = 100 * rmse > 2.2), size = 3, show.legend = FALSE) + facet_wrap(~popl) +
  scale_fill_gradient(low = "#e8f1fc", high = "#17529a", limits = c(0, 4), breaks = 0:4, labels = c(0:3, "4+"), name = "Typical error (RMSE)") + scale_colour_manual(values = c("#191919", "#ffffff")) +
  scale_x_discrete(labels = function(v) vapply(gsub("\n", " ", v), function(z) paste(strwrap(z, 13), collapse = "\n"), "")) + labs(x = NULL, y = NULL) + ref_theme + theme(panel.grid = element_blank(), axis.text.x = element_text(colour = "#191919"), axis.text.y = element_text(colour = "#191919"), legend.position = "bottom")
ggsave("figures/report_sim_rmse.png", p3, width = 12, height = 4.9, dpi = 160, bg = "white")

# ---- helpers used in the text --------------------------------------------------------------
n1 <- function(v) sub("^-", "&minus;", sprintf("%.1f", v)); pc <- function(v) sprintf("%.0f%%", 100 * v)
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
body <- paste(readLines("docs/refinement_report_body.html", encoding = "UTF-8"), collapse = "\n")
k <- gregexpr("\\{\\{.*?\\}\\}", body, perl = TRUE); ex <- regmatches(body, k)[[1]]
regmatches(body, k) <- list(vapply(ex, function(e) { v <- eval(parse(text = gsub("^\\{\\{|\\}\\}$", "", e))); stopifnot(length(v) == 1, !is.na(v), !grepl("NA", substr(v, 1, 40))); as.character(v) }, ""))
con <- file("docs/refinement_report.html", "wb"); writeBin(charToRaw(enc2utf8(body)), con); close(con)
say("report written:", round(file.size("docs/refinement_report.html") / 1e6, 1), "MB |", length(ex), "values filled in"); options(width = 200)
print(dcast(S, m ~ popl + scen, value.var = "rmse", fun.aggregate = function(v) round(100 * v[1], 1))); print(avg); print(flip[, .(id, all_cause_model, excess)])

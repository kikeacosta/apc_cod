# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 38. H with the finer cause list against H with 16 causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# input   refine_H_{main,causes}.csv (33) and refine_H_{main,causes}_fine.csv
#         (WHO_CAUSES=fine Rscript code/33_index_main.R real 3)
# check   the 14 causes in both lists must give the same contribution. the finer
#         groups share the deaths of the old one, so their weights add up to
#         its weight, and any change in H comes from inside the two groups: the
#         log curve of a sum is not the mean of the log curves
# output  output/tables/finer_H_compare.csv  (H, old and new; the two groups, old and new)
#         output/tables/finer_H_causes.csv   (finer groups in the nine robust
#           populations: contribution, SE, without ICD-10 step, flag)
#         output/tables/finer_H_summary.csv  (share of H still in unclear groups; smoking and alcohol)
#         output/tables/finer_sim_compare.csv (recovery simulation, both lists)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); options(width = 230)
rd <- function(n, s = "") fread(paste0("output/tables/refine_H_", n, s, ".csv")); by <- c("country", "sex"); two <- names(fine_groups)
co <- rd("causes")[country %in% fine_ctrys]; cn <- rd("causes", "_fine"); mo <- rd("main")[country %in% fine_ctrys]; mn <- rd("main", "_fine")
robust <- rbind(CJ(country = c("spain", "france", "belgium"), sex = c("m", "f"), sorted = FALSE), data.table(country = c("netherlands", "italy", "usa"), sex = c("f", "f", "m"))); robust[, o := .I]
same <- merge(co[!cause %in% two], cn, by = c(by, "cause")); say("unchanged causes: largest difference in contribution", signif(100 * same[, max(abs(est.x - est.y))], 2), "| in weight", signif(same[, max(abs(w.x - w.y))], 2)); stopifnot(same[, max(abs(est.x - est.y))] < 1e-6)
fm <- unique(fine_map[, .(cause = group, parent)]); f <- fm[cn, on = "cause", nomatch = NULL]
wt <- merge(f[, .(w = sum(w)), by = c(by, "parent")], co[cause %in% two, .(country, sex, parent = cause, w0 = w)], by = c(by, "parent")); say("weights of the finer groups add up to the old one, largest difference", signif(wt[, max(abs(w - w0))], 2))
pa <- dcast(f[, .(new = 100 * sum(est)), by = c(by, "parent")], country + sex ~ parent, value.var = "new"); po <- dcast(co[cause %in% two], country + sex ~ cause, value.var = "est", fun.aggregate = function(z) 100 * z[1])
v <- function(m, s) m[version == "main", .(country, sex, H = 100 * est, se = 100 * se, p = p_holm)][, setnames(.SD, c("H", "se", "p"), paste0(c("H", "se", "p"), s))]
cp <- Reduce(function(a, b) merge(a, b, by = by), list(v(mo, "_16"), v(mn, "_fine"), setnames(po, two, paste0(two, "_16")), setnames(pa, two, paste0(two, "_fine"))))
cp[, change := H_fine - H_16]; cp <- robust[cp, on = by][order(is.na(o), o)][, robust := !is.na(o)][, o := NULL]; fwrite(cp, "output/tables/finer_H_compare.csv")
say("H (log points x 100) with 16 causes and with the finer list; the two groups, before and after"); print(cp[, lapply(.SD, function(z) if (is.numeric(z)) signif(round(z, 2), 3) else z)])
# flag: the contribution leans on the ICD-10 step (moves by more than 0.5 and more than half of itself when the step is dropped)
f[, `:=`(est = 100 * est, se = 100 * se, no_step = 100 * no_step, pct_deaths = 100 * w)][, leans_on_step := abs(est - no_step) > .5 & abs(est - no_step) > abs(est) / 2]
f <- merge(f, cp[, .(country, sex, H_fine)], by = by)[, pct_of_H := 100 * est / H_fine]; r <- robust[f, on = by, nomatch = NULL][order(o, parent, -est)]
fwrite(r[, .(country, sex, parent, cause, pct_deaths, est, se, no_step, leans_on_step, pct_of_H)], "output/tables/finer_H_causes.csv")
r[, pop := factor(paste(country, sex), unique(paste(country, sex)))]; tab <- function(d, l) dcast(d, parent + cause ~ pop, value.var = l, fun.aggregate = function(z) round(z[1], 1), fill = NA)
ord <- r[, .(m = mean(est)), by = cause][order(-m), cause]; say("contribution to H of each finer group, nine robust populations"); print(tab(r, "est")[order(parent, match(cause, ord))])
say("the same without the ICD-10 step"); print(tab(r, "no_step")[order(parent, match(cause, ord))]); say("SE"); print(tab(r, "se")[order(parent, match(cause, ord))])
say("flagged:"); print(r[leans_on_step == TRUE, .(pop, cause, est = round(est, 1), no_step = round(no_step, 1))])
all <- merge(cn[, .(country, sex, cause, est = 100 * est, se = 100 * se)], robust, by = by)[order(o, -est)]; say("five largest causes of all, finer list"); print(all[, .(top = paste(sprintf("%s %.1f", cause, est)[1:5], collapse = ", ")), by = .(o, country, sex)][, !"o"])
# how much of H is still in groups without a clear meaning, and how much goes with smoking or alcohol
unclear <- c("unknown_site", "benign_uncertain", "neopl_rest", "drugs_mental", "nervous_rest", "neurodegen", "musc_skin", "other_rest"); named <- setdiff(fm$cause, unclear)
sm <- merge(co[, .(old_two = 100 * sum(est[cause %in% two]), old_H = 100 * sum(est)), by = by], cn[, .(H = 100 * sum(est), unclear = 100 * sum(est[cause %in% unclear]), named = 100 * sum(est[cause %in% named]), lung = 100 * est[cause == "lung_cancer"],
  smoke_alc_two = 100 * sum(est[cause %in% c("upper_aerodig", "pancreas", "bladder_kidney", "liver_biliary", "alcohol")]), liver_cirrhosis = 100 * est[cause == "liver"]), by = by], by = by)[robust, on = by][order(o)][, o := NULL]
sm[, `:=`(pct_old_two = 100 * old_two / old_H, pct_unclear = 100 * unclear / H, pct_smoke_alc_all = 100 * (lung + smoke_alc_two + liver_cirrhosis) / H)]; fwrite(sm, "output/tables/finer_H_summary.csv")
say("old two groups; finer groups with and without a clear meaning; smoking and alcohol causes inside the two groups (upper aerodigestive, pancreas, bladder and kidney, liver and biliary, alcohol)"); print(sm[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)])
# recovery simulation (33 sim), both lists. data sets where a fit fails are left out: their SE is meaningless
if (file.exists("output/tables/refine_H_sim_fine.csv")) {
  si <- rbind(rd("sim")[, list := "16"], rd("sim", "_fine")[, list := "fine"])[what == "contrast" & method == "H"]; say("simulated data sets with a fit that did not converge:", si[, sum(!conv), by = list][, paste(list, V1, collapse = ", ")])
  st <- function(d) d[, .(sets = .N, truth = 100 * mean(truth), bias = 100 * mean(est - truth), rmse = 100 * sqrt(mean((est - truth)^2)), cover = 100 * mean(abs(est - truth) < 1.96 * se))]
  a <- si[conv == TRUE, st(.SD), by = .(list, pop, scen)]; fwrite(a, "output/tables/finer_sim_compare.csv"); say("all scenarios"); print(si[conv == TRUE, st(.SD), by = list][, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
  say("by population and scenario"); print(dcast(a, scen + pop ~ list, value.var = c("sets", "bias", "rmse", "cover"))[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)], nrows = 40)
}

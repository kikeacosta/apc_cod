# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 49. Penalised cohorts selected in each population, and their H by cause
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-28: populations have different cohort effects, so the cohorts to
# analyse are not fixed (1946-1964 in 33) but selected case by case, with H
# data     cohorts seen in at least `min_obs` = 4 cells (age groups); the corners of
#          the Lexis diagram are left out of the fits: 1917-1982 stay (Spain 1918,
#          Colombia 1922). models as in 46. Australian cohort 1978 has 3 cells, as 2005 is
#          missing there; it is not in a corner and stays
# HIV/AIDS (user, 2026-12-28): age x period interaction + cohort effect. the interaction
#          is limited in time, a cohort effect endures: a smooth shift of the age pattern
#          (4 x 4 terms, ridge penalty by REML) acts only before `hiv_end` = 2002, later years
#          have age, period and cohort only. trial, 8 populations: ends 1998 to 2006 agree within
#          0.2; without a cohort effect in simulated deaths it finds 0.1 at most, an interaction
#          free to act in all years up to 2.4. the model without it stays as a check:
#          hiv_apc, H_apc (contribution of HIV/AIDS, and H, at the same cohorts)
# scan     H of every group of 9 cohorts against the 9 on each side, symmetric
#          weights, 95% band simultaneous over the centres (as 46). 9: the groups reach
#          centre 1969; with 13 they stop at 1963, where some penalties peak
# errors   standard errors of the models times se_scale = 1.25 (dynamic_functions.R, 50), everywhere
# select   run = centres in a row with the band above zero. target = the 9 cohorts
#          around the highest H of the run. a population may have none, one or several
# flags    complete        the peak is not the first or last centre of the scan
#          mirror          H is at most .55 of the largest advantage within 18 centres: a
#                          lone dip gives false penalties beside it, half its size
# size     the highest of many noisy values is too high on average. search_bias: how much,
#          from 20000 draws of the scan. peak_lo, peak_hi: 95% range of the peak in the
#          draws. both within the run
# beside   strict H (pointwise se); allcause, the same contrast in one model of all deaths
#          together, same cells and design (it can read a changing mix of causes as a
#          cohort effect: 22, H_method.md); G, the same contrast of the all-cause curve implied by the
#          causes (weights change over cohorts; it depends on where the drifts go), a check only
# mechanisms of 44. Colombia has 16 causes, not grouped, and is not in the cause figure
# run      H_WEIGHTS=symmetric Rscript code/49_dynamic_cohorts.R fit [workers, 6]    (5 min; after 33, 43 and 44)
#          H_WEIGHTS=symmetric Rscript code/49_dynamic_cohorts.R tables              (1 min)
# output   data_inter/H_models_min4.rds (not in git)
#          output/tables/dynamic_{scan,selected,causes,mechanisms}.csv
#          figures/dynamic_scan.png, dynamic_mechanisms.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); source("code/index_functions.R"); source("code/dynamic_functions.R"); options(width = 200)
args <- commandArgs(TRUE); stopifnot(h_sym, Sys.getenv("WHO_CAUSES") == "", length(args) >= 1, args[1] %in% c("fit", "tables"))
mod_file <- "data_inter/H_models_min4.rds"

if (args[1] == "fit") {
  icd10 <- fread("output/tables/who_coverage.csv")[grepl("^10", list), .(y0 = min(from)), by = country]
  F <- readRDS("data_inter/fits_who_mech.rds"); inp <- list(); for (ct in setdiff(who_index_ctrys, "colombia")) for (sx in c("m", "f")) inp[[paste(ct, sx)]] <- dyn_input(F, ct, sx, icd10[country == ct, y0])
  F <- readRDS("data_inter/fits_who.rds"); for (sx in c("m", "f")) inp[[paste("colombia", sx)]] <- dyn_input(F, "colombia", sx, icd10[country == "colombia", y0]); rm(F); invisible(gc())
  t0 <- proc.time()[3]; cl <- parallel::makeCluster(if (length(args) > 1) as.integer(args[2]) else 6L); invisible(parallel::clusterEvalQ(cl, { source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "dynamic")) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL }))
  out <- parallel::clusterApplyLB(cl, inp, dyn_fit); parallel::stopCluster(cl); names(out) <- names(inp); saveRDS(out, mod_file); say("fits not converged:", sum(vapply(out, `[[`, 1L, "bad")), "|", round((proc.time()[3] - t0) / 60, 1), "min"); quit(status = 0)
}

# ---- scan, runs and selection ---------------------------------------------------------------
mods <- readRDS(mod_file); stopifnot(vapply(mods, function(m) m$bad == 0 && m$all$conv, TRUE)); mods <- lapply(mods, function(m) { m$V <- m$V * se_scale^2; m$all$V <- m$all$V * se_scale^2; m })
G_of <- function(m, g) { C <- m$UC %*% m$b; D <- m$D[as.character(m$xs), ]; sum(index_contrast(m$xs, g$lo, g$mid, g$hi) * log(rowSums(D) / rowSums(D * exp(-C)))) }
one <- function(m) {
  z0 <- dyn_scan(m); cc <- z0$cc; e <- z0$e; s <- z0$s; H <- z0$H; Z <- z0$Z; crit <- z0$crit; id <- z0$id; sc <- z0$sc; r <- z0$r; if (!nrow(r)) return(list(scan = sc))
  sel <- rbindlist(lapply(seq_len(nrow(r)), function(i) {
    j <- which(cc >= r$from[i] & cc <= r$to[i]); p <- j[which.max(H[j])]; z <- e[[p]]; sim <- H[j] + s[j] * Z[j, , drop = FALSE]; k <- max.col(t(sim), "first")
    q <- quantile(cc[j][k], c(.025, .975), type = 1); dip <- max(0, -H[abs(cc - cc[p]) <= 2 * n_grp])
    data.table(run_from = r$from[i], run_to = r$to[i], peak = cc[p], first = cc[p] - h, last = cc[p] + h, H = H[p], H_se = s[p], crit, strict = z$total[["strict"]], strict_se = z$se[2], G = G_of(m, index_groups(cc[p], n_grp)),
               search_bias = mean(sim[cbind(k, seq_along(k))] - H[j][k]), peak_lo = q[1], peak_hi = q[2], complete = !cc[p] %in% range(cc), mirror = H[p] <= .55 * dip) }))
  a <- t(vapply(sel$peak, function(c0) { g <- index_groups(c0, n_grp); as.vector(index_contrast(m$xs, g$lo, g$mid, g$hi) %*% m$UC) }, numeric(ncol(m$UC)))); sel[, `:=`(allcause = as.vector(a %*% m$all$b), allcause_se = sqrt(rowSums((a %*% m$all$V) * a)))]
  w_hiv <- vapply(e[match(sel$peak, cc)], function(z) z$w[["hiv"]], 1); sel[, `:=`(hiv = w_hiv * as.vector(a %*% m$b[, "hiv"]), hiv_apc = w_hiv * as.vector(a %*% m$hiv_apc))][, H_apc := H - hiv + hiv_apc]
  parts <- lapply(sel$peak, function(c0) { g <- index_groups(c0, n_grp); z <- index_general(m, g); a <- index_contrast(m$xs, g$lo, g$mid, g$hi) %*% m$UC; q <- ncol(a); K <- length(z$w)
    J <- matrix(0, K * q, K); for (k in seq_len(K)) J[(k - 1) * q + seq_len(q), k] <- z$w[k] * a; list(z = z, V = t(J) %*% m$V %*% J) })
  cau <- rbindlist(Map(function(p, c0) cbind(id, data.table(peak = c0, cause = colnames(m$b), w = p$z$w, H = p$z$part["H", ], H_se = p$z$part_se["H", ], strict = p$z$part["strict", ], strict_se = p$z$part_se["strict", ])), parts, sel$peak))
  mec <- if (m$country != "colombia") rbindlist(Map(function(p, c0) { g <- gr[match(colnames(m$b), cause), mechanism]; stopifnot(!anyNA(g)); A <- sapply(unique(g), function(k) as.numeric(g == k)); cbind(id, data.table(peak = c0, mechanism = colnames(A), H = as.vector(p$z$part["H", ] %*% A), H_se = sqrt(pmax(0, diag(t(A) %*% p$V %*% A))))) }, parts, sel$peak))
  list(scan = sc, sel = cbind(id, sel), cau = cau, mec = mec)
}
gr <- fread("output/tables/grouping_map_sym.csv"); o <- lapply(mods, one); f <- function(n) rbindlist(lapply(o, `[[`, n)); scan <- f("scan"); sel <- f("sel"); cau <- f("cau"); mec <- f("mec")
# the main penalty of a population: the highest complete one
sel[, main := complete & H == max(c(-Inf, H[complete])), by = .(country, sex)]
stopifnot(cau[, .(s = sum(H)), by = .(country, sex, peak)][sel, on = .(country, sex, peak), max(abs(s - H))] < 1e-10, mec[, .(s = sum(H)), by = .(country, sex, peak)][sel, on = .(country, sex, peak), nomatch = 0, max(abs(s - H))] < 1e-10)
for (n in c("scan", "sel", "cau", "mec")) fwrite(get(n), paste0("output/tables/dynamic_", c(scan = "scan", sel = "selected", cau = "causes", mec = "mechanisms")[n], ".csv"))
r1 <- function(x) round(100 * x, 1)
say("selected penalised cohorts, log points x 100"); print(sel[, .(country, sex, cohorts = paste0(first, "-", last), H = r1(H), lo = r1(H - crit * H_se), hi = r1(H + crit * H_se), bias = r1(search_bias), peak95 = paste0(peak_lo, "-", peak_hi), strict = r1(strict), strict_lo = r1(strict - 1.96 * strict_se), G = r1(G), allcause = r1(allcause), all_lo = r1(allcause - 1.96 * allcause_se), all_hi = r1(allcause + 1.96 * allcause_se), complete, mirror, main)], nrows = 200)
lb <- gr[, setNames(label, cause)]; say("HIV/AIDS with and without the interaction, where it changes H by .1 or more"); print(sel[abs(H - H_apc) >= .001, .(country, sex, peak, hiv = r1(hiv), hiv_apc = r1(hiv_apc), H = r1(H), H_apc = r1(H_apc))])
say("five causes that add most, and the largest offset"); print(cau[, { i <- order(-H); n <- function(k) paste0(fifelse(is.na(lb[cause[k]]), cause[k], lb[cause[k]]), " ", r1(H[k])); .(up = paste(n(i[1:5]), collapse = ", "), down = n(which.min(H))) }, by = .(country, sex, peak)], nrows = 200)

# ---- figures --------------------------------------------------------------------------------
nm <- c(spain = "Spain", france = "France", belgium = "Belgium", netherlands = "Netherlands", italy = "Italy", uk = "UK", usa = "USA", canada = "Canada", australia = "Australia", hungary = "Hungary", japan = "Japan", colombia = "Colombia"); ink <- "#191919"; ink2 <- "#666666"
pop <- function(k, s) factor(paste(k, s), as.vector(outer(c("m", "f"), names(nm), function(s, k) paste(k, s))), as.vector(outer(c("men", "women"), nm, function(s, k) paste0(k, ", ", s))))
th <- theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 7.6, colour = ink), axis.text = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.4), legend.text = element_text(size = 7.2, colour = ink))
g <- scan[, .(pop = pop(country, sex), centre, H = 100 * H, lo = 100 * (H - crit * H_se), hi = 100 * (H + crit * H_se), state)][, seg := rleid(state), by = pop]
b <- sel[, .(pop = pop(country, sex), first, last, peak, H = 100 * H, complete)]
p <- ggplot(g, aes(centre, H)) + geom_rect(data = b, aes(xmin = first - .5, xmax = last + .5, ymin = -Inf, ymax = Inf, alpha = complete), inherit.aes = FALSE, fill = "#d0453e") + scale_alpha_manual(values = c(`TRUE` = .2, `FALSE` = .08), guide = "none") + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#c9c9c9", alpha = .8) + geom_line(linewidth = .35, colour = ink) +
  geom_point(data = g[state != "neither"][, if (.N == 1) .SD, by = .(pop, seg)], aes(colour = state), size = 1.3, show.legend = FALSE) +
  geom_line(data = g[state != "neither"], aes(colour = state, group = seg), linewidth = 1) + scale_colour_manual(values = c(penalised = "#d0453e", advantaged = "#2a78d6"), breaks = c("penalised", "advantaged"), labels = c("Penalised", "Advantaged"), name = NULL) + geom_text(data = b, aes(pmin(pmax(peak, 1933), 1966), Inf, label = paste0(first, "\u2013", substr(last, 3, 4))), vjust = 1.4, size = 2, colour = ink) +
  facet_wrap(~pop, ncol = 6) + scale_x_continuous(breaks = c(1930, 1945, 1960)) + scale_y_continuous(expand = expansion(mult = c(.04, .16))) + labs(x = "Birth cohort at the centre of each group of 9. Shaded: selected cohorts (pale: peak at the limit of the data)", y = "H (log points x 100), against the 9 cohorts on each side") + th + theme(panel.grid.major.x = element_blank(), legend.position = "top", legend.justification = "left")
ggsave("figures/dynamic_scan.png", p, width = 19, height = 14, units = "cm", dpi = 300, bg = "white")
pk <- c("Tobacco" = "#f47230", "Tobacco & alcohol" = "#9c2f86", "Alcohol" = "#6a4ce2", "Drugs" = "#ec4647", "Suicide, violence & accidents" = "#26b5e8", "HIV & viral hepatitis" = "#ee7fac", "Heart, stroke & diabetes" = "#257de0", "Breast & reproductive cancers" = "#00b894", "Other cancers" = "#7d7d7d", "Other causes" = "#bdbdbd"); stopifnot(mec$mechanism %in% names(pk))   # colours of 44
# (the space after women keeps the rows of the sexes apart when they are sorted)
# one row per population: its highest penalty among cohorts born after 1940, complete or not
t <- sel[country != "colombia" & peak > 1940][, .SD[which.max(H)], by = .(country, sex)][, row := paste0(nm[country], " (", first, "\u2013", substr(last, 3, 4), ")", ifelse(complete, "", "*"), ifelse(sex == "f", " ", ""))][, sx := factor(sex, c("m", "f"), c("Men", "Women"))]
q <- mec[t[, .(country, sex, peak, row, sx, tot = H)], on = .(country, sex, peak)][, `:=`(mechanism = factor(mechanism, names(pk)), row = reorder(row, tot))]; t[, `:=`(row = factor(row, levels(q$row)), x = 100 * pmax(H + 1.96 * H_se, q[, .(u = sum(pmax(H, 0))), by = .(country, sex)][t, on = .(country, sex), u]))]
p <- ggplot(q, aes(100 * H, row)) + geom_col(aes(fill = mechanism), width = .68, colour = "white", linewidth = .2, orientation = "y", position = position_stack(reverse = TRUE)) + geom_vline(xintercept = 0, linewidth = .3, colour = ink2) + geom_linerange(data = t, aes(y = row, xmin = 100 * (H - 1.96 * H_se), xmax = 100 * (H + 1.96 * H_se)), inherit.aes = FALSE, linewidth = .45, colour = ink) + geom_point(data = t, aes(100 * H, row), size = 1.6, colour = ink) +
  geom_text(data = t, aes(x + .6, row, label = sprintf("%+.1f", 100 * H)), hjust = 0, size = 2.4, colour = ink) + facet_wrap(~sx, nrow = 1, scales = "free_y") + scale_fill_manual(values = pk, name = NULL) + scale_x_continuous(expand = expansion(mult = c(.03, .12))) + labs(x = "Contribution to H of the selected cohorts, against the 9 cohorts on each side (log points x 100). * Peak at the limit of the data", y = NULL) + th + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink, size = 7.4), legend.position = "bottom", legend.key.size = unit(8, "pt")) + guides(fill = guide_legend(nrow = 3, byrow = TRUE))
ggsave("figures/dynamic_mechanisms.png", p, width = 19, height = 11, units = "cm", dpi = 300, bg = "white"); say("tables and figures written")

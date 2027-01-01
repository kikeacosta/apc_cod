# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 53. Advantaged and penalised cohorts with one rule, and the stretch between them
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31: some studies look at penalised cohorts, others at golden ones. 49 scans
# all cohorts but keeps the penalised only. here both signs are kept, with the models, scan
# and band of 49, so no side is chosen in advance
# selected  run = centres in a row with the band above zero (penalised) or below it (advantaged).
#          the group is the 9 cohorts around the highest or the lowest H of the run
# stretch  two selected groups that follow each other and have opposite signs. rise: advantaged,
#          then penalised. fall: the reverse. "golden" cohorts of the literature are defined by the pace
#          of improvement: they are a fall, not a low point
# swing    H at the second group minus H at the first, for a rise (fall: the reverse, so both are
#          positive). weights: mean of the symmetric weights of the two groups, the same at both ends. lines
#          cancel, causes add up. curves upside down: same groups, same size, opposite sign
#          swing_own: each end with its own weights, H of the penalised minus H of the advantaged.
#          used in the test of false swings, as 50 did not keep the common weights
# shadow   a lone hump gives false advantages beside it, half its size, and a lone dip false
#          penalties. shadow1: |H| at most .55 of the largest opposite H within 18 centres (mirror of
#          49). shadow2: at most .55 of the sum of the largest opposite H on each side, as two humps
#          add their shadows. a lasting change of level gives a low and a high of equal size.
#          data cannot tell which group is the unusual one
# tests    false     data sets of 50, without cohort effects: advantages and stretches found there
#          split     simulated deaths with known effects by cause, as 51, for the advantaged group, the
#                    penalised group and the swing
#          empty     rival worlds of 50 without cohort effects nor noise: what each cause adds at the
#                    REAL selected cohorts when there is nothing to find
# weight   neither side comes first (user, 2026-12-31): every selected group and every stretch, rise or fall, is
#          tested and shown in the same way
# planted  effects go to the largest rise of the population; if it has none, to its largest complete advantage
# situations of split
#   fitted, leecarter, improve, inter, shares   as 51: estimated cohort curves of 49 on each background
#   dip, shared, mixed   our models without cohorts + a dip around the advantaged group (17 cohorts,
#             raised cosine): first cause of the advantage -.3 | all causes -.1 | three first causes
#             -.3 and +.2 in the largest other cause
#   turn      dip -.3 in the first cause of the advantage and hump +.3 in the first of the penalty
#   scored: groups and stretches where the true parts add up to .01 or more in absolute size. humps alone are in 51
# RULES, written before the first run (2026-12-31)
#   firm advantage  larger than the 95 % quantile of the largest false advantage (complete) of its own
#                   population in EVERY world of 50 (as 50 for penalties). the same for strict H
#   firm stretch    swing_own above the 95 % quantile of the largest rise (fall) of the scan (H of a later centre
#                   minus H of an earlier one, or the reverse; band or not) in EVERY world. harder than asking the false
#                   stretch to pass the band
#   split           as 51: misplaced at most 20 % (median), first cause right in at least 80 % (not asked
#                   in shared), 95 % intervals hold the true part in at least 90 % of causes
#   heart causes    ischaemic, stroke and other circulatory together stand out in the advantage if their part
#                   is beyond the largest one in the empty worlds, its 95 % interval included
# figures  read the tables and the bands of 59 (poperr_*), which add the uncertainty of the population. that band
#          selects nothing. a dagger marks the groups whose wider band includes zero
# run      Rscript code/53_cohort_turns.R tables                                  (1 min; after 49 and 44)
#          Rscript code/53_cohort_turns.R figures                                 (after tables and 59)
#          Rscript code/53_cohort_turns.R sim [workers] [sets] [situations] [populations]
#                                                                 (after tables and 50; resumes)
#          Rscript code/53_cohort_turns.R tests                   (1 min)
# output   output/tables/turns_{groups,stretches,causes,mechanisms,targets,same_weights}.csv
#          output/tables/turns_test_{false,rates,split,heart,empty,empty_causes}.csv
#          figures/turns_scan.png, turns_scan_west.png, turns_groups.png, turns_swing.png
#          data_inter/turns_split/ (not in git)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); fs <- c("apc", "decomp", "refine", "joint", "index", "method", "dynamic"); for (f in fs) source(paste0("code/", f, "_functions.R")); options(width = 220)
args <- commandArgs(TRUE); mode <- args[1]; stopifnot(h_sym, Sys.getenv("WHO_CAUSES") == "", mode %in% c("tables", "figures", "sim", "tests"))
mod_file <- "data_inter/H_models_min4.rds"; dir0 <- "data_inter/dynamic_null"; dir1 <- "data_inter/turns_split"; rivals <- c("leecarter", "improve", "inter", "shares"); sits <- c("fitted", rivals, "dip", "shared", "mixed", "turn")
heart <- c("ihd", "stroke", "circ_rest", "circulatory"); r1 <- function(x) round(100 * x, 1)

# ---- both signs, with the same rule ---------------------------------------------------------
# sc: scan of one population (centre, H, H_se, crit, strict), H_se already widened
turn_groups <- function(sc) {
  sc <- copy(sc)[order(centre)][, state := fcase(H - crit * H_se > 0, 1, H + crit * H_se < 0, -1, default = 0)][, run := rleid(state)]
  g <- sc[state != 0, { k <- which.max(abs(H)); .(run_from = centre[1], run_to = centre[.N], centre = centre[k], H = H[k], H_se = H_se[k], crit = crit[k], strict = strict[k]) }, by = .(run, sign = state)]
  g[, complete := !centre %in% range(sc$centre)]
  opp <- function(c0, s, side) max(0, -s * sc[(centre - c0) * side > 0 & abs(centre - c0) <= 2 * n_grp, H])
  if (nrow(g)) g[, `:=`(opp_lo = mapply(opp, centre, sign, -1), opp_hi = mapply(opp, centre, sign, 1))][, `:=`(shadow1 = abs(H) <= .55 * pmax(opp_lo, opp_hi), shadow2 = abs(H) <= .55 * (opp_lo + opp_hi))]
  g[, run := NULL][]
}
# consecutive groups of opposite sign. own: size with the weights of each end
turn_stretches <- function(g) {
  if (nrow(g) < 2) return(NULL); i <- which(diff(g$sign) != 0); if (!length(i)) return(NULL)
  data.table(type = ifelse(g$sign[i] < 0, "rise", "fall"), from = g$centre[i], to = g$centre[i + 1], low = ifelse(g$sign[i] < 0, g$centre[i], g$centre[i + 1]), high = ifelse(g$sign[i] < 0, g$centre[i + 1], g$centre[i]), swing_own = abs(g$H[i + 1] - g$H[i]), complete = g$complete[i] & g$complete[i + 1])
}
# split of one group, or of the swing between a low and a high group. V of m already widened
turn_part <- function(m, a, w) {   # a: contrast over cohorts; w: weights by cause
  A <- as.vector(a %*% m$UC); q <- length(A); K <- length(w); one <- function(k) { i <- (k - 1) * q + seq_len(q); sqrt(max(0, sum(A * (m$V[i, i] %*% A)))) }
  L <- as.vector(outer(A, as.vector(w))); list(w = as.vector(w), part = as.vector(A %*% m$b) * as.vector(w), se = as.vector(w) * vapply(seq_len(K), one, 1), total_se = sqrt(max(0, sum(L * (m$V %*% L)))), J = A)
}
con_at <- function(m, c0) { g <- index_groups(c0, n_grp); index_contrast(m$xs, g$lo, g$mid, g$hi) }
w_at <- function(m, c0) as.vector(index_group_weights(m$D, index_groups(c0, n_grp)))
split_group <- function(m, c0) turn_part(m, con_at(m, c0), w_at(m, c0))
split_swing <- function(m, low, high) turn_part(m, con_at(m, high) - con_at(m, low), (w_at(m, low) + w_at(m, high)) / 2)
widen <- function(m) { m$V <- m$V * se_scale^2; m$all$V <- m$all$V * se_scale^2; m }

if (mode == "tables") {
  mods <- lapply(readRDS(mod_file), widen); stopifnot(vapply(mods, function(m) m$bad == 0, TRUE)); gr <- fread("output/tables/grouping_map_sym.csv"); lb <- setNames(gr$label, gr$cause)
  o <- lapply(mods, function(m) {
    z <- dyn_scan(m); id <- z$id; g <- turn_groups(z$sc); st <- turn_stretches(g); j <- match(g$centre, z$cc)
    # curves upside down: the same groups, with the other sign
    m2 <- m; m2$b <- -m$b; g2 <- turn_groups(dyn_scan(m2)$sc); stopifnot(g2$centre == g$centre, g2$sign == -g$sign, abs(g2$H + g$H) < 1e-10)
    # bias of choosing the extreme of a run, and range of its place, from the draws of the scan
    bias <- t(vapply(seq_along(j), function(i) { r <- which(z$cc >= g$run_from[i] & z$cc <= g$run_to[i]); sim <- g$sign[i] * (z$H[r] + z$s[r] * z$Z[r, , drop = FALSE]); k <- max.col(t(sim), "first"); q <- quantile(z$cc[r][k], c(.025, .975), type = 1); c(g$sign[i] * mean(sim[cbind(k, seq_along(k))] - g$sign[i] * z$H[r][k]), q) }, numeric(3)))
    g[, `:=`(search_bias = bias[, 1], centre_lo = bias[, 2], centre_hi = bias[, 3], strict_se = vapply(z$e[j], function(e) e$se[[2]], 1))]
    # the same contrast in one model of all deaths together, as in 49
    A <- t(vapply(g$centre, function(c0) as.vector(con_at(m, c0) %*% m$UC), numeric(ncol(m$UC)))); g[, `:=`(allcause = as.vector(A %*% m$all$b), allcause_se = sqrt(rowSums((A %*% m$all$V) * A)))]
    full <- function(p, what, a, b) { mech <- if (m$country != "colombia") gr$mechanism[match(colnames(m$b), gr$cause)] else rep(NA_character_, ncol(m$b)); cbind(id, data.table(what, from = a, to = b, cause = colnames(m$b), mechanism = mech, w = p$w, H = p$part, H_se = p$se)) }
    P <- rbindlist(lapply(g$centre, function(c0) { p <- split_group(m, c0); stopifnot(abs(sum(p$part) - z$H[match(c0, z$cc)]) < 1e-9); full(p, ifelse(p$part |> sum() < 0, "advantaged", "penalised"), c0, c0) }))
    if (!is.null(st)) { sw <- lapply(seq_len(nrow(st)), function(i) split_swing(m, st$low[i], st$high[i])); st[, `:=`(swing = vapply(sw, function(p) sum(p$part), 1), swing_se = vapply(sw, `[[`, 1, "total_se"))]
      # lines in the causes change nothing
      set.seed(53); ln <- outer(m$xs - 1955, rnorm(ncol(m$b), 0, .05)); chk <- vapply(seq_len(nrow(st)), function(i) sum((con_at(m, st$high[i]) - con_at(m, st$low[i])) %*% ln %*% sw[[i]]$w), 1); stopifnot(abs(chk) < 1e-9)
      P <- rbind(P, rbindlist(lapply(seq_len(nrow(st)), function(i) full(sw[[i]], st$type[i], st$from[i], st$to[i])))) }
    sel <- function(what, a) which(P$what == what & P$from == a)
    # both ends of a rise with the same weights: is the difference between their causes only one of weights?
    same <- if (!is.null(st) && any(st$type == "rise")) rbindlist(lapply(which(st$type == "rise"), function(i) { w <- sw[[i]]$w; cbind(id, data.table(low = st$low[i], high = st$high[i], cause = colnames(m$b), adv = -as.vector(con_at(m, st$low[i]) %*% m$UC %*% m$b), pen = as.vector(con_at(m, st$high[i]) %*% m$UC %*% m$b), w)) }))
    # a fall and the rise after it, with one set of weights for the three groups: do their causes still differ?
    k <- if (!is.null(st)) which(st$type == "fall" & shift(st$type, -1) == "rise"); same3 <- if (length(k)) rbindlist(lapply(k, function(i) { cen <- c(st$high[i], st$low[i], st$high[i + 1]); w <- rowMeans(sapply(cen, function(c0) w_at(m, c0))); v <- function(c0) as.vector(con_at(m, c0) %*% m$UC %*% m$b) * w; cbind(id, data.table(first = cen[1], low = cen[2], last = cen[3], cause = colnames(m$b), fall = v(cen[1]) - v(cen[2]), rise = v(cen[3]) - v(cen[2]))) }))
    list(scan = z$sc, groups = cbind(id, g), stretches = if (!is.null(st)) cbind(id, st), parts = P, same = same, same3 = same3)
  })
  f <- function(n) rbindlist(lapply(o, `[[`, n)); scan <- f("scan"); G <- f("groups"); S <- f("stretches"); P <- f("parts"); same <- f("same"); same3 <- f("same3")
  # the penalised groups are those of 49
  d49 <- fread("output/tables/dynamic_selected.csv"); stopifnot(nrow(d49) == G[sign == 1, .N], G[sign == 1][d49, on = .(country, sex, centre = peak), max(abs(H - i.H), abs(shadow1 - mirror), abs(allcause - i.allcause), abs(allcause_se - i.allcause_se))] < 1e-8)
  # shadows of known shapes: lone hump, lone dip, two humps, lasting change of level
  xs <- 1917:1982; cen <- 1930:1969; shape <- function(C) { H <- vapply(cen, function(c0) { g <- index_groups(c0, n_grp); sum(index_contrast(xs, g$lo, g$mid, g$hi) * C) }, 1); c(low = min(H), high = max(H), ratio = -min(H) / max(H)) }
  hump <- function(c0, h) ifelse(abs(xs - c0) < h, (1 + cos(pi * (xs - c0) / h)) / 2, 0)
  say("shadows of known shapes"); print(round(rbind(hump = shape(hump(1950, 9)), dip = shape(-hump(1950, 9)), two_humps = shape(hump(1941, 9) + hump(1959, 9)), new_level = shape(as.numeric(xs >= 1950)), new_level_slow = shape(pmin(pmax((xs - 1945) / 10, 0), 1))), 2))
  S[, main := type == "rise" & swing == max(c(-Inf, swing[type == "rise"])), by = .(country, sex)]
  tg <- unique(G[, .(country, sex)]); tg <- S[main == TRUE, .(country, sex, low, high)][tg, on = .(country, sex)]; for (i in which(is.na(tg$low))) tg[i, low := G[country == tg$country[i] & sex == tg$sex[i] & sign == -1 & complete][which.min(H), centre]]
  mec <- P[!is.na(mechanism), .(H = sum(H)), by = .(country, sex, what, from, to, mechanism)]
  fwrite(G, "output/tables/turns_groups.csv"); fwrite(S, "output/tables/turns_stretches.csv"); fwrite(P, "output/tables/turns_causes.csv"); fwrite(mec, "output/tables/turns_mechanisms.csv"); fwrite(tg, "output/tables/turns_targets.csv")
  say("advantaged groups"); print(G[sign == -1, .(country, sex, centre, H = r1(H), lo = r1(H - crit * H_se), hi = r1(H + crit * H_se), strict = r1(strict), strict_hi = r1(strict + 1.96 * strict_se), bias = r1(search_bias), centre95 = paste0(centre_lo, "-", centre_hi), complete, shadow1, shadow2)], nrows = 100)
  say("groups"); print(G[, .(n = .N, populations = uniqueN(paste(country, sex)), complete = sum(complete), shadow1 = sum(shadow1), shadow2 = sum(shadow2)), by = sign])
  say("stretches"); print(S[, .(country, sex, type, from, to, swing = r1(swing), lo = r1(swing - 1.96 * swing_se), hi = r1(swing + 1.96 * swing_se), own = r1(swing_own), complete, main)], nrows = 100)
  top <- function(h, c, n = 4) { i <- order(-h)[1:n]; paste(ifelse(is.na(lb[c[i]]), c[i], lb[c[i]]), r1(h[i]), collapse = ", ") }
  mainp <- rbind(P[tg[, .(country, sex, from = low)], on = .(country, sex, from), nomatch = NULL][what == "advantaged"], P[tg[!is.na(high), .(country, sex, from = high)], on = .(country, sex, from), nomatch = NULL][what == "penalised"])
  say("first causes of every group and stretch"); print(P[, .(causes = top(if (what == "advantaged") -H else H, cause)), by = .(country, sex, what, from, to)][order(what)], nrows = 200)
  say("heart causes: part of H, and is one of them first? early: groups centred before 1940, stretches that start there"); print(P[, { h <- if (what == "advantaged") -H else H; .(total = sum(h), heart = sum(h[cause %in% heart]), first = cause[which.max(h)] %in% heart) }, by = .(country, sex, what, from)][, .(n = .N, first = sum(first), median_share = median(heart / total)), by = .(what, early = from < 1940, colombia = country == "colombia")][order(colombia, what, early)])
  say("the same weights at both ends of the main rise"); print(same[tg[!is.na(high)], on = .(country, sex, low, high)][, .(heart_adv = r1(sum((adv * w)[cause %in% heart])), total_adv = r1(sum(adv * w)), heart_pen = r1(sum((pen * w)[cause %in% heart])), total_pen = r1(sum(pen * w)), first_adv = cause[which.max(adv * w)], first_pen = cause[which.max(pen * w)]), by = .(country, sex)], nrows = 100)

  fwrite(same3, "output/tables/turns_same_weights.csv"); say("falls and the rises after them, one set of weights: share of the heart causes"); print(same3[country != "colombia", .(fall = sum(fall[cause %in% heart]) / sum(fall), rise = sum(rise[cause %in% heart]) / sum(rise)), by = .(country, sex)], digits = 2); print(same3[country != "colombia", .(n = uniqueN(paste(country, sex)), fall = sum(fall[cause %in% heart]) / sum(fall), rise = sum(rise[cause %in% heart]) / sum(rise))], digits = 2)

  say("tables written"); quit("no")
}

# ---- figures ---------------------------------------------------------------------------------
if (mode == "figures") {
  rd <- function(n) fread(paste0("output/tables/", n, ".csv")); G <- rd("turns_groups"); S <- rd("turns_stretches"); P <- rd("turns_causes"); tg <- rd("turns_targets"); scan <- rd("dynamic_scan")
  scan <- rd("poperr_scan")[set != "latam", .(country, sex, centre, H2 = H, wide = crit_pop * se_pop)][scan, on = .(country, sex, centre)]; stopifnot(!anyNA(scan$wide), scan[, max(abs(H - H2))] < 1e-8)
  G <- rd("poperr_groups")[set != "latam", .(country, sex, centre, mark = ifelse(lo * hi > 0, "", "\u2020"))][G, on = .(country, sex, centre)]; S <- rd("poperr_stretches")[set != "latam", .(country, sex, type, from, to, se_same)][S, on = .(country, sex, type, from, to)]; stopifnot(!anyNA(G$mark), !anyNA(S$se_same))
  mainp <- rbind(P[tg[, .(country, sex, from = low)], on = .(country, sex, from), nomatch = NULL][what == "advantaged"], P[tg[!is.na(high), .(country, sex, from = high)], on = .(country, sex, from), nomatch = NULL][what == "penalised"])
  nm <- c(spain = "Spain", france = "France", belgium = "Belgium", netherlands = "Netherlands", italy = "Italy", uk = "UK", usa = "USA", canada = "Canada", australia = "Australia", hungary = "Hungary", japan = "Japan", colombia = "Colombia"); ink <- "#191919"; ink2 <- "#666666"; red <- "#d0453e"; blue <- "#2a78d6"
  pop <- function(k, s) factor(paste(k, s), as.vector(outer(c("m", "f"), names(nm), function(s, k) paste(k, s))), as.vector(outer(c("men", "women"), nm, function(s, k) paste0(k, ", ", s))))
  th <- theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 7.6, colour = ink), axis.text = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.4), legend.text = element_text(size = 7.2, colour = ink))
  q <- scan[, .(pop = pop(country, sex), centre, H = 100 * H, lo = 100 * (H - crit * H_se), hi = 100 * (H + crit * H_se), lo2 = 100 * (H - wide), hi2 = 100 * (H + wide))]
  b <- G[, .(pop = pop(country, sex), centre, H = 100 * H, side = ifelse(sign < 0, "Advantaged", "Penalised"), complete, mark)]
  u <- S[, .(pop = pop(country, sex), from, to)]; ln <- q[, .(pop, x = centre, H)][u, on = .(pop, x >= from, x <= to), .(pop, id = paste(i.from, i.to), centre = x.x, H = x.H)]; ln[, type := S[, .(pop = pop(country, sex), id = paste(from, to), type)][ln, on = .(pop, id), type]]
  p <- ggplot(q, aes(centre, H)) + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_ribbon(aes(ymin = lo2, ymax = hi2), fill = "#e9e9e9") + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#c6c6c6") + geom_line(linewidth = .3, colour = ink) + geom_line(data = ln, aes(linetype = type, group = id), linewidth = .75, colour = ink) +
    geom_point(data = b, aes(colour = side, shape = complete), size = 1.7, stroke = .7, fill = "white") + geom_text(data = b, aes(label = paste0(centre, mark), vjust = ifelse(side == "Penalised", -1.1, 2)), size = 2, colour = ink) +
    scale_colour_manual(values = c(Advantaged = blue, Penalised = red), name = NULL) + scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), labels = c(`TRUE` = "Inside the data", `FALSE` = "At the limit of the data"), breaks = c(TRUE, FALSE), name = NULL) + scale_linetype_manual(values = c(rise = "solid", fall = "22"), labels = c(rise = "Rise", fall = "Fall"), breaks = c("rise", "fall"), name = NULL) +
    facet_wrap(~pop, ncol = 6) + scale_x_continuous(breaks = c(1930, 1945, 1960), expand = expansion(mult = .09)) + scale_y_continuous(expand = expansion(mult = c(.12, .14))) + coord_cartesian(clip = "off") + labs(x = "Birth cohort at the centre of each group of 9", y = "H (log points x 100), against the 9 cohorts on each side") + th + theme(panel.grid.major.x = element_blank(), legend.position = "top", legend.justification = "left", legend.box.spacing = unit(2, "pt"))
  ggsave("figures/turns_scan.png", p, width = 19, height = 14, units = "cm", dpi = 300, bg = "white")      # 12 countries, as in the H document until 2026-12-31
  no_co <- function(d) droplevels(d[!grepl("^Colombia", pop)]); p$data <- no_co(q); for (i in seq_along(p$layers)) if ("pop" %in% names(p$layers[[i]]$data)) p$layers[[i]]$data <- no_co(as.data.table(p$layers[[i]]$data))
  ggsave("figures/turns_scan_west.png", p, width = 19, height = 14, units = "cm", dpi = 300, bg = "white")      # report and H document: without Colombia, which is in the Latin American cluster (62)
  pk <- c("Tobacco" = "#f47230", "Tobacco & alcohol" = "#9c2f86", "Alcohol" = "#6a4ce2", "Drugs" = "#ec4647", "Suicide, violence & accidents" = "#26b5e8", "HIV & viral hepatitis" = "#ee7fac", "Heart, stroke & diabetes" = "#257de0", "Breast & reproductive cancers" = "#00b894", "Other cancers" = "#7d7d7d", "Other causes" = "#bdbdbd")   # colours of 44
  sxf <- function(s) factor(s, c("m", "f"), c("Men", "Women")); k <- mainp[country != "colombia"]; tot <- S[main == TRUE & country != "colombia", .(country, sex, swing)]; sd <- c(advantaged = "Advantaged cohorts", penalised = "Penalised cohorts")
  lv <- k[what == "advantaged", .(H = sum(H)), by = .(country, sex)][order(-H)][, paste(country, sex)]
  bar <- function(d, t) list(geom_col(data = d, aes(100 * H, row, fill = factor(mechanism, names(pk))), width = .7, colour = "white", linewidth = .2, orientation = "y", position = position_stack(reverse = TRUE)), geom_vline(xintercept = 0, linewidth = .3, colour = ink2), geom_point(data = t, aes(100 * H, row), size = 1.4, colour = ink), scale_fill_manual(values = pk, limits = names(pk), name = NULL), th, theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = ink, size = 7.2), legend.position = "bottom", legend.key.size = unit(8, "pt")), guides(fill = guide_legend(nrow = 3, byrow = TRUE)))
  rows <- function(d) d[, `:=`(row = factor(paste(country, sex), lv), side = factor(sd[what], sd), sx = sxf(sex))]
  d <- rows(k[what != "rise", .(H = sum(H)), by = .(country, sex, what, mechanism, from)]); t <- rows(d[, .(H = sum(H)), by = .(country, sex, what, from)])
  tx <- G[, .(country, sex, from = centre, mark)][d[, .(x = if (what == "advantaged") sum(pmin(H, 0)) else sum(pmax(H, 0))), by = .(country, sex, what, row, side, sx, from)], on = .(country, sex, from)][t[, .(country, sex, what, H)], on = .(country, sex, what)]
  p <- ggplot() + bar(d, t) + geom_text(data = tx, aes(100 * x + ifelse(what == "advantaged", -.25, .25), row, hjust = ifelse(what == "advantaged", 1, 0), label = sprintf("%+.1f (%d)%s", 100 * H, from, mark)), size = 2.1, colour = ink) + facet_grid(sx ~ side, scales = "free", space = "free") + theme(panel.spacing.x = unit(18, "pt")) + scale_y_discrete(labels = function(v) nm[sub(" .*", "", v)]) + scale_x_continuous(breaks = seq(-10, 20, 5), expand = expansion(add = c(4, 4))) + labs(x = "Contribution to H, against the 9 cohorts on each side (log points x 100). In brackets: central cohort of the group", y = NULL)
  ggsave("figures/turns_groups.png", p, width = 19, height = 15, units = "cm", dpi = 300, bg = "white")
  # every stretch, rises and falls alike
  k <- P[country != "colombia" & what %in% c("rise", "fall")]; ty <- c(fall = "Falls: from penalised to advantaged", rise = "Rises: from advantaged to penalised"); fc <- function(w, s) factor(paste0(ty[w], ", ", tolower(sxf(s))), as.vector(outer(ty, c("men", "women"), paste, sep = ", ")))
  d <- k[, .(H = sum(H)), by = .(country, sex, what, mechanism, from, to)][, `:=`(row = reorder(paste(country, sex, from, to), H, sum), sx = fc(what, sex))]; t <- S[country != "colombia", .(H = swing, se = swing_se, se2 = se_same, row = factor(paste(country, sex, from, to), levels(d$row)), sx = fc(type, sex))]; up <- d[, .(u = sum(pmax(H, 0))), by = row]; t[, x := pmax(H + 1.96 * se2, up$u[match(t$row, up$row)])]
  p <- ggplot() + bar(d, t) + geom_linerange(data = t, aes(y = row, xmin = 100 * (H - 1.96 * se2), xmax = 100 * (H + 1.96 * se2)), linewidth = .3, colour = ink) + geom_linerange(data = t, aes(y = row, xmin = 100 * (H - 1.96 * se), xmax = 100 * (H + 1.96 * se)), linewidth = .9, colour = ink) + geom_text(data = t, aes(100 * x + .4, row, label = sprintf("%.1f", 100 * H)), hjust = 0, size = 2.3, colour = ink) + facet_wrap(~sx, scales = "free_y", ncol = 2) + scale_y_discrete(labels = function(v) { z <- tstrsplit(v, " "); lim <- S[!(complete), paste(country, sex, from, to)]; sprintf("%s (%s to %s)%s", nm[z[[1]]], z[[3]], z[[4]], ifelse(v %in% lim, "*", "")) }) + scale_x_continuous(expand = expansion(mult = c(.03, .12))) + labs(x = "Difference in H between the two groups, same weights at both ends (log points x 100)\nIn brackets: central cohorts. * One end at the limit of the data", y = NULL)
  ggsave("figures/turns_swing.png", p, width = 19, height = 17, units = "cm", dpi = 300, bg = "white"); say("figures written"); quit("no")
}

# ---- simulated deaths with known effects, and the empty worlds ---------------------------------
tg <- fread("output/tables/turns_targets.csv"); setorder(tg, country, sex); est <- fread("output/tables/turns_causes.csv"); items <- unique(est[, .(country, sex, what, from, to)])
one_set <- function(ct, sx, sit, i) {
  part <- file.path(dir1, paste0(paste(ct, sx, sit, i, sep = "_"), ".rds")); if (file.exists(part)) return(NULL); t0 <- proc.time()[3]
  p <- readRDS(file.path(dir0, paste0("back_", ct, "_", sx, ".rds"))); z <- p$z; cs <- colnames(z$Y); co <- z$d$year - z$d$age; k <- tg[country == ct & sex == sx]; C <- CC[[paste(ct, sx)]]; stopifnot(colnames(C) == cs, rownames(C) == z$grid)
  ord <- function(side, c0, s) { x <- est[country == ct & sex == sx & what == side & from == c0][order(-s * H), cause]; stopifnot(length(x) == length(cs)); x }; lo1 <- ord("advantaged", k$low, -1); hi1 <- if (!is.na(k$high)) ord("penalised", k$high, 1); bump <- function(c0) ifelse(abs(z$grid - c0) < 9, (1 + cos(pi * (z$grid - c0) / 9)) / 2, 0)
  empty <- startsWith(sit, "empty_"); planted <- sit %in% c("dip", "shared", "mixed", "turn"); if (empty | planted) C[] <- 0
  if (sit %in% c("dip", "turn")) C[, lo1[1]] <- -.3 * bump(k$low); if (sit == "turn") C[, hi1[1]] <- C[, hi1[1]] + .3 * bump(k$high); if (sit == "shared") C[] <- -.1 * bump(k$low)
  if (sit == "mixed") { C[, lo1[1:3]] <- -.3 * bump(k$low); C[, setdiff(names(sort(-colSums(z$Y))), lo1[1:3])[1]] <- .2 * bump(k$low) }
  world <- if (planted) "additive" else sub("empty_", "", sit); B <- p$B[[world]]; if (sit != "fitted") B <- B * exp(C[match(co, z$grid), ])
  if (empty) Y <- B else { set.seed(53000 + 1000 * match(sit, sits) + 20 * which(tg$country == ct & tg$sex == sx) + 7919 * i); E <- draw_errors(p$W, z$d$year, z$d$age, 1)[, , 1]; Y <- pmax(round(B + sqrt(B) * E), 0) }
  colnames(Y) <- cs; z$Y <- Y[, colSums(Y) > 0]; sf <- file.path(dir0, paste0("sol_", ct, "_", sx, "_", world, ".rds")); if (file.exists(sf)) { q <- readRDS(sf); if (identical(q$cs, colnames(z$Y))) z$sol <- q$sol }
  id <- data.table(country = ct, sex = sx, sit = sit, sim = i); setTimeLimit(elapsed = 400, transient = TRUE); m <- tryCatch(dyn_fit(z), error = function(e) conditionMessage(e)); setTimeLimit(); if (is.character(m)) { saveRDS(list(id = cbind(id, ok = FALSE, note = m)), part); return(NULL) }
  m <- widen(m); D <- rowsum(B, co); mt <- list(xs = z$grid, D = D); fill <- function(x) { x <- x[match(cs, colnames(m$b))]; x[is.na(x)] <- 0; x }
  cmp <- function(what, from, to, where) { grp <- what %in% c("advantaged", "penalised"); low <- if (what == "rise") from else to; high <- if (what == "rise") to else from; a <- if (grp) con_at(mt, from) else con_at(mt, high) - con_at(mt, low); w <- if (grp) w_at(mt, from) else (w_at(mt, low) + w_at(mt, high)) / 2
    e <- if (grp) split_group(m, from) else split_swing(m, low, high); cbind(id, data.table(where, what, from, to, cause = cs, true = as.vector(a %*% C) * w, est = fill(e$part), se = fill(e$se), total_se = e$total_se)) }
  all_of <- function(x, where) if (nrow(x)) rbindlist(Map(cmp, x$what, x$from, x$to, where)) else NULL
  r <- all_of(items[country == ct & sex == sx], "true"); s <- turn_groups(dyn_scan(m)$sc); st <- turn_stretches(s)
  if (!empty) r <- rbind(r, all_of(rbind(s[, .(what = ifelse(sign < 0, "advantaged", "penalised"), from = centre, to = centre)], if (!is.null(st)) st[, .(what = type, from, to)]), "selected"))
  saveRDS(list(id = cbind(id, ok = TRUE, bad = m$bad, low = nrow(s[sign == -1]) > 0, high = nrow(s[sign == 1]) > 0, rise = !is.null(st) && any(st$type == "rise"), fall = !is.null(st) && any(st$type == "fall"), secs = proc.time()[3] - t0), parts = r), part); NULL
}
if (mode == "sim") {
  dir.create(dir1, FALSE); nw <- if (length(args) > 1) as.integer(args[2]) else 5L; n <- if (length(args) > 2) as.integer(args[3]) else 5L; ws <- if (length(args) > 3 && args[4] != "all") strsplit(args[4], ",")[[1]] else c(paste0("empty_", rivals), sits); only <- if (length(args) > 4) strsplit(args[5], ",")[[1]] else tg[, paste(country, sex)]
  jobs <- CJ(i = seq_len(n), sit = ws, k = seq_len(nrow(tg)), sorted = FALSE)[, `:=`(country = tg$country[k], sex = tg$sex[k], high = tg$high[k])][paste(country, sex) %in% only]; jobs <- jobs[!(startsWith(sit, "empty_") & i > 1) & !(sit == "turn" & is.na(high))]; jobs <- jobs[!file.exists(file.path(dir1, paste0(paste(country, sex, sit, i, sep = "_"), ".rds")))]; t0 <- Sys.time(); say("data sets to run:", nrow(jobs))
  if (nrow(jobs)) { CC <- lapply(readRDS(mod_file), function(m) { C <- m$UC %*% m$b; dimnames(C) <- list(m$xs, colnames(m$b)); C }); invisible(gc())
    cl <- parallel::makeCluster(nw); parallel::clusterExport(cl, c("fs", "dir0", "dir1", "sits", "tg", "est", "items", "CC", "one_set", "turn_groups", "turn_stretches", "turn_part", "con_at", "w_at", "split_group", "split_swing", "widen")); invisible(parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); for (f in fs) source(paste0("code/", f, "_functions.R")); data.table::setDTthreads(1); NULL }))
    parallel::clusterMap(cl, function(...) one_set(...), jobs$country, jobs$sex, jobs$sit, jobs$i, .scheduling = "dynamic"); parallel::stopCluster(cl) }
  say("done, minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)); quit("no")
}

# ---- tests: false advantages and rises (data sets of 50) -----------------------------------------
G <- fread("output/tables/turns_groups.csv"); S <- fread("output/tables/turns_stretches.csv"); key <- c("country", "sex", "world", "sim")
L <- lapply(list.files(dir0, "^set_", full.names = TRUE), readRDS); scan <- rbindlist(lapply(L, `[[`, "scan")); rm(L); scan <- scan[world != "fitted" & sim > 0][, H_se := se_scale * H_se]
sets <- scan[, { g <- turn_groups(.SD); s <- turn_stretches(g); a <- g[sign == -1 & complete]; p <- g[sign == 1 & complete]; o <- order(centre); x <- H[o]; z <- strict[o]
  .(adv = max(0, -a$H), adv_strict = max(0, -a$strict[which.min(a$H)]), pen = max(0, p$H), n_rise = sum(s$type == "rise"), rise = max(0, s$swing_own[s$type == "rise"]), fall = max(0, s$swing_own[s$type == "fall"]), any_rise = max(x - cummin(x)), any_fall = max(cummax(x) - x)) }, by = key]
rates <- sets[, .(sets = .N, advantage = mean(adv > 0), penalty = mean(pen > 0), rise = mean(rise > 0), fall = mean(fall > 0), adv_q95 = r1(quantile(adv, .95)), pen_q95 = r1(quantile(pen, .95)), rise_q95 = r1(quantile(rise, .95)), any_rise_q95 = r1(quantile(any_rise, .95)), any_fall_q95 = r1(quantile(any_fall, .95))), by = world]; say("false groups and stretches, complete groups, by world"); print(rates, digits = 2)
q <- sets[, lapply(.SD, quantile, .95), by = .(country, sex, world), .SDcols = c("adv", "adv_strict", "any_rise", "any_fall")][, .(false_adv = max(adv), false_adv_strict = max(adv_strict), false_rise = max(any_rise), false_fall = max(any_fall), worst = world[which.max(adv)]), by = .(country, sex)]
mx <- sets[, .(max_adv = max(adv), max_rise = max(any_rise), max_fall = max(any_fall)), by = .(country, sex)]
# every selected advantage, rise and fall
fa <- rbind(G[sign == -1 & complete == TRUE][q, on = .(country, sex), nomatch = NULL][, .(country, sex, what = "advantage", from = centre, to = centre, size = -H, false95 = false_adv, firm = -H > false_adv, firm_strict = -strict > false_adv_strict)],
            S[q, on = .(country, sex), nomatch = NULL][, .(country, sex, what = type, from, to, size = swing_own, false95 = ifelse(type == "rise", false_rise, false_fall), firm = swing_own > ifelse(type == "rise", false_rise, false_fall), firm_strict = NA)])[mx, on = .(country, sex)]
fa[, false_max := fcase(what == "advantage", max_adv, what == "rise", max_rise, default = max_fall)][, c("max_adv", "max_rise", "max_fall") := NULL]
say("real sizes against false ones"); print(fa[order(what, country), lapply(.SD, function(v) if (is.double(v)) r1(v) else v)], nrows = 200); print(fa[, .(n = .N, firm = sum(firm), firm_strict = sum(firm_strict), above_every_false = sum(size > false_max)), by = what])
fwrite(fa, "output/tables/turns_test_false.csv"); fwrite(rates, "output/tables/turns_test_rates.csv")

# ---- tests: split into causes, as 51 -----------------------------------------------------------
L <- lapply(list.files(dir1, full.names = TRUE), readRDS); id <- rbindlist(lapply(L, `[[`, "id"), fill = TRUE); P <- rbindlist(lapply(L, `[[`, "parts")); say("data sets:", nrow(id), "| stopped:", id[ok == FALSE, .N], "| not converged:", id[bad > 0, .N]); print(id[, .(sets = .N, low_found = mean(low, na.rm = TRUE), high_found = mean(high, na.rm = TRUE), rise_found = mean(rise, na.rm = TRUE), fall_found = mean(fall, na.rm = TRUE)), by = sit])
E <- P[startsWith(sit, "empty_")]; P <- P[!startsWith(sit, "empty_")]; P[, dir := fifelse(what == "advantaged", -1, 1)]
sc <- P[, .(true_total = sum(true), est_total = sum(est), size = if (sit %in% c("shared", "mixed", "dip", "turn")) sum(abs(true)) else abs(sum(true)), wrong = sum(abs(est - true)) / 2, first = cause[which.max(dir * true)] == cause[which.max(dir * est)], cover = mean(abs(est - true) <= 1.96 * se), total_ok = abs(sum(est - true)) <= 1.96 * total_se[1]), by = .(country, sex, sit, sim, where, what, from, to)][size >= .01][, misplaced := wrong / size]
sm <- sc[, .(sets = .N, misplaced = median(misplaced), first_right = mean(first), cover = mean(cover), total_cover = mean(total_ok), true_total = 100 * mean(true_total), est_total = 100 * mean(est_total)), by = .(where, what, sit)][, reliable := misplaced <= .2 & (first_right >= .8 | sit == "shared") & cover >= .9][order(-(where == "true"), what, match(sit, sits))]; say("split into causes"); print(sm, digits = 2, nrows = 100)
print(sm[, .(situations = .N, reliable = sum(reliable)), by = .(where, what)]); fwrite(sm, "output/tables/turns_test_split.csv")
# added after the first look at these results, so not one of the rules: does the split put a heart cause first when it is not, or miss it when it is?
hf <- P[where == "true" & country != "colombia" & sit %in% c("fitted", rivals), .(true_first = cause[which.max(dir * true)] %in% heart, est_first = cause[which.max(dir * est)] %in% heart, th = sum(true[cause %in% heart]), eh = sum(est[cause %in% heart]), t = sum(true), e = sum(est)), by = .(country, sex, sit, sim, what, from, to)]
hf <- hf[, .(n = .N, true_first = mean(true_first), est_first = mean(est_first), false_heart = mean(est_first[!true_first]), missed = mean(!est_first[true_first]), true_share = sum(th) / sum(t), est_share = sum(eh) / sum(e)), by = what]; say("heart causes first, true against estimated"); print(hf, digits = 2); fwrite(hf, "output/tables/turns_test_heart.csv")

# ---- tests: what each cause adds at the real cohorts when there is nothing to find --------------
real <- est
hp <- real[cause %in% heart, .(heart = sum(H), heart_se = sum(H_se)), by = .(country, sex, what, from, to)]   # se: the sum, as if the causes moved together (never too small)
tt <- real[, .(total = sum(H)), by = .(country, sex, what, from, to)]; em <- E[, .(e_heart = sum(est[cause %in% heart]), e_total = sum(est)), by = .(country, sex, sit, what, from, to)]
h <- merge(merge(hp, tt, by = c("country", "sex", "what", "from", "to")), em[, { s <- if (what == "advantaged") -1 else 1; .(empty_heart = s * max(s * e_heart), empty_total = s * max(s * e_total), worst = sub("empty_", "", sit[which.max(s * e_heart)])) }, by = .(country, sex, what, from, to)], by = c("country", "sex", "what", "from", "to"))
h[, s := fifelse(what == "advantaged", -1, 1)][, `:=`(beyond = s * heart > pmax(0, s * empty_heart), stands_out = s * heart - 1.96 * heart_se > pmax(0, s * empty_heart), left = s * (heart - s * pmax(0, s * empty_heart)))][, s := NULL]
say("heart causes at the real cohorts, against the worst empty world"); print(h[order(what, country), lapply(.SD, function(v) if (is.double(v)) r1(v) else v)], nrows = 100); print(h[, .(n = .N, beyond = sum(beyond), stands_out = sum(stands_out)), by = what])
# first cause once the largest empty part of each cause is taken away
ec <- E[, { s <- if (what == "advantaged") -1 else 1; .(empty = max(0, s * est)) }, by = .(country, sex, what, from, to, cause)]; rc <- ec[real, on = .(country, sex, what, from, to, cause)][, net := (if (what[1] == "advantaged") -1 else 1) * H - empty, by = what]; say("first cause net of the empty worlds"); print(rc[, .(first = cause[which.max(net)], net = r1(max(net)), raw_first = cause[which.max(net + empty)]), by = .(country, sex, what, from, to)][order(what, country)], nrows = 200)
fwrite(h, "output/tables/turns_test_empty.csv"); fwrite(rc[, .(country, sex, what, from, to, cause, H, H_se, empty, net)], "output/tables/turns_test_empty_causes.csv"); say("tables written")

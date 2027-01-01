# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 80. Deaths of despair (Case and Deaton 2015, 2017) inside H
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# user, 2026-12-31: how much of the post-war penalties comes from the three causes
# causes   accidental overdose X40-X44, suicide X60-X84 and Y87.0, liver cirrhosis K70, K73, K74.
#          Case and Deaton also count alcohol poisoning and undetermined intent (X45, Y10-Y15):
#          those are in other groups here. wide: with alcohol and drug use and other mental
#          disorders (F10, F11-F19 and the rest of the group), a check only
# groups   the penalised post-war groups of 49 (peak > 1940), same models, weights and se_scale
# share    of the total H; weight: share of the three causes in the weights of H
# peaks    group of 9 cohorts, centre after 1940, where the cohort bend of each cause is highest.
#          se of single causes at the peak, without allowance for the search
# run      H_WEIGHTS=symmetric Rscript code/80_despair_causes.R     (10 s; after 49)
# output   output/tables/despair_causes.csv, despair_peaks.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/refine_functions.R"); source("code/index_functions.R"); source("code/dynamic_functions.R"); options(width = 200)
stopifnot(h_sym, Sys.getenv("WHO_CAUSES") == "")
mods <- lapply(readRDS("data_inter/H_models_min4.rds"), function(m) { m$V <- m$V * se_scale^2; m })
sel <- fread("output/tables/dynamic_selected.csv")[peak > 1940]; ref <- fread("output/tables/dynamic_causes.csv")
three <- c("overdose", "suicide", "liver"); wide <- c(three, "alcohol", "drugs_mental")

con <- function(m, c0) { g <- index_groups(c0, n_grp); list(g = g, a = as.vector(index_contrast(m$xs, g$lo, g$mid, g$hi) %*% m$UC)) }
part <- function(m, c0, set) {
  k <- con(m, c0); w <- index_general(m, k$g)$w * (colnames(m$b) %in% set); L <- as.vector(outer(k$a, w))
  c(H = sum(L * as.vector(m$b)), se = sqrt(sum(L * as.vector(m$V %*% L))), w = sum(w))
}
out <- rbindlist(lapply(seq_len(nrow(sel)), function(i) {
  s <- sel[i]; m <- mods[[paste(s$country, s$sex)]]; p <- part(m, s$peak, three); one <- vapply(three, function(k) part(m, s$peak, k)[["H"]], 1)
  data.table(country = s$country, sex = s$sex, peak = s$peak, first = s$first, last = s$last, complete = s$complete, total = s$H, three = p[["H"]], three_se = p[["se"]], share = p[["H"]] / s$H, weight = p[["w"]], overdose = one[[1]], suicide = one[[2]], liver = one[[3]], wide = part(m, s$peak, wide)[["H"]])
}))
stopifnot(ref[cause %in% three, .(s = sum(H)), by = .(country, sex, peak)][out, on = .(country, sex, peak), max(abs(s - three))] < 1e-8, out[, max(abs(overdose + suicide + liver - three))] < 1e-10)

# ---- where the bend of each cause is highest ------------------------------------------------
pks <- rbindlist(lapply(mods[out[, paste(country, sex)]], function(m) {
  cc <- seq(max(1941, min(m$xs) + n_grp + h), max(m$xs) - n_grp - h); A <- t(sapply(cc, function(c0) con(m, c0)$a)); q <- ncol(A)
  rbindlist(lapply(intersect(three, colnames(m$b)), function(k) { j <- match(k, colnames(m$b)); v <- as.vector(A %*% m$b[, j]); i <- which.max(v); ix <- (j - 1) * q + seq_len(q)
    data.table(country = m$country, sex = m$sex, cause = k, centre = cc[i], last = i == length(cc), excess = v[i], excess_se = sqrt(sum(A[i, ] * (m$V[ix, ix] %*% A[i, ])))) }))
}))
fwrite(out[order(-three)], "output/tables/despair_causes.csv"); fwrite(pks, "output/tables/despair_peaks.csv")
r1 <- function(x) round(100 * x, 1)
print(out[order(-three), .(country, sex, cohorts = paste0(first, "-", last), complete, total = r1(total), three = r1(three), lo = r1(three - 1.96 * three_se), hi = r1(three + 1.96 * three_se), share = round(100 * share), weight = r1(weight), overdose = r1(overdose), suicide = r1(suicide), liver = r1(liver), wide = r1(wide))], nrows = 30)
say("share of the three causes, all | men | women:", out[, r1(sum(three) / sum(total))], out[sex == "m", r1(sum(three) / sum(total))], out[sex == "f", r1(sum(three) / sum(total))])
print(dcast(pks[, .(country, sex, cause, v = sprintf("%d%s %+.0f%%%s", centre, ifelse(last, "+", ""), 100 * excess, ifelse(excess > 1.96 * excess_se, "", " ns")))], country + sex ~ cause, value.var = "v"), nrows = 30)

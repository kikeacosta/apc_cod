# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 20. Life-expectancy cost of the disadvantaged cohorts (19), split by cause
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# counterfactual  as 19, but cause by cause: within the disadvantaged runs of
#                 18 each cause's rate loses its own detrended cohort
#                 curvature (cause model k, detrended over 1915-1995 like
#                 the all-cause curve):
#                   m*_k(a, t) = m_k(a, t) * exp(-C_k,dt(t - a)), t - a in run
#                 m_k = observed cause-specific rate; m* = sum_k m*_k. A cause
#                 whose curvature is below its trend in the run gets a
#                 negative share (it offsets the excess), as in 18.
#                 5-year age group = mean over the 5 cohorts it spans (19)
# split           e(0-85) gain decomposed by age (Arriaga), each age group's
#                 part shared out by cause in proportion to its rate change
#                 m_k - m*_k: the cause parts add up exactly to the
#                 cause-model cost
# check           the cause-model cost is set against the all-cause cost of
#                 19 (ratio); the two differ where the cause models do not
#                 reproduce the all-cause excess (flag "consistent" of 18).
#                 cost_k_scaled = cost_k * all-cause cost / cause-model cost,
#                 shown only as a reading aid
# uncertainty     95 % intervals from 200 joint draws of the cause models'
#                 cohort coefficients (independent across causes)
# run             Rscript code/20_disadv_le_cost_cause.R [2024]
# output          output/tables/disadv_le_cost_cause<sfx>.csv (country x sex
#                 x year x cause), disadv_le_cost_cause_grp<sfx>.csv (cause
#                 groups, with intervals), disadv_le_cost_cause_run<sfx>.csv
#                 (each run alone, point estimates);
#                 figures/disadv_le_cost_cause<sfx>.png,
#                 disadv_le_cost_cause_2019.png (2024: _last_to2024)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R")
set.seed(1946)
args <- commandArgs(TRUE); end <- if (length(args) && args[1] != "2019") as.integer(args[1]) else 2019L
fit_sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_age_sfx)
sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_sfx, who_tgt_sfx)
fits <- readRDS(paste0("data_inter/fits_who", fit_sfx, ".rds"))
runs <- fread(paste0("output/tables/disadv_cohorts", sfx, ".csv"))[disadvantaged == TRUE]
cost_all <- fread(paste0("output/tables/disadv_le_cost", sfx, ".csv"))
cs <- setdiff(who_causes, "covid"); ctrys <- who_ctrys; xs_core <- 1915:1995; ndraw <- 200
ctrys <- who_core_ctrys(fits, ctrys, xs_core)
Lc <- cbind(1, xs_core - mean(xs_core)); M <- diag(length(xs_core)) - Lc %*% solve(crossprod(Lc), t(Lc))
n_x <- who_nx; ng <- who_ng; ng1 <- ng + 1L

# abridged life table over the age window (as 19): l (ng+1 x Y), L (ng x Y)
lt <- function(m, sx) {
  a <- who_ax(m, sx)
  q <- pmin(n_x * m / (1 + (n_x - a) * m), 1)
  l <- apply(1 - q, 2, function(p) cumprod(c(1, p)))
  L <- n_x * l[-1, , drop = FALSE] + a * (l[-ng1, , drop = FALSE] - l[-1, , drop = FALSE])
  list(l = l, L = L, e = colSums(L))
}
# Arriaga: age contributions to e2 - e1 (ng x Y), temporary e over the
# window so T at its upper age = 0
arriaga <- function(t1, t2) {
  T2 <- apply(t2$L, 2, function(v) rev(cumsum(rev(v))))
  T2n <- rbind(T2[-1, , drop = FALSE], 0)
  l1 <- t1$l; l2 <- t2$l
  direct <- l1[-ng1, ] * (t2$L / l2[-ng1, ] - t1$L / l1[-ng1, ])
  indirect <- T2n * (l1[-ng1, ] / l2[-ng1, ] - l1[-1, ] / l2[-1, ])
  direct + indirect
}
# cost by cause (Y x K): obs m_k (18 x Y x K), shift s_k (18 x Y x K)
split_cost <- function(mk, sk, sx) {
  m1 <- apply(mk, c(1, 2), sum); dmk <- mk * (1 - exp(-sk)); m2 <- m1 - apply(dmk, c(1, 2), sum)
  t1 <- lt(m1, sx); t2 <- lt(m2, sx)
  dx <- arriaga(t1, t2); dm <- m1 - m2
  w <- ifelse(abs(dm) > 1e-15, dx / dm, 0)
  out <- apply(dmk, 3, function(d) colSums(w * d))         # Y x K
  attr(out, "total") <- t2$e - t1$e; out
}

res <- list(); grp_res <- list(); run_res <- list()
for (ctry in ctrys) for (sx in c("m", "f")) {
  rk <- runs[country == ctry & sex == sx]
  if (!nrow(rk)) next
  d0 <- fits[[paste(ctry, sx, "all", sep = "|")]]$data[order(year, age)]
  yrs <- sort(unique(d0$year)); Y <- length(yrs)
  x_mat <- matrix(d0$year - d0$age, ng, Y)
  mk <- array(NA_real_, c(ng, Y, length(cs))); Cest <- matrix(NA_real_, length(xs_core), length(cs))
  Csim <- array(NA_real_, c(length(xs_core), length(cs), ndraw))
  for (j in seq_along(cs)) {
    f <- fits[[paste(ctry, sx, cs[j], sep = "|")]]
    d <- f$data[order(year, age)]
    stopifnot(identical(d$year, d0$year), identical(d$age, d0$age))
    mk[, , j] <- d$deaths / d$pop
    ic <- which(f$block == "C"); A <- M %*% f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
    V <- f$vcov[ic, ic]; e <- eigen((V + t(V)) / 2, symmetric = TRUE)
    R <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(ic))
    Cest[, j] <- A %*% f$coef[ic]
    Csim[, j, ] <- A %*% (f$coef[ic] + R %*% matrix(rnorm(length(ic) * ndraw), length(ic)))
  }
  # all-cause rates rebuilt from causes vs the all-cause model's data (USA
  # men differ by up to 0.02 % in a few cells)
  stopifnot(max(abs(apply(mk, c(1, 2), sum) - matrix(d0$deaths / d0$pop, ng, Y)) / matrix(d0$deaths / d0$pop, ng, Y)) < 1e-3)
  # weights: share of each age-group cell that lies in the runs, per offset
  shift <- function(sel, Cm) {                     # Cm: cohorts x K
    s <- array(0, c(ng, Y, ncol(Cm)))
    for (o in -2:2) {
      xo <- x_mat + o
      inrun <- Reduce(`|`, lapply(seq_len(nrow(sel)), function(i) xo >= sel$first[i] & xo <= sel$last[i]))
      idx <- match(xo[inrun], xs_core)
      for (j in seq_len(ncol(Cm))) { sj <- s[, , j]; sj[inrun] <- sj[inrun] + Cm[idx, j] / 5; s[, , j] <- sj }
    }
    s
  }
  est <- split_cost(mk, shift(rk, Cest), sx)
  sims <- lapply(seq_len(ndraw), function(dd) split_cost(mk, shift(rk, Csim[, , dd]), sx))
  dt <- data.table(country = ctry, sex = sx, year = rep(yrs, length(cs)), cause = rep(cs, each = Y), cost = as.vector(est))
  res[[paste(ctry, sx)]] <- dt
  # cause groups and the total, with intervals
  G <- sapply(cause_grp_order, function(g) as.numeric(cause_grp[cs] == g))  # K x G
  g_est <- cbind(est %*% G, total = attr(est, "total"))
  g_sim <- simplify2array(lapply(sims, function(s) cbind(s %*% G, total = attr(s, "total"))))   # Y x (G+1) x draws
  grp_res[[paste(ctry, sx)]] <- data.table(country = ctry, sex = sx, year = rep(yrs, ncol(g_est)),
                                           group = rep(colnames(g_est), each = Y), cost = as.vector(g_est),
                                           lo = as.vector(apply(g_sim, c(1, 2), quantile, 0.025)),
                                           hi = as.vector(apply(g_sim, c(1, 2), quantile, 0.975)))
  for (i in seq_len(nrow(rk))) {
    e1 <- split_cost(mk, shift(rk[i], Cest), sx)
    run_res[[rk$id[i]]] <- data.table(id = rk$id[i], country = ctry, sex = sx, first = rk$first[i], last = rk$last[i], type = rk$type[i],
                                      year = rep(yrs, length(cs)), cause = rep(cs, each = Y), cost = as.vector(e1))
  }
  say(ctry, sx, "done")
}
res <- rbindlist(res); grp <- rbindlist(grp_res); run_res <- rbindlist(run_res)
tot <- grp[group == "total", .(country, sex, year, cause_model = cost)][cost_all[, .(country, sex, year, all_cause = cost)], on = .(country, sex, year)]
tot[, ratio := cause_model / all_cause]
res <- tot[res, on = .(country, sex, year)][, cost_scaled := cost / ratio]
grp <- tot[grp, on = .(country, sex, year)][, cost_scaled := cost / ratio]
cons <- runs[, .(consistent = all(consistent)), by = .(country, sex)]
grp <- cons[grp, on = .(country, sex)]
fwrite(res, paste0("output/tables/disadv_le_cost_cause", sfx, ".csv"))
fwrite(grp, paste0("output/tables/disadv_le_cost_cause_grp", sfx, ".csv"))
fwrite(run_res, paste0("output/tables/disadv_le_cost_cause_run", sfx, ".csv"))

# ---- summaries --------------------------------------------------------------------
ylast <- grp[, .(year = max(year)), by = .(country, sex)]
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
say("cause-model vs all-cause cost (ratio), selected years")
print(dcast(tot[year %in% c(1985, 2000, 2019) | year == max(year)][, yr := fifelse(year > 2019, "last", as.character(year))],
            country + sex ~ yr, value.var = "ratio", fun.aggregate = function(v) round(v[1], 2)), nrows = 50)
for (yy in c(1985, 2000, 2019)) {
  say("cost by cause group (years x 100) in", yy, "; total = cause-model, all = all-cause model")
  w <- dcast(grp[year == yy], country + sex + all_cause ~ group, value.var = "cost", fun.aggregate = function(v) round(100 * v[1], 1))
  setnames(w, c("country", "sex", "all", sub("Other \\(incl.*", "Other", sub(" & .*| \\(.*", "", names(w)[-(1:3)]))))
  w[, all := round(100 * all, 1)]
  print(w, nrows = 50, width = 250)
}

# ---- figures --------------------------------------------------------------------
ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), legend.position = "bottom",
        legend.justification = "left", strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
src <- if (end == 2019L) paste0("WHO Mortality Database and WPP 2024; APC models 1979-2019 (Spain 1980-, Colombia 1984-), ", who_age_lab, ".") else
  paste0("SENSITIVITY with the crisis years: APC models from 1979 to 2022-2024, COVID-19 in respiratory. WHO Mortality Database, WPP 2024; ", who_age_lab, ".")
gg <- grp[group != "total"][, `:=`(group = factor(group, cause_grp_order), ctryl = factor(lab_ctry[country], lab_ctry),
                                   sexl = factor(sex, c("m", "f"), c("Men", "Women")))]
ln <- unique(grp[group == "total", .(country, sex, year, cause_model, all_cause, consistent)])
ln <- melt(ln, id.vars = c("country", "sex", "year", "consistent"), variable.name = "line", value.name = "v")
ln[, `:=`(ctryl = factor(lab_ctry[country], lab_ctry), sexl = factor(sex, c("m", "f"), c("Men", "Women")),
          line = factor(line, c("cause_model", "all_cause"), c("Sum of causes (cause models)", "All-cause model (19)")))]
flag <- unique(ln[consistent == FALSE, .(ctryl, sexl)])
pa <- ggplot(gg, aes(year, cost)) +
  geom_col(aes(fill = group), width = 1, position = position_stack(reverse = TRUE)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_line(data = ln, aes(year, v, linetype = line), colour = ink, linewidth = 0.45) +
  geom_text(data = flag, aes(x = -Inf, y = Inf, label = "*"), hjust = -0.5, vjust = 1.2, size = 5, colour = "#ec4647", inherit.aes = FALSE) +
  facet_grid(sexl ~ ctryl) +
  scale_fill_manual(values = cause_grp_pal, name = NULL, drop = FALSE) +
  scale_linetype_manual(values = c("Sum of causes (cause models)" = "solid", "All-cause model (19)" = "22"), name = NULL) +
  scale_x_continuous(breaks = c(1980, 2000, 2020)) +
  labs(x = "Year", y = gsub("0-85", who_e_rng, "Years of life expectancy 0-85 lost (negative: cause offsets the excess)", fixed = TRUE),
       title = "Life-expectancy cost of the disadvantaged cohorts, by cause",
       subtitle = gsub("0-85", who_e_rng, "Each cause's rate in the disadvantaged runs moved to its own cohort trend; e(0-85) gain split by age (Arriaga) and by cause within age", fixed = TRUE),
       caption = paste(src, if (who_target == "causes") "* at least one run of this country and sex is not shown by the all-cause APC model fitted on its own (check of 18)." else "* at least one run of this country and sex fails the consistency check of 18 (cause models do not reproduce the all-cause excess).")) +
  th + guides(fill = guide_legend(nrow = 3), linetype = guide_legend(nrow = 2))
ggsave(sprintf("figures/disadv_le_cost_cause%s.png", sfx), pa, width = 17, height = 7.5, dpi = 200, bg = "white")

# last year: cause shares of the cost, one bar per country x sex
b <- grp[group != "total"][ylast, on = .(country, sex, year)]
b[, group := factor(group, cause_grp_order)]
b[, row := factor(paste(lab_ctry[country], fifelse(sex == "m", "men", "women"), fifelse(consistent, "", "*")))]
lv <- unique(b[order(match(country, names(lab_ctry)), -match(sex, c("m", "f")))]$row); b[, row := factor(row, rev(lv))]
tl <- unique(b[, .(row, cause_model, all_cause)])
pb <- ggplot(b, aes(cost, row, fill = group)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_point(data = tl, aes(all_cause, row), inherit.aes = FALSE, shape = 124, size = 5, colour = ink) +
  scale_fill_manual(values = cause_grp_pal, name = NULL, drop = FALSE) +
  labs(x = gsub("0-85", who_e_rng, "Years of life expectancy 0-85 lost", fixed = TRUE), y = NULL,
       title = sprintf("Life-expectancy cost of the disadvantaged cohorts by cause, %s", if (end == 2019L) "2019" else "last year (2022-2024)"),
       subtitle = "Bars: cause parts (cause models), negative = offsetting causes. Tick: cost from the all-cause model (19)",
       caption = paste(src, "* fails the consistency check of 18.")) +
  th + guides(fill = guide_legend(nrow = 4)) + theme(panel.grid.major.y = element_blank())
ggsave(sprintf("figures/disadv_le_cost_cause_%s%s.png", if (end == 2019L) "2019" else "last", sfx), pb, width = 10, height = 7, dpi = 200, bg = "white")
say("life-expectancy cost by cause written")

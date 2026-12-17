# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 19. Life-expectancy cost of the disadvantaged cohorts of 18, year by year
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# counterfactual  for every disadvantaged run of 18 (p < 0.05, "above"
#                 definition) the cohort curvature above the 1915-1995
#                 log-linear cohort trend is removed, on the curve 18 used
#                 (who_target of 00_setup): G_dt, implied by the cause
#                 models (main), or C_dt, the all-cause model's own
#                 (WHO_TARGET=allcause, outputs "_allc"):
#                   m*(a, t) = m(a, t) * exp(-G_dt(t - a))   for t - a in run
#                 m = observed all-cause rate (deaths / pop), so the
#                 observed life table is kept and only the run cohorts move.
#                 cohort index t - a with a the coded age of 14 (0, 2, 7,
#                 ..., 82), as in the model; a 5-year group spans cohorts
#                 t - a - 2 ... t - a + 2, so its shift is the mean over
#                 those 5 (cohorts outside the run count 0): otherwise whole
#                 groups jump in or out of a run, a 5-year sawtooth
# measure         temporary life expectancy between 0 and 85, e(0-85)
#                 (ages 85+ are not modelled); cost(t) = e*(t) - e(t), years
#                 of life within 0-85 lost in period t because the run
#                 cohorts carry mortality above the cohort trend
# by run          each run also removed on its own (costs nearly add up)
# uncertainty     95 % intervals from 1000 draws of the cohort coefficients
#                 of the cause models ("causes") or of the all-cause model
#                 ("allcause"); run bounds held fixed, as in 18
# life table      abridged, 0, 1-4, 5-9, ..., 80-84; a0 and 4a1 from
#                 Coale-Demeny West, 2.5 elsewhere
# caveats         runs touching 1915 are cut at 1915: earlier cohorts are
#                 not removed, so the early-period costs of the pre-boom
#                 runs are lower bounds; the trend is the reference, so the
#                 cost is relative to a trend fitted on the same cohorts
# run             Rscript code/19_disadv_le_cost.R [2024]
# output          output/tables/disadv_le_cost<sfx>.csv (total, by year),
#                 disadv_le_cost_by_run<sfx>.csv;
#                 figures/disadv_le_cost<sfx>.png, disadv_le_cost_runs<sfx>.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R"); source("code/decomp_functions.R")
set.seed(1946)
args <- commandArgs(TRUE); end <- if (length(args) && args[1] != "2019") as.integer(args[1]) else 2019L
fit_sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_age_sfx)
sfx <- paste0(if (end == 2019L) "" else paste0("_to", end), who_sfx, who_tgt_sfx)
cs <- setdiff(who_causes, "covid")
fits <- readRDS(paste0("data_inter/fits_who", fit_sfx, ".rds"))
runs <- fread(paste0("output/tables/disadv_cohorts", sfx, ".csv"))[disadvantaged == TRUE]
ctrys <- who_ctrys; xs_core <- 1915:1995; ndraw <- 1000
ctrys <- who_core_ctrys(fits, ctrys, xs_core)
Lc <- cbind(1, xs_core - mean(xs_core)); M <- diag(length(xs_core)) - Lc %*% solve(crossprod(Lc), t(Lc))

# temporary life expectancy over the age window (00_setup: who_age_lim),
# from rates at the coded ages of 14; l = 1 at the window's lower age
n_x <- who_nx; ng <- who_ng
e085 <- function(m, sx) {        # m: matrix ages x columns (years or draws)
  a <- who_ax(m, sx)
  q <- pmin(n_x * m / (1 + (n_x - a) * m), 1)
  l <- apply(1 - q, 2, function(p) cumprod(c(1, p)))
  d <- l[-nrow(l), , drop = FALSE] - l[-1, , drop = FALSE]
  colSums(n_x * l[-1, , drop = FALSE] + a * d)
}

res <- list(); by_run <- list()
for (ctry in ctrys) for (sx in c("m", "f")) {
  rk <- runs[country == ctry & sex == sx]
  if (!nrow(rk)) next
  f <- fits[[paste(ctry, sx, "all", sep = "|")]]
  ic <- which(f$block == "C"); Bc <- f$bases$C[match(xs_core, f$spec$cohort_grid), , drop = FALSE]
  A <- M %*% Bc
  V <- f$vcov[ic, ic]; e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  R <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(ic))
  if (who_target == "causes") {
    su <- cohort_G_draws(fits, ctry, sx, cs, xs_core, ndraw)
    C_est <- as.vector(M %*% su$G_est); C_sim <- M %*% su$G_sims                         # cohorts x draws
  } else {
    C_est <- as.vector(A %*% f$coef[ic])
    C_sim <- A %*% (f$coef[ic] + R %*% matrix(rnorm(length(ic) * ndraw), length(ic)))   # cohorts x draws
  }
  d <- f$data[order(year, age)]; d[, x := year - age]
  stopifnot(d[, .N, by = year][, all(N == ng)])
  yrs <- sort(unique(d$year))
  m_obs <- matrix(d$deaths / d$pop, ng, length(yrs))
  x_mat <- matrix(d$x, ng, length(yrs))
  e_obs <- e085(m_obs, sx)
  # shift (log points) removed in each cell for a set of runs, est or draw j
  shift <- function(sel, Cv) {
    s <- matrix(0, ng, length(yrs))
    for (o in -2:2) {                      # the 5 single cohorts a 5-year age group spans
      xo <- x_mat + o
      inrun <- Reduce(`|`, lapply(seq_len(nrow(sel)), function(i) xo >= sel$first[i] & xo <= sel$last[i]))
      s[inrun] <- s[inrun] + Cv[match(xo[inrun], xs_core)] / 5
    }
    s
  }
  cost <- function(sel) {
    est <- e085(m_obs * exp(-shift(sel, C_est)), sx) - e_obs
    sims <- sapply(seq_len(ndraw), function(j) e085(m_obs * exp(-shift(sel, C_sim[, j])), sx) - e_obs)
    data.table(year = yrs, e_obs = e_obs, cost = est, lo = apply(sims, 1, quantile, 0.025), hi = apply(sims, 1, quantile, 0.975))
  }
  res[[paste(ctry, sx)]] <- cbind(country = ctry, sex = sx, cost(rk))
  for (i in seq_len(nrow(rk)))
    by_run[[rk$id[i]]] <- cbind(id = rk$id[i], country = ctry, sex = sx, first = rk$first[i], last = rk$last[i], type = rk$type[i], cost(rk[i]))
  say(ctry, sx, "done")
}
res <- rbindlist(res); by_run <- rbindlist(by_run)
res[, e_cf := e_obs + cost]
fwrite(res, paste0("output/tables/disadv_le_cost", sfx, ".csv"))
fwrite(by_run, paste0("output/tables/disadv_le_cost_by_run", sfx, ".csv"))

# summaries
add <- by_run[, .(sum_runs = sum(cost)), by = .(country, sex, year)][res, on = .(country, sex, year)]
say("additivity: max |sum of runs - joint| =", signif(add[, max(abs(sum_runs - cost))], 2), "years")
tab <- res[, .SD[year %in% c(1985, 1990, 2000, 2010, 2019) | year == max(year)], by = .(country, sex)]
tab[, yr := fifelse(year > 2019, "last (2022-24)", as.character(year))]
print(dcast(tab, country + sex ~ yr, value.var = "cost", fun.aggregate = function(v) round(sum(v), 2)), nrows = 50)
pk <- res[, .SD[which.max(cost)], by = .(country, sex)][, .(country, sex, peak_year = year, peak_cost = round(cost, 2),
                                                            lo = round(lo, 2), hi = round(hi, 2))]
print(pk, nrows = 50)
print(by_run[, .SD[which.max(cost)], by = id][, .(id, type, peak_year = year, peak_cost = round(cost, 2))], nrows = 50)
fwrite(pk, paste0("output/tables/disadv_le_cost_peak", sfx, ".csv"))

# ---- figures --------------------------------------------------------------------
lab_ctry <- c(usa = "USA", canada = "Canada", uk = "UK", france = "France", netherlands = "Netherlands", belgium = "Belgium",
              italy = "Italy", spain = "Spain", colombia = "Colombia", brazil = "Brazil", mexico = "Mexico",
              japan = "Japan", russia = "Russia", argentina = "Argentina", ukraine = "Ukraine")
ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2), legend.position = "top",
        legend.justification = "left", strip.text = element_text(face = "bold", colour = ink, hjust = 0),
        plot.title = element_text(colour = ink, face = "bold"), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot")
src <- if (end == 2019L) paste0("WHO Mortality Database and WPP 2024; APC models 1979-2019 (Spain 1980-, Colombia 1984-), ", who_age_lab, ".") else
  paste0("SENSITIVITY with the crisis years: APC models from 1979 to 2022-2024, COVID-19 in respiratory. WHO Mortality Database, WPP 2024; ", who_age_lab, ".")
res[, `:=`(ctryl = factor(lab_ctry[country], lab_ctry), sexl = factor(sex, c("m", "f"), c("Men", "Women")))]
pa <- ggplot(res, aes(year, cost, colour = sexl, fill = sexl)) +
  geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.6) +
  facet_wrap(~ctryl, nrow = 2) +
  scale_colour_manual(values = c(Men = "#2a78d6", Women = "#ec4647"), name = NULL, aesthetics = c("colour", "fill")) +
  labs(x = "Year", y = gsub("0-85", who_e_rng, "Years of life expectancy 0-85 lost", fixed = TRUE),
       title = "Life-expectancy cost of the disadvantaged birth cohorts",
       subtitle = gsub("0-85", who_e_rng, "Gain in temporary life expectancy 0-85 if every disadvantaged run (18) had mortality on the 1915-1995 cohort trend. Ribbon: 95% interval", fixed = TRUE),
       caption = paste(src, "Runs starting in 1915 are cut there: earlier cohorts are not counted.")) + th
ggsave(sprintf("figures/disadv_le_cost%s.png", sfx), pa, width = 12, height = 6, dpi = 200, bg = "white")

by_run[, `:=`(ctryl = factor(lab_ctry[country], lab_ctry), sexl = factor(sex, c("m", "f"), c("Men", "Women")),
              run = paste0(first, "-", last, " (", type, ")"))]
by_run[, grp := factor(fifelse(type == "pre-boom", "Pre-boom", fifelse(type == "post-boom", "Post-boom", "Boom-era / partly boom-era")),
                       c("Pre-boom", "Boom-era / partly boom-era", "Post-boom"))]
pb <- ggplot(by_run, aes(year, cost, fill = grp, group = id)) +
  geom_area(position = "stack", colour = "white", linewidth = 0.2) +
  geom_line(data = res, aes(year, cost), inherit.aes = FALSE, colour = ink, linewidth = 0.4, linetype = "22") +
  facet_grid(sexl ~ ctryl) +
  scale_fill_manual(values = c("Pre-boom" = "#9aa9b8", "Boom-era / partly boom-era" = "#f19a9b", "Post-boom" = "#f2c14e"), name = NULL) +
  scale_x_continuous(breaks = c(1980, 2000, 2020)) +
  labs(x = "Year", y = gsub("0-85", who_e_rng, "Years of life expectancy 0-85 lost", fixed = TRUE),
       title = "Life-expectancy cost by disadvantaged run",
       subtitle = "Each run removed on its own, stacked; dashed: all runs removed together",
       caption = src) + th
ggsave(sprintf("figures/disadv_le_cost_runs%s.png", sfx), pb, width = 16, height = 6, dpi = 200, bg = "white")
say("life-expectancy cost written")

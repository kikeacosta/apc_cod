# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 07. Out-of-sample test: fit to years <= 2009, forecast 2010-2019
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# each country x sex x cause. forecasts:
#   naive  the observed rates of 2007-2009 (mean), by single age, held fixed
#   A      age only (rates of the fitting period, flat)
#   Ad     age + drift
#   AP     age + drift + period curvature (held at its 2009 value)
#   AC     age + drift + cohort curvature (cohorts born after the last
#          fitted one keep the last value)
#   APC    all
# metrics on the 2010-2019 holdout, against the registered deaths:
#   err_total   relative error of the total deaths of the decade
#   male        deaths-weighted mean absolute log error over 10-year age
#               groups (0, 1-9, 10-19, ..., 90-99) x years
#   dev         mean Poisson deviance per single-age cell
# output  output/tables/holdout.csv, output/tables/holdout_summary.csv
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/apc_functions.R")
inp <- readRDS("data_inter/apc_input.rds")
first <- c(brazil = 1979, mexico = 1990); last_fit <- 2009; hold <- 2010:2019
cs <- c("all", setdiff(causes, "covid"))
grid <- CJ(country = names(first), sex = c("m", "f"), cause = cs, sorted = FALSE)

pdev <- function(y, mu) 2 * (ifelse(y > 0, y * log(y / mu), 0) - (y - mu))

res <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i]
  dt <- inp[country == g$country & sex == g$sex & cause == g$cause & age <= 99]
  tr <- dt[year %between% c(first[g$country], last_fit)]
  te <- dt[year %in% hold]
  sp <- apc_spec(tr)
  pred <- list()
  for (m in c("A", "Ad", "AP", "AC", "APC")) {
    f <- apc_fit(tr, sp, m)
    pred[[m]] <- exp(apc_predict(f, te$age, te$year)) * te$pop
  }
  nv <- tr[year >= last_fit - 2, .(r = sum(deaths) / sum(pop)), by = age]
  pred$naive <- nv[te, on = "age"]$r * te$pop
  rbindlist(lapply(names(pred), function(m) {
    x <- te[, .(year, age, deaths, pred = pred[[m]])]
    x[, ag := pmin(age %/% 10 * 10, 90)][age == 0, ag := -1]
    a <- x[, .(o = sum(deaths), p = sum(pred)), by = .(year, ag)][o > 0 & p > 0]
    data.table(country = g$country, sex = g$sex, cause = g$cause, model = m,
               err_total = sum(x$pred) / sum(x$deaths) - 1,
               male = a[, sum(o * abs(log(p / o))) / sum(o)],
               dev = mean(pdev(x$deaths, pmax(x$pred, 1e-10))))
  }))
}))
res[, model := factor(model, c("naive", "A", "Ad", "AP", "AC", "APC"))]
fwrite(res, "output/tables/holdout.csv")

best <- res[, .SD[which.min(male)], by = .(country, sex, cause)][, .(country, sex, cause, best_model = model)]
summ <- res[, .(median_male = median(male), median_abs_err_total = median(abs(err_total)),
                wins = 0L), by = model]
summ[best[, .N, by = best_model], wins := i.N, on = .(model = best_model)]
fwrite(summ, "output/tables/holdout_summary.csv")
print(summ[order(model)])
print(dcast(res, country + sex + cause ~ model, value.var = "male", fun.aggregate = function(v) round(v, 3)))

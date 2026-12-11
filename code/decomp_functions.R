# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Decomposition of the all-cause cohort / period curvature into causes
# (sourced by 09 and 10; the method is described in 09)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# fits: named list "country|sex|cause" of apcfit objects (cause "all" + cs)
# along cohort c (or year p) the fitted deaths of cause k, Dk, and the same
# without its curvature, Dk0 = Dk * exp(-curv_k); G = log(sum Dk / sum Dk0)
# = sum_k kappa_k exactly, kappa_k = (Dk - Dk0) / L, L the logarithmic mean
# of D and D0. G and kappa_k are then detrended over the grid of the
# all-cause fit, which keeps the sum.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
detrend <- function(x, v) { L <- cbind(1, x - mean(x)); as.vector(v - L %*% solve(crossprod(L), crossprod(L, v))) }

# window: cohorts (or years) over which G, the kappa_k and the all-cause
# curvature are re-detrended, and the only ones returned. the extreme
# cohorts are seen at a few ages only and their curvatures are spline
# extrapolations; a projection over the full grid lets them set the trend
decompose_apc <- function(fits, ctry, sx, cs, dim = c("cohort", "period"), window = NULL) {
  dim <- match.arg(dim)
  blk <- if (dim == "cohort") "C" else "P"
  key <- function(k) paste(ctry, sx, k, sep = "|")
  per_cause <- rbindlist(lapply(cs, function(k) {
    f <- fits[[key(k)]]
    curv <- as.vector(f$bases[[blk]] %*% f$coef[f$block == blk])
    grid <- if (dim == "cohort") f$spec$cohort_grid else f$spec$period_grid
    d <- f$data[, .(x = if (dim == "cohort") year - age else year, fitted)][, .(Dk = sum(fitted)), by = x]
    d[, curv := curv[match(x, grid)]]
    d[, `:=`(cause = k, Dk0 = Dk * exp(-curv))]
  }))
  tot <- per_cause[, .(D = sum(Dk), D0 = sum(Dk0)), by = x]
  tot[, G := log(D / D0)][, L := fifelse(abs(G) > 1e-12, (D - D0) / G, D)]
  per_cause <- tot[per_cause, on = "x"]
  per_cause[, `:=`(kappa = (Dk - Dk0) / L, share = Dk0 / D0, first_order = Dk0 / D0 * curv)]
  stopifnot(per_cause[, abs(sum(kappa) - G[1]), by = x][, max(V1)] < 1e-8)
  if (!is.null(window)) per_cause <- per_cause[x %between% window]
  setorder(per_cause, cause, x)
  per_cause[, kappa_dt := detrend(x, kappa), by = cause]
  fa <- fits[[key("all")]]
  grid <- if (dim == "cohort") fa$spec$cohort_grid else fa$spec$period_grid
  allc <- data.table(x = grid, all_cause_model = as.vector(fa$bases[[blk]] %*% fa$coef[fa$block == blk]))
  if (!is.null(window)) allc <- allc[x %between% window]
  allc[, all_cause_model := detrend(x, all_cause_model)]
  tot <- allc[per_cause[, .(G = G[1], G_dt = sum(kappa_dt), D = D[1]), by = x], on = "x"]
  list(by_cause = per_cause[, .(country = ctry, sex = sx, x, cause, share, curv, kappa, kappa_dt, first_order, Dk)],
       total = tot[, .(country = ctry, sex = sx, x, G, G_dt, all_cause_model, D)])
}

# the 8 groups used to show contributions (contributions add, so any
# grouping is a sum)
cause_group8 <- c(circulatory = "Circulatory", neoplasms = "Neoplasms", diabetes = "Diabetes",
                  infectious = "Infectious & respiratory", respiratory = "Infectious & respiratory", homicide = "Homicide",
                  transport = "Other external & suicide", suicide = "Other external & suicide",
                  other_external = "Other external & suicide", ill_defined = "Ill-defined",
                  digestive = "Other & digestive", other = "Other & digestive")

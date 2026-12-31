# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Latin American cluster: countries and input of one population (54, 55)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
latam_codes <- c("2460" = "uruguay", "2140" = "costa_rica", "2120" = "chile", "2020" = "argentina", "2310" = "mexico", "2130" = "colombia", "2070" = "brazil")   # WHO codes
latam_iso3 <- c(uruguay = "URY", costa_rica = "CRI", chile = "CHL", argentina = "ARG", mexico = "MEX", colombia = "COL", brazil = "BRA")
latam_names <- c(uruguay = "Uruguay", costa_rica = "Costa Rica", chile = "Chile", argentina = "Argentina", mexico = "Mexico", colombia = "Colombia", brazil = "Brazil")
latam_group <- c(uruguay = "early", costa_rica = "early", chile = "early", argentina = "early", mexico = "late", colombia = "late", brazil = "late")
# what dyn_input() of dynamic_functions.R needs from the fits of 14: cells and the grid of cohorts. ages as in 14, lower bound + 2
latam_dyn_input <- function(inp, ct, sx, ver = "main") {
  x <- inp$data[version == ver & country == ct & sex == sx][, age := age + 2L]; setorder(x, cause, year, age); gr <- x[, min(year - age):max(year - age)]
  F <- lapply(split(x, by = "cause"), function(z) list(data = z[, .(age, year, pop, deaths)], spec = list(cohort_grid = gr))); names(F) <- paste(ct, sx, names(F), sep = "|")
  dyn_input(F, ct, sx, inp$icd10[country == ct, y0])
}

imgs <- c(G = base64enc::base64encode("figures/reves_abstract_fig.png"), H = base64enc::base64encode("figures/reves_abstract_H_fig.png"), H4 = base64enc::base64encode("figures/reves_abstract_H_fine_fig.png"), H5 = base64enc::base64encode("figures/reves_abstract_H_fine_sym_fig.png"), D6 = base64enc::base64encode("figures/reves_abstract_dynamic_fig.png"), T7 = base64enc::base64encode("figures/reves_abstract_turns_fig.png"))
p <- function(s) { m <- regmatches(s, regexec("^([A-Za-z ]+:) (.*)$", s))[[1]]
  sprintf('<p style="font-family:Arial;font-size:11pt;margin:0 0 4pt 0;text-align:justify"><b>%s</b> %s</p>', m[2], m[3]) }
cap <- c(G = '<b>Figure.</b> Boom-era cohort penalties split into causes of death. Top: all-cause cohort curvature implied by the cause-specific models (line; detrended over cohorts 1915-1995) and the contributions of 11 cause groups that add up to it (bars); y-scales differ by panel; lighter bars below zero are causes that offset it. Shaded: disadvantaged cohorts and their excess mortality relative to the cohort trend. Bottom: share of each cause in that excess (causes that add to it; labels 10% or more). WHO Mortality Database and WPP 2024; age-period-cohort models 1979-2019 (Spain 1980-2019), ages 20-79—preliminary estimates.',
  H = '<b>Figure.</b> Mortality penalty of cohorts 1946-1964 split into causes of death. Points: cohort index of these cohorts relative to cohorts 1925-1943 and 1967-1985, with 95% intervals; percentages are the same value as a relative difference. Bars: cause contributions, which add up to the point; bars left of zero offset the penalty. Filled points and bold: penalty present under all specifications tested. Other: infectious, respiratory, other digestive, ill-defined and residual causes. WHO Mortality Database and WPP 2024; 1979-2019 (Spain 1980-2019), ages 20-79—preliminary estimates.')
cap["H4"] <- sub("Other: infectious,", "Mouth, throat & oesophageal cancer includes the larynx. Other: infectious,", cap[["H"]], fixed = TRUE)
cap["H4"] <- sub("penalty present under all specifications tested", "penalty present under all six specifications", cap[["H4"]], fixed = TRUE); stopifnot(grepl("all six specifications", cap[["H4"]]))
cap["H5"] <- sub("all six specifications", "all seven specifications", cap[["H4"]], fixed = TRUE)
cap["D6"] <- '<b>Figure.</b> Mortality penalty of the post-war cohorts selected in each population, split into causes of death. Next to each country: the nine consecutive cohorts where the index is highest. Points: cohort index of these cohorts relative to the nine on each side, with pointwise 95% intervals; percentages are the same value as a relative difference. Bars: cause contributions, which add up to the point; bars left of zero offset the penalty. * and hollow point: the peak is at the limit of the data. UK women have no clear penalty and are not shown. Mouth, throat & oesophageal cancer includes the larynx. Other: infectious, respiratory, mental, other digestive, ill-defined and residual causes. WHO Mortality Database and WPP 2024; 1979-2019 (Spain 1980-2019), ages 20-79—preliminary estimates.'
cap["T7"] <- '<b>Figure.</b> Changes in relative mortality between advantaged and penalised cohorts, split into causes of death. Left: from the earliest penalised cohorts to the advantaged ones. Right: from these to the penalised post-war cohorts. Years: centres of the two groups of nine cohorts; * at the limit of the data. Points: difference in the cohort index between the two groups, with pointwise 95% intervals; percentages are the same value as a relative difference. Bars: cause contributions, which add up to the point; bars across zero offset the change. US men also have a later fall (-12%, 1957 to 1969, at the limit of the data), not shown. Mouth, throat & oesophageal cancer includes the larynx. Other: infectious, respiratory (with COPD), mental, other digestive, ill-defined and residual causes. WHO Mortality Database and WPP 2024; 1979-2019 (Spain 1980-2019), ages 20-79—preliminary estimates.'
# v1: boomer-first original; v2: method first, boomers as first application; both on G
# v3: as v2, on the main measure H (code 33 and 34); v4: as v3, with the finer cause list
# v5: as v4, with symmetric weights of H
# v6: penalised cohorts selected in each population instead of 1946-1964 everywhere (code 49), 42 causes
# v7: advantaged and penalised cohorts with equal weight, falls and rises between them (code 53)
for (v in c("", "_v2", "_v3", "_v4", "_v5", "_v6", "_v7")) {
  g <- switch(v, `_v3` = "H", `_v4` = "H4", `_v5` = "H5", `_v6` = "D6", `_v7` = "T7", "G")
  x <- readLines(sprintf("docs/reves2027_abstract%s.txt", v), encoding = "UTF-8"); x <- x[nzchar(x)]
  html <- c('<html><head><meta charset="utf-8"></head><body>',
    sprintf('<p style="font-family:Arial;font-size:12pt;font-weight:bold;margin:0 0 4pt 0">%s</p>', x[1]),
    '<p style="font-family:Arial;font-size:9pt;margin:0 0 8pt 0">Enrique Acosta (Centre for Demographic Studies - CED)</p>',
    vapply(x[-1], p, ""),
    sprintf('<p style="margin:6pt 0 2pt 0"><img src="data:image/png;base64,%s" width="643" height="%d"></p>', imgs[[g]], if (g == "T7") 363L else 326L),
    sprintf('<p style="font-family:Arial;font-size:9pt;margin:0;text-align:justify">%s</p>', cap[[g]]),
    '</body></html>')
  writeLines(html, sprintf("docs/reves2027_abstract%s.html", v), useBytes = TRUE)
}

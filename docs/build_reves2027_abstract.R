img <- base64enc::base64encode("figures/reves_abstract_fig.png")
p <- function(s) { m <- regmatches(s, regexec("^([A-Za-z ]+:) (.*)$", s))[[1]]
  sprintf('<p style="font-family:Arial;font-size:11pt;margin:0 0 4pt 0;text-align:justify"><b>%s</b> %s</p>', m[2], m[3]) }
# v1: boomer-first original; v2: method first, boomers as first application
for (v in c("", "_v2")) {
  x <- readLines(sprintf("docs/reves2027_abstract%s.txt", v), encoding = "UTF-8"); x <- x[nzchar(x)]
  html <- c('<html><head><meta charset="utf-8"></head><body>',
    sprintf('<p style="font-family:Arial;font-size:12pt;font-weight:bold;margin:0 0 4pt 0">%s</p>', x[1]),
    '<p style="font-family:Arial;font-size:9pt;margin:0 0 8pt 0">Enrique Acosta (Centre for Demographic Studies - CED)</p>',
    vapply(x[-1], p, ""),
    sprintf('<p style="margin:6pt 0 2pt 0"><img src="data:image/png;base64,%s" width="643" height="326"></p>', img),
    '<p style="font-family:Arial;font-size:9pt;margin:0;text-align:justify"><b>Figure.</b> Boom-era cohort penalties split into causes of death. Top: all-cause cohort curvature implied by the cause-specific models (line; detrended over cohorts 1915-1995) and the contributions of 11 cause groups that add up to it (bars); y-scales differ by panel; lighter bars below zero are causes that offset it. Shaded: disadvantaged cohorts and their excess mortality relative to the cohort trend. Bottom: share of each cause in that excess (causes that add to it; labels 10% or more). WHO Mortality Database and WPP 2024; age-period-cohort models 1979-2019 (Spain 1980-2019), ages 20-79—preliminary estimates.</p>',
    '</body></html>')
  writeLines(html, sprintf("docs/reves2027_abstract%s.html", v), useBytes = TRUE)
}

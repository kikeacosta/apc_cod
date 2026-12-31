# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 58. Chile: the two populations and what their difference does to H
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# a  population of 1992 by age group, WPP 2024 and the one reported to WHO
# b  the second over the first, by birth cohort: mean over 1980-1994 after an additive age, year and cohort
#    fit and without a line (latam_cohort_ratio.csv of 56)
# c  H and the H expected from b alone (latam_denominator_scan.csv of 56)
# output figures/latam_chile.png        run Rscript code/58_chile_population_figure.R    (after 56)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); source("code/latam_functions.R")
td <- tempfile(); dir.create(td); p <- fread(utils::unzip(file_who_pop, exdir = td), colClasses = "character")[Country == "2120" & Admin1 == "" & SubDiv == "" & Frmat %in% c("00", "01", "02") & Sex %in% c("1", "2")]; unlink(td, recursive = TRUE)
p <- melt(p, id.vars = c("Year", "Sex"), measure.vars = paste0("Pop", 10:21), value.name = "w")[, .(year = as.integer(Year), sex = fifelse(Sex == "1", "m", "f"), age = 5L * (as.integer(sub("Pop", "", variable)) - 6L), who = as.numeric(w))]
a <- p[unique(readRDS("data_inter/latam_input.rds")$data[version == "main" & country == "chile", .(year, sex, age, wpp = pop)]), on = .(year, sex, age), nomatch = NULL]
sx <- function(s) factor(s, c("m", "f"), c("Men", "Women")); ink <- "#191919"; ink2 <- "#666666"
th <- theme_minimal(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", size = 7.6, colour = ink), plot.title = element_text(size = 8.4, face = "bold", colour = ink), plot.title.position = "plot", axis.text = element_text(colour = ink2, size = 6.8), axis.title = element_text(colour = ink2, size = 7.2), legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0))
cols <- c("WPP 2024" = "#257de0", "Reported to WHO" = "#f47230")
A <- melt(a[year == 1992], id.vars = c("year", "sex", "age"), variable.name = "src")[, src := factor(src, c("wpp", "who"), names(cols))]
pa <- ggplot(A, aes(age, value / 1000, colour = src)) + geom_line(linewidth = .7) + geom_point(size = 1.4) + facet_wrap(~sx(sex), ncol = 1) + scale_colour_manual(values = cols, name = NULL) + scale_x_continuous(breaks = c(20, 35, 50, 65), sec.axis = sec_axis(~ 1992 - . - 2, breaks = c(1970, 1955, 1940, 1925), name = "Birth cohort")) + expand_limits(y = 0) + labs(title = "a  Population in 1992", x = "Age group (first age)", y = "Thousands") + th
R <- fread("output/tables/latam_cohort_ratio.csv")[country == "chile"]
pb <- ggplot(R, aes(cohort, 100 * f)) + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_line(linewidth = .7, colour = ink) + facet_wrap(~sx(sex), ncol = 1) + scale_x_continuous(breaks = c(1910, 1930, 1950, 1970)) + labs(title = "b  WHO over WPP, by cohort", x = "Birth cohort", y = "Difference, %") + th
S <- melt(fread("output/tables/latam_denominator_scan.csv")[country == "chile"], id.vars = c("sex", "centre"), measure.vars = c("H", "implied"))[!is.na(value)][, variable := factor(variable, c("H", "implied"), c("H", "Expected from b alone"))]
pc <- ggplot(S, aes(centre, 100 * value, colour = variable)) + geom_hline(yintercept = 0, linewidth = .3, colour = ink2) + geom_line(linewidth = .8) + facet_wrap(~sx(sex), ncol = 1) + scale_colour_manual(values = c(ink, "#f47230"), name = NULL) + scale_x_continuous(breaks = c(1935, 1950, 1965)) + labs(title = "c  H, and what b would produce", x = "Centre of the 9 cohorts", y = "Log points x 100") + th
ggsave("figures/latam_chile.png", pa + pb + pc + plot_layout(widths = c(1.2, 1, 1)), width = 19, height = 11, units = "cm", dpi = 300, bg = "white")
# which one has the odd shape? size of each cohort group against the mean of the groups 5 years older and younger, log x 100
a[, `:=`(co = year - age - 2L)]; setorder(a, year, sex, age)
b <- melt(a, id.vars = c("year", "sex", "age", "co"), measure.vars = c("wpp", "who"))[order(variable, year, sex, age)][, bump := 100 * (log(value) - (shift(log(value)) + shift(log(value), -1)) / 2), by = .(variable, year, sex)]
print(dcast(b[!is.na(bump) & co %between% c(1920, 1969), .(bump = round(mean(bump), 1)), by = .(sex, variable, g = 5 * (co %/% 5))], sex + variable ~ g, value.var = "bump"))

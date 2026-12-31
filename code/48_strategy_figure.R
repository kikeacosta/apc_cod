# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 48. The analysis at a glance: diagram for the start of the refinement report
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# six steps: data, one model per cause, H, split into causes, tests, comparison of
# populations. steps 1-4 are drawn with real results for French men (42 causes, symmetric
# weights) and the advantaged and penalised cohorts selected for them in 53, so the numbers in the
# diagram are those of the report
# run     Rscript code/48_strategy_figure.R     (after 49 fit, 53 tables, and 44 for the names of the causes)
# output  figures/report_strategy.png
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); source("code/00_setup.R"); source("code/index_functions.R")
blue <- "#2a78d6"; red <- "#d0453e"; ink <- "#191919"; ink2 <- "#5c5c5c"; mid <- "#9a9a9a"; card <- "#f6f7f9"; edge <- "#d5d9df"; pale <- "#dfe3e8"
G <- fread("output/tables/turns_groups.csv")[country == "france" & sex == "m"][order(centre)]; S <- fread("output/tables/turns_stretches.csv")[country == "france" & sex == "m"]; stopifnot(G$sign == c(1, -1, 1), S$type == c("fall", "rise"))
grp <- G[, .(l = paste0(centre - 4, "\u2013", substr(centre + 4, 3, 4)), lo = centre - 4, hi = centre + 4, centre, H = 100 * H, side = ifelse(sign < 0, "adv", "pen"))]; cols <- c(adv = blue, pen = red)
m <- readRDS("data_inter/H_models_min4.rds")[["france m"]]; xs <- m$xs; curves <- 100 * apply(m$UC %*% m$b, 2, function(y) residuals(lm(y ~ xs))); colnames(curves) <- colnames(m$b); sc <- fread("output/tables/dynamic_scan.csv")[country == "france" & sex == "m"]
gm <- fread("output/tables/grouping_map_sym.csv"); P <- fread("output/tables/turns_causes.csv")[country == "france" & sex == "m" & what %in% c("fall", "rise")]; stopifnot(P[, sum(H), by = what][S, on = .(what = type), max(abs(V1 - swing))] < 1e-8)
n1 <- function(v) sprintf("%.1f", v)

# ---- small charts ------------------------------------------------------------------------------
th <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), axis.text = element_text(colour = ink2, size = 8), axis.title = element_text(colour = ink2, size = 8), axis.ticks = element_line(colour = mid, linewidth = .3), strip.text = element_text(colour = ink, size = 8.5, hjust = 0, margin = margin(1, 0, 1, 0)), plot.margin = margin(2, 4, 2, 2), plot.background = element_blank(), panel.background = element_blank())
# 1 Lexis plane: the part of each group of cohorts that is observed
lex <- CJ(year = seq(1979, 2020, .25), i = 1:3)[, .(year, lo = pmax(20, year - grp$hi[i] - 1), hi = pmin(80, year - grp$lo[i]), g = grp$l[i], side = grp$side[i])][hi > lo]
p1 <- ggplot(lex) + annotate("rect", xmin = 1979, xmax = 2020, ymin = 20, ymax = 80, fill = "white", colour = edge, linewidth = .3) + geom_ribbon(aes(year, ymin = lo, ymax = hi, group = g, fill = side), colour = "white", linewidth = .5) + scale_fill_manual(values = cols, guide = "none") +
  annotate("text", x = c(1992, 1999, 2004), y = c(1992, 1999, 2004) - grp$centre - .5, label = grp$l, colour = "white", size = 2.7, angle = 38, fontface = "bold") + scale_x_continuous(breaks = c(1980, 1995, 2010)) + scale_y_continuous(breaks = c(20, 40, 60, 80)) + coord_cartesian(expand = FALSE) + labs(x = "Year", y = "Age") + th
# 2 cohort curves of four causes, same scale
k4 <- c(ihd = "Heart disease", lung_cancer = "Lung cancer", upper_aerodig = "Mouth & throat", suicide = "Suicide"); d2 <- rbindlist(lapply(names(k4), function(k) data.table(k = factor(k4[[k]], k4), x = xs, y = curves[, k])))
p2 <- ggplot(d2, aes(x, y)) + geom_rect(data = grp, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = side), alpha = .16, inherit.aes = FALSE) + scale_fill_manual(values = cols, guide = "none") + geom_hline(yintercept = 0, colour = mid, linewidth = .3) + geom_line(colour = ink, linewidth = .6) + facet_wrap(~ k, ncol = 2) + scale_x_continuous(breaks = c(1925, 1945, 1965)) + scale_y_continuous(breaks = NULL) + labs(x = "Year of birth", y = NULL) + th + theme(panel.spacing.x = unit(8, "pt"), panel.spacing.y = unit(3, "pt"))
# 3 H of every group of nine cohorts, with the groups selected
p3 <- ggplot(sc, aes(centre, 100 * H)) + geom_hline(yintercept = 0, colour = mid, linewidth = .3) + geom_line(colour = ink, linewidth = .7) + geom_point(data = grp, aes(y = H, colour = side), size = 2.6) + geom_text(data = grp, aes(y = H, label = sprintf("%+.1f", H), vjust = ifelse(side == "adv", 2, -1), hjust = c(.2, .5, .5)), size = 3, colour = ink, fontface = "bold") +
  annotate("text", x = c(1934.2, 1951), y = c(-3.6, 1.2), label = c("fall", "rise"), hjust = c(1, 0), size = 3, colour = ink2, fontface = "italic") + scale_colour_manual(values = cols, guide = "none") + scale_x_continuous(breaks = grp$centre) + scale_y_continuous(breaks = NULL, expand = expansion(mult = c(.2, .2))) + labs(x = "Central year of birth", y = NULL) + th
# 4 the split of the fall and of the rise: the causes largest in either
P <- P[, .(what, cause, est = 100 * H)]; big <- unique(P[order(-est), head(.SD, 3), by = what]$cause); d4 <- rbind(P[cause %in% big], P[!cause %in% big, .(cause = "rest", est = sum(est)), by = what]); d4[, label := fifelse(cause == "rest", "All other causes", gm$label[match(cause, gm$cause)])]; d4[, label := sub(", throat & oesophageal cancer", ", throat,\noesophagus", sub("Ischaemic heart disease", "Ischaemic\nheart disease", label))]; o4 <- d4[cause != "rest", .(v = sum(est)), by = label][order(v), label]; d4[, `:=`(label = factor(label, c("All other causes", o4)), what = factor(what, c("fall", "rise"), sprintf(c("Fall %.1f", "Rise %.1f"), 100 * S$swing)))]
p4 <- ggplot(d4, aes(est, label, fill = cause == "rest")) + geom_col(width = .62) + geom_text(aes(label = n1(est)), hjust = -.2, size = 2.6, colour = ink) + facet_wrap(~ what) + scale_fill_manual(values = c(`FALSE` = "#5b6675", `TRUE` = "#b4bcc6"), guide = "none") + scale_x_continuous(limits = c(min(0, d4$est), max(d4$est) * 1.5), expand = c(0, 0), breaks = NULL) + labs(x = NULL, y = NULL) + th + theme(axis.text.y = element_text(colour = ink, size = 7.4, lineheight = .9), axis.ticks = element_blank(), strip.text = element_text(face = "bold"))

# ---- canvas, in inches ---------------------------------------------------------------------------
W <- 10.6; H <- 7.3; cw <- 2.42; gx <- (W - 4 * cw) / 3; x0 <- (0:3) * (cw + gx); tw <- (W - 2 * .22) / 3; t0 <- (0:2) * (tw + .22)
box <- function(x, y, w, h, fill = card, col = edge) annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = fill, colour = col, linewidth = .4)
txt <- function(x, y, l, s = 9.5, col = ink, f = "plain", h = 0, v = 1, lh = 1.05) annotate("text", x = x, y = y, label = l, size = s / .pt, colour = col, fontface = f, hjust = h, vjust = v, lineheight = lh)
num <- function(x, y, n) list(annotate("point", x = x, y = y, size = 6.6, colour = blue), annotate("text", x = x, y = y, label = n, size = 10 / .pt, colour = "white", fontface = "bold"))
arr <- function(x, y, xe, ye) annotate("segment", x = x, y = y, xend = xe, yend = ye, colour = ink2, linewidth = .7, arrow = arrow(length = unit(6, "pt"), type = "closed"))
put <- function(p, x, y, w, h) annotation_custom(ggplotGrob(p), xmin = x, xmax = x + w, ymin = y, ymax = y + h)
steps <- list(c("Data", "Deaths by cause, age and year,\nand population. Women and\nmen in 12 countries."), c("One model per cause", "Age, period and cohort effects\nof 42 causes. We keep the\ncohort curves."), c("Find the turns", "H averages the curves. We take\nevery group of 9 cohorts and\nkeep the lows and the highs."), c("Split them into causes", "The parts add up exactly, for\neach group and for each fall\nor rise between two groups."))
foot <- c("Section 2", "Section 2", "Section 2", "Section 5"); note <- c("Example: French men", "", "Blue: advantaged\nRed: penalised", "Log points \u00d7 100")
y1 <- 3; h1 <- 3.62; y2 <- 1.1; h2 <- 1.62
g <- ggplot() + coord_fixed(xlim = c(-.02, W + .02), ylim = c(-.02, H + .02), expand = FALSE) + theme_void() +
  box(0, H - .5, W, .5, "#e8f0fb", "#bcd3f2") + txt(W / 2, H - .25, "Which causes of death are behind the turns in relative mortality between cohorts, for better and for worse?", 11.5, f = "bold", h = .5, v = .5)
for (i in 1:4) g <- g + box(x0[i], y1, cw, h1) + num(x0[i] + .22, y1 + h1 - .22, i) + txt(x0[i] + .41, y1 + h1 - .22, steps[[i]][1], 11, f = "bold", v = .5) + txt(x0[i] + .1, y1 + h1 - .46, steps[[i]][2], 9.2, ink2) + txt(x0[i] + cw - .08, y1 + .07, foot[i], 8, ink2, h = 1, v = 0) + txt(x0[i] + .1, y1 + .07, note[i], 8.4, ink, v = 0)
for (i in 1:3) g <- g + arr(x0[i] + cw + .03, y1 + h1 / 2, x0[i + 1] - .03, y1 + h1 / 2)
g <- g + put(p1, x0[1] + .03, y1 + .3, cw - .06, 2.3) + put(p2, x0[2] + .05, y1 + .3, cw - .1, 2.3) + put(p3, x0[3] + .03, y1 + .42, cw - .06, 2.18) + put(p4, x0[4] + .04, y1 + .3, cw - .08, 2.25)
tests <- list(c("Does H find the right answer?", "Simulated deaths with a known cohort effect\nor with none, some from models H does not\nassume. Real deaths with an effect added.", "Section 4"), c("Does it depend on our choices?", "Other weights, neighbours, cause lists and\ncoding steps. Strict H, which leaves out a\ntrend that may not belong to cohorts.", "Sections 4 and 5"), c("Do other methods agree?", "G, joint models, improvement rates, CoDA\nand two all-cause models on the same deaths.\nWe compare the size and the split by cause.", "Sections 4 and 5"))
g <- g + arr(W / 2, y1 - .03, W / 2, y2 + h2 + .03) + box(0, y2, W, h2) + num(.22, y2 + h2 - .22, 5) + txt(.41, y2 + h2 - .22, "Test H before reading the results", 11, f = "bold", v = .5)
for (i in 1:3) g <- g + box(t0[i] + c(.1, .05, 0)[i], y2 + .1, tw - .1 + c(0, .05, 0)[i], h2 - .52, "white") + txt(t0[i] + c(.2, .15, .1)[i], y2 + h2 - .53, tests[[i]][1], 9.8, f = "bold") + txt(t0[i] + c(.2, .15, .1)[i], y2 + h2 - .76, tests[[i]][2], 9.2, ink2) + txt(t0[i] + c(.1, .05, 0)[i] + tw - .1 + c(0, .05, 0)[i] - .08, y2 + .15, tests[[i]][3], 8, ink2, h = 1, v = 0)
g <- g + arr(W / 2, y2 - .03, W / 2, .82 + .03) + box(0, 0, W, .82) + num(.22, .6, 6) + txt(.41, .6, "Compare 24 populations", 11, f = "bold", v = .5) + txt(.1, .39, "Which cohorts are advantaged and which are penalised? Which causes drive the falls and which the rises?\nAre the cohorts and the causes the same across countries?", 9.2, ink2) + txt(W - .08, .07, "Section 5", 8, ink2, h = 1, v = 0)
ggsave("figures/report_strategy.png", g, width = W + .04, height = H + .04, dpi = 190, bg = "white"); say("saved; French men, fall and rise:", paste(n1(100 * S$swing), collapse = ", "))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 37. Input and fits for the finer cause list (fine_groups of 00_setup.R)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# split   each cell (country, sex, year, age) of other_neoplasms and other in
#         apc_input_who.rds, where unknown ages and sexes are already spread out,
#         is divided by the shares of the finer groups among its known deaths
#         (36). so the finer groups add up exactly to the old ones. a cell
#         with only spread-out deaths takes the shares of that age and sex over
#         all years
# fits    model of 14 (same specification) for each finer group; the 14 unchanged
#         causes and "all" are copied from fits_who.rds. 33 takes its data, and
#         the knots of its version "old_knots", from here. a group with no
#         deaths in a sex (prostate, breast...) gets no fit
# run     WHO_CAUSES=fine Rscript code/37_finer_prepare.R       (after 14 and 36; 3 workers)
# output  data_inter/apc_input_who_fine.rds, data_inter/fits_who_fine.rds
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); source("code/00_setup.R"); stopifnot(who_fine)
inp <- readRDS("data_inter/apc_input_who.rds")[country %in% fine_ctrys]; two <- names(fine_groups)
it <- fread("data_inter/deaths_who_items.csv.gz")[country %in% fine_ctrys & sex != "u" & !is.na(age)][fine_map, on = .(item), cause := i.group]
g <- it[, .(d = sum(as.numeric(deaths))), by = .(country, sex, year, age, parent, cause)]
p <- inp[cause %in% two]; setnames(p, "cause", "parent"); f <- unique(fine_map[, .(parent, cause = group)])
x <- f[p, on = .(parent), allow.cartesian = TRUE]; x <- g[x, on = .(country, sex, year, age, parent, cause)][is.na(d), d := 0]
x[, `:=`(s = sum(d)), by = .(country, sex, year, age, parent)][, a := sum(d), by = .(country, sex, age, parent, cause)][, a := a / sum(a), by = .(country, sex, year, age, parent)]
say("deaths in cells without known ones:", round(x[s == 0, sum(deaths * a, na.rm = TRUE)], 1), "of", round(x[, sum(deaths * fifelse(s > 0, d / s, a), na.rm = TRUE)]))
x[, deaths := deaths * fifelse(s > 0, d / s, fcoalesce(a, 0))][, c("d", "s", "a") := NULL]
ck <- x[, .(n = sum(deaths)), by = .(country, sex, year, age, parent)][p, on = .(country, sex, year, age, parent)]; say("largest difference from the old groups:", ck[, max(abs(n - deaths))]); stopifnot(ck[, max(abs(n - deaths))] < 1e-6)
fine <- rbind(inp[!cause %in% two], x[, !"parent"]); setcolorder(fine, names(inp)); setorder(fine, country, sex, cause, year, age); saveRDS(fine, "data_inter/apc_input_who_fine.rds")

dt <- fine[cause %in% f$cause & age >= who_age_lim[1] & age < who_age_lim[2] & year <= 2019, .(country, sex, cause, year, age = age + 2L, deaths, pop)]
ls <- split(dt, by = c("country", "sex", "cause"), sep = "|", keep.by = FALSE); ls <- ls[vapply(ls, function(z) sum(z$deaths) > 0, TRUE)]
cl <- parallel::makeCluster(3); invisible(parallel::clusterEvalQ(cl, { source("code/00_setup.R"); source("code/apc_functions.R"); setDTthreads(1) }))
new <- parallel::parLapplyLB(cl, ls, function(z) suppressWarnings(apc_fit(z, apc_spec(z, age_basis = "factor"))), chunk.size = 12); parallel::stopCluster(cl)
old <- readRDS("data_inter/fits_who.rds"); k <- names(old); s <- tstrsplit(k, "|", fixed = TRUE); old <- old[s[[1]] %in% fine_ctrys & !s[[3]] %in% two]
# same cells in the same order as the old fits
stopifnot(all(vapply(names(new), function(n) { q <- strsplit(n, "|", fixed = TRUE)[[1]]; o <- old[[paste(q[1], q[2], "all", sep = "|")]]$data; identical(o$age, new[[n]]$data$age) && identical(o$year, new[[n]]$data$year) }, TRUE)))
saveRDS(c(old, new), "data_inter/fits_who_fine.rds")
say("new fits", length(new), "| not converged", sum(!vapply(new, `[[`, TRUE, "converged")), "| copied", length(old), "| no deaths:", paste(setdiff(CJ(ct = fine_ctrys, sx = c("m", "f"), k = f$cause)[, paste(ct, sx, k, sep = "|")], names(new)) |> sub(pattern = "^[^|]*\\|", replacement = "") |> unique(), collapse = ", "))

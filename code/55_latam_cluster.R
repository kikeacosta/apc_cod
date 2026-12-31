# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 55. Latin American cluster: H, advantaged and penalised cohorts, and their causes
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# models, scan, band and selection of 49 and 53, nothing changed: cohorts in 4 cells or more, groups of 9
# against 9 on each side, symmetric weights, standard errors x 1.25, both signs with one rule. the
# functions of 53 are read from its file, so the rule cannot drift apart
# causes and versions of the data: 54
# null     simulated deaths without cohort effects, with the errors of each population (as 50), to know
#          how large a false H can be, above all in Uruguay and Costa Rica, far smaller than the
#          populations on which the factor 1.25 was set. worlds: additive (our model without cohorts),
#          improve (a trend for each age), inter (age x period surface), as 50
# firm     as 50 and 53: |H| above the 95 % quantile of the largest false |H| of the same sign in EVERY world
#          (complete groups; the quantile over data sets, 0 where nothing is selected)
# run      Rscript code/55_latam_cluster.R fit [workers]             (after 54)
#          Rscript code/55_latam_cluster.R null [workers] [sets]     (after fit; resumes)
#          Rscript code/55_latam_cluster.R tables
# output   data_inter/latam_models.rds, data_inter/latam_null/ (not in git)
#          output/tables/latam_{scan,groups,stretches,causes,versions,null}.csv. read with 56, 59 and 60: much of H here
#          can be an error in the size of the cohorts
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
rm(list = ls()); Sys.setenv(H_WEIGHTS = "symmetric"); src <- function() { source("code/00_setup.R"); for (f in c("apc", "decomp", "refine", "joint", "index", "method", "dynamic", "latam")) source(paste0("code/", f, "_functions.R")) }; src(); options(width = 200)
args <- commandArgs(TRUE); mode <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 5L; stopifnot(mode %in% c("fit", "null", "tables"))
mod_file <- "data_inter/latam_models.rds"; dir0 <- "data_inter/latam_null"; pops <- CJ(country = names(latam_iso3), sex = c("m", "f"), sorted = FALSE)
cluster <- function(ex) { cl <- parallel::makeCluster(nw); parallel::clusterExport(cl, ex, envir = globalenv()); parallel::clusterEvalQ(cl, { Sys.setenv(H_WEIGHTS = "symmetric"); src(); data.table::setDTthreads(1); NULL }); cl }

if (mode == "fit") {
  inp <- readRDS("data_inter/latam_input.rds"); jobs <- CJ(version = c("main", "hiv_apart", "ill_spread", "from1990"), i = seq_len(nrow(pops)), sorted = FALSE)[, `:=`(country = pops$country[i], sex = pops$sex[i])]
  z <- lapply(seq_len(nrow(jobs)), function(j) latam_dyn_input(inp, jobs$country[j], jobs$sex[j], jobs$version[j])); names(z) <- jobs[, paste(version, country, sex)]
  t0 <- proc.time()[3]; cl <- cluster("src"); o <- parallel::clusterApplyLB(cl, z, function(p) { t <- proc.time()[3]; m <- dyn_fit(p); m$secs <- proc.time()[3] - t; m }); parallel::stopCluster(cl); names(o) <- names(z)
  saveRDS(o, mod_file); say("not converged:", paste(names(o)[vapply(o, function(m) m$bad > 0 || !m$all$conv, TRUE)], collapse = ", "), "| seconds per fit", round(median(vapply(o, `[[`, 1, "secs"))), "| minutes", round((proc.time()[3] - t0) / 60, 1)); quit("no")
}

# ---- simulated deaths without cohort effects ------------------------------------------------
worlds <- c("additive", "improve", "inter")
if (mode == "null") {
  n <- if (length(args) > 2) as.integer(args[3]) else 10L; dir.create(dir0, FALSE); inp <- readRDS("data_inter/latam_input.rds"); bf <- function(ct, sx) file.path(dir0, paste0("back_", ct, "_", sx, ".rds"))
  back <- function(z) {   # as one_back of 50, on the cells of the fits
    cs <- colnames(z$Y); ds <- index_design(z$d, z$grid, z$y0); dh <- dyn_window(ds, z$d, hiv_end); M <- lapply(setNames(nm = cs), function(k) { D <- if (k == "hiv") dh else ds; r <- reml_fit(z$Y[, k], z$d$pop, D); index_fit(z$Y[, k], z$d, D, r$sp, r$b) }); names(M) <- paste(z$ct, z$sx, cs, sep = "|"); W <- joint_cohort_vcov(M, z$ct, z$sx, cs)$W
    A <- sapply(M, function(f) f$data$fitted * exp(-as.vector(ds$X$C %*% f$coef[f$block == "C"]))); no_c <- function(D) { D$X$C <- NULL; D$pen$C <- NULL; D$Xm <- unname(do.call(cbind, D$X)); D$blk <- rep(names(D$X), vapply(D$X, ncol, 1)); D }
    for (j in which(colSums(z$Y) < 400)) { D <- no_c(if (cs[j] == "hiv") dh else ds); r <- reml_fit(z$Y[, j], z$d$pop, D); A[, j] <- index_fit(z$Y[, j], z$d, D, r$sp, r$b, light = TRUE)$data$fitted }
    S <- share_model(z$Y, z$d, z$grid); B <- c(list(additive = A), lapply(setNames(nm = c("improve", "inter")), function(w) total_model(rowSums(z$Y), z$d, w) * S))
    B <- lapply(B, function(b) { colnames(b) <- cs; stopifnot(is.finite(b), b >= 0, abs(sum(b) / sum(z$Y) - 1) < .1); b }); saveRDS(list(z = z, W = W, B = B), bf(z$ct, z$sx)); NULL
  }
  set <- function(ct, sx, w, i) {
    p <- readRDS(bf(ct, sx)); z <- p$z; B <- p$B[[w]]; set.seed(55000 + 1000 * match(w, worlds) + 20 * match(paste(ct, sx), paste(pops$country, pops$sex)) + 7919 * i); E <- draw_errors(p$W, z$d$year, z$d$age, 1)[, , 1]
    Y <- pmax(round(B + sqrt(B) * E), 0); z$Y <- Y[, colSums(Y) > 0]; setTimeLimit(elapsed = 300, transient = TRUE); m <- tryCatch(dyn_fit(z), error = function(e) conditionMessage(e)); setTimeLimit()
    o <- if (is.character(m)) data.table(country = ct, sex = sx, world = w, sim = i, centre = NA_integer_, note = m) else { m$V <- m$V * se_scale^2; cbind(dyn_scan(m)$sc[, .(country, sex, centre, H, H_se, crit)], world = w, sim = i, bad = m$bad, note = "") }; saveRDS(o, file.path(dir0, paste0(paste("set", ct, sx, w, i, sep = "_"), ".rds"))); NULL
  }
  t0 <- Sys.time(); mins <- function() round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1); cl <- cluster(c("src", "bf", "dir0", "worlds", "pops")); p <- pops[!file.exists(bf(country, sex))]; if (nrow(p)) invisible(parallel::clusterApplyLB(cl, lapply(seq_len(nrow(p)), function(j) latam_dyn_input(inp, p$country[j], p$sex[j])), back)); say("backgrounds, minutes:", mins())
  j <- CJ(sim = seq_len(n), world = worlds, k = seq_len(nrow(pops)), sorted = FALSE)[, `:=`(country = pops$country[k], sex = pops$sex[k])]; j <- j[!file.exists(file.path(dir0, paste0(paste("set", country, sex, world, sim, sep = "_"), ".rds")))]
  invisible(parallel::clusterMap(cl, set, j$country, j$sex, j$world, j$sim, .scheduling = "dynamic")); parallel::stopCluster(cl); say("data sets", nrow(j), "| minutes:", mins()); quit("no")
}

# ---- tables ---------------------------------------------------------------------------------
# the rule of 53, read from its file
for (e in parse("code/53_cohort_turns.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% c("turn_groups", "turn_stretches", "turn_part", "con_at", "w_at", "split_group", "split_swing", "widen")) eval(e)
mods <- lapply(readRDS(mod_file), widen); r1 <- function(x) round(100 * x, 1)
o <- lapply(names(mods), function(n) {
  m <- mods[[n]]; ver <- sub(" .*", "", n); z <- dyn_scan(m); id <- cbind(version = ver, z$id); g <- turn_groups(z$sc); st <- turn_stretches(g); P <- NULL
  if (nrow(g)) { A <- t(vapply(g$centre, function(c0) as.vector(con_at(m, c0) %*% m$UC), numeric(ncol(m$UC)))); g[, `:=`(strict_se = vapply(z$e[match(centre, z$cc)], function(e) e$se[[2]], 1), allcause = as.vector(A %*% m$all$b), allcause_se = sqrt(rowSums((A %*% m$all$V) * A)))]
    full <- function(p, what, a, b) cbind(id, data.table(what, from = a, to = b, cause = colnames(m$b), w = p$w, H = p$part, H_se = p$se)); P <- rbindlist(lapply(g$centre, function(c0) { p <- split_group(m, c0); full(p, ifelse(sum(p$part) < 0, "advantaged", "penalised"), c0, c0) }))
    if (!is.null(st)) { sw <- lapply(seq_len(nrow(st)), function(i) split_swing(m, st$low[i], st$high[i])); st[, `:=`(swing = vapply(sw, function(p) sum(p$part), 1), swing_se = vapply(sw, `[[`, 1, "total_se"))]; P <- rbind(P, rbindlist(lapply(seq_len(nrow(st)), function(i) full(sw[[i]], st$type[i], st$from[i], st$to[i])))) } }
  list(scan = cbind(version = ver, z$sc), groups = if (nrow(g)) cbind(id, g), stretches = if (!is.null(st)) cbind(id, st), causes = P)
}); f <- function(n) rbindlist(lapply(o, `[[`, n), fill = TRUE); scan <- f("scan"); G <- f("groups"); S <- f("stretches"); P <- f("causes")
nf <- list.files(dir0, "^set_", full.names = TRUE)
if (length(nf)) {
  N <- rbindlist(lapply(nf, readRDS), fill = TRUE); say("simulated sets", length(nf), "| failed", N[is.na(centre), .N]); N <- N[!is.na(centre)]
  big <- N[, { ok <- !centre %in% range(centre); hi <- H[ok & H - crit[1] * H_se > 0]; lo <- -H[ok & H + crit[1] * H_se < 0]; .(any = any(abs(H) > crit[1] * H_se), penalised = max(0, hi), advantaged = max(0, lo)) }, by = .(country, sex, world, sim)]
  Q <- big[, .(sets = .N, pct_any_false = round(100 * mean(any)), q95_pen = quantile(penalised, .95), q95_adv = quantile(advantaged, .95)), by = .(country, sex, world)]; fwrite(Q, "output/tables/latam_null.csv")
  q <- Q[, .(q_pen = max(q95_pen), q_adv = max(q95_adv)), by = .(country, sex)]; G <- q[G, on = .(country, sex)]; G[, `:=`(false95 = fifelse(sign > 0, q_pen, q_adv))][, firm := complete & abs(H) > false95][, c("q_pen", "q_adv") := NULL]; setcolorder(G, c("version", "country", "sex"))
  say("false groups in simulated deaths without cohort effects, % of sets, and 95 % quantile of the largest"); print(dcast(Q, country + sex ~ world, value.var = "pct_any_false")); print(q[, .(country, sex, pen = r1(q_pen), adv = r1(q_adv))])
}
for (n in c("scan", "groups", "stretches", "causes")) fwrite(list(scan = scan, groups = G, stretches = S, causes = P)[[n]], paste0("output/tables/latam_", n, ".csv"))
say("groups, main version"); print(G[version == "main", c(.(country = country, sex = sex, centre = centre, H = r1(H), lo = r1(H - crit * H_se), hi = r1(H + crit * H_se), strict = r1(strict), allcause = r1(allcause), complete = complete, shadow2 = shadow2), if ("firm" %in% names(G)) .(false95 = r1(false95), firm = firm))], nrows = 100)
top <- function(h, c, n = 4) { i <- order(-h)[1:n]; paste(c[i], r1(h[i]), collapse = ", ") }
say("first causes"); print(P[version == "main", .(total = r1(sum(H)), causes = top(if (what == "advantaged") -H else H, cause), against = cause[which.min(if (what == "advantaged") -H else H)]), by = .(country, sex, what, from, to)], nrows = 100)
# the same centre in every version of the data
V <- scan[G[version == "main", .(country, sex, centre, sign)], on = .(country, sex, centre)][, .(country, sex, centre, version, H)]; V <- dcast(V, country + sex + centre ~ version, value.var = "H"); fwrite(V, "output/tables/latam_versions.csv"); say("H at the same cohorts in every version"); print(V[, .(country, sex, centre, main = r1(main), hiv_apart = r1(hiv_apart), ill_spread = r1(ill_spread), from1990 = r1(from1990))], nrows = 100)

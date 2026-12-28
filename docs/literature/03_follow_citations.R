# Follow citations of the key papers in OpenAlex ------------------------------
#
# For each key paper: the works it cites and the works that cite it. When more
# than 200 cite it, only those with both "mortality" and "cohort" in the title
# or abstract are kept.
#
# Run from the project root. Finished papers are skipped; to share the work among
# n processes add "i n":
#   Rscript docs/literature/03_follow_citations.R [i n]
source("docs/literature/02_run_searches.R")

seeds <- c(
  "10.4054/mpidr-wp-2020-003", "10.4054/demres.2019.41.42",       # Acosta et al.
  "10.2139/ssrn.4239286",                                          # Villegas et al.
  "10.1016/j.insmatheco.2021.03.026",                              # cohort effects by cause, US
  "10.1016/j.insmatheco.2025.103194", "10.48550/arxiv.2603.00973", # Dirichlet models
  "10.1093/biostatistics/kxp037", "10.1177/1471082x16641796",
  "10.1007/s13524-018-0680-9", "10.1177/0049124119882451",
  "10.1146/annurev-soc-073018-022616", "10.2307/2531004", "10.1002/sim.2764",
  "10.1353/dem.0.0033", "10.1080/08898489509525409", "10.1353/dem.0.0000",
  "10.1017/s1357321700002762", "10.1073/pnas.2519179122", "10.1073/pnas.2519356123",
  "10.1186/s41118-026-00303-5", "10.1093/ije/dyag198",
  "10.1093/ije/dyx127", "10.1093/ije/dyy255", "10.1073/pnas.1518393112",
  "10.1093/ije/dyp360", "10.1186/s12963-021-00247-2", "10.1136/tc.3.3.242",
  "10.2105/ajph.87.5.770", "10.1093/ije/28.6.1141", "10.2307/2061766",
  # Second round, chosen after a check for expected papers (see README.md)
  "10.1111/j.1728-4457.2010.00334.x", "10.1257/aeri.20230588", "10.1073/pnas.1920391117",
  "10.1093/ije/dyi123", "10.1111/add.13614", "10.1007/s13385-022-00318-0",
  "10.1016/s2468-2667(19)30177-x", "10.1093/ije/dyz143", "10.1111/j.1728-4457.2006.00108.x",
  "10.1111/j.1728-4457.2013.00591.x", "10.1136/tobaccocontrol-2011-050294",
  "10.1016/j.ssresearch.2003.12.003", "10.3917/popu.1303.0539", "10.1016/j.lanepe.2026.101917",
  "10.1007/s10654-016-0198-z", "10.2307/3644718", "10.1146/annurev.so.21.080195.001115")

one <- function(doi) tryCatch(
  request(paste0("https://api.openalex.org/works/doi:", doi)) |>
    req_url_query(select = paste0(oa_fields, ",referenced_works")) |>
    retry() |> req_perform() |> resp_body_json(), error = function(e) NULL)

part <- as.integer(commandArgs(TRUE)); if (length(part) < 2) part <- c(1, 1)
done <- function(d) file.path(cache, paste0("cit_", gsub("[^a-z0-9]", "_", d), ".rds"))

for (d in seeds[seq_along(seeds) %% part[2] == part[1] %% part[2]]) {
  if (file.exists(done(d))) next
  w <- one(d)
  if (is.null(w)) { cat("not in OpenAlex:", d, "\n"); next }
  id <- sub(".*/", "", w$id)
  refs <- sub(".*/", "", unlist(w$referenced_works))
  back <- lapply(split(refs, ceiling(seq_along(refs) / 80)), function(v)
    oa_list(paste0("openalex:", paste(v, collapse = "|"))))
  fwd <- oa_list(paste0("cites:", id, if (w$cited_by_count > nmax)
    ",title_and_abstract.search:mortality AND cohort"))
  r <- rbind(cbind(link = "seed", oa_row(w)),
             if (length(refs)) cbind(link = "cited by seed", do.call(rbind, back)),
             if (NROW(fwd)) cbind(link = "cites seed", fwd))
  cat(d, "| refs", length(refs), "| cited by", w$cited_by_count, "kept", NROW(fwd), "|", substr(w$title, 1, 60), "\n")
  saveRDS(cbind(seed = d, r), done(d))
}
ready <- Filter(file.exists, done(seeds))
saveRDS(do.call(rbind, lapply(ready, readRDS)), file.path(cache, "citations.rds"))

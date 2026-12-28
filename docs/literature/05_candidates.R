# Candidate list from the hand-made selection ---------------------------------
#
# selection.txt gives, for each chosen work, its topic, reading priority, the
# start of its title and the reason. This script finds the record and writes
# docs/literature/candidates.csv, and stops if a title is missing or ambiguous.
#
# Run from the project root:  Rscript docs/literature/05_candidates.R
source("docs/literature/04_merge_records.R")
sel <- read.table("docs/literature/selection.txt", sep = "|", header = TRUE, quote = "",
                  encoding = "UTF-8", comment.char = "")
norm <- function(x) str_squish(str_replace_all(tolower(x), "[^\\p{L}0-9]+", " "))
nt <- norm(works$title)
pick <- vapply(norm(sel$title_start), function(p) {
  i <- which(startsWith(nt, p))
  if (length(i) > 1) i <- i[order(works$type[i] %in% c("preprint", "other", "dataset"), -coalesce(works$cited[i], 0))]
  if (length(i)) i[1] else NA_integer_
}, 1L)
if (anyNA(pick)) stop("not found:\n", paste(sel$title_start[is.na(pick)], collapse = "\n"))
if (anyDuplicated(works$id[pick])) stop("twice: ", paste(works$title[pick][duplicated(works$id[pick])], collapse = "; "))
names_of <- vapply(split(strings$topic, strings$id), `[`, "", 1)
w <- works[pick, ]
first <- str_remove(w$authors, ";.*")
cand <- data.frame(topic = sel$topic, topic_name = names_of[sel$topic], priority = sel$priority,
  first_author = first, year = w$year, title = w$title, journal = w$journal,
  doi = w$doi, cited_by = w$cited, why = sel$why,
  found_by = ifelse(w$n_search > 0, ifelse(w$n_seed > 0, "search and citations", "search"), "citations"),
  has_abstract = !is.na(w$abstract)) |> arrange(topic, priority, desc(year))
if (sys.nframe() == 0) {
  readr::write_excel_csv(cand, "docs/literature/candidates.csv", na = "")
  # The same list for Zotero (File > Import); topic and priority become tags
  ris <- unlist(lapply(seq_len(nrow(cand)), function(i) { r <- cand[i, ]; v <- works[match(r$title, works$title), ]
    c("TY  - JOUR", paste0("AU  - ", str_split(v$authors, "; ")[[1]]), paste0("TI  - ", r$title), paste0("PY  - ", r$year),
      if (!is.na(r$journal)) paste0("JO  - ", r$journal), if (!is.na(r$doi)) paste0("DO  - ", r$doi),
      paste0("KW  - ", c(paste(r$topic, r$topic_name), paste("priority", r$priority))), paste0("N1  - ", r$why), "ER  - ", "") }))
  writeLines(enc2utf8(ris), "docs/literature/candidates.ris", useBytes = TRUE)
  cat(nrow(cand), "candidates\n"); print(table(cand$topic, cand$priority)); print(table(cand$found_by)); cat("no abstract:", sum(!cand$has_abstract), " no doi:", sum(is.na(cand$doi)), "\n")
  print(cand[is.na(cand$doi) | is.na(cand$journal), c("topic","first_author","year","title")])
}

# Run the searches in PubMed and OpenAlex -------------------------------------
#
# Keeps at most 200 records per search and database, in order of relevance.
# Records go to data_inter/lit_cache/ (not in git: abstracts are copyrighted).
#
# Run from the project root, one database per call (they can run in parallel):
#   Rscript docs/literature/02_run_searches.R pubmed
#   Rscript docs/literature/02_run_searches.R openalex
suppressPackageStartupMessages({ library(httr2); library(xml2) })
source("docs/literature/01_search_strings.R")
cache <- "data_inter/lit_cache"
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
nmax <- 200
retry <- function(r) req_retry(r, max_tries = 6, backoff = function(i) 2 * i,
  is_transient = function(p) resp_status(p) %in% c(429, 500, 502, 503, 504))

or_na <- function(x) if (length(x) == 0 || is.null(x[[1]])) NA_character_ else as.character(x[[1]])

## OpenAlex stores abstracts as word positions
oa_abstract <- function(ix) {
  if (is.null(ix)) return(NA_character_)
  pos <- unlist(ix, use.names = FALSE)
  paste(rep(names(ix), lengths(ix))[order(pos)], collapse = " ")
}
oa_row <- function(w) data.frame(
  source = "openalex", key = sub(".*/", "", w$id),
  doi = tolower(sub("https://doi.org/", "", or_na(w$doi))), title = or_na(w$title),
  year = as.integer(or_na(w$publication_year)),
  authors = paste(vapply(head(w$authorships, 6), function(a) or_na(a$author$display_name), ""), collapse = "; "),
  journal = or_na(w$primary_location$source$display_name), type = or_na(w$type),
  cited = as.integer(or_na(w$cited_by_count)), abstract = oa_abstract(w$abstract_inverted_index))
oa_fields <- paste("id,doi,title,publication_year,authorships,primary_location,type",
                   "cited_by_count,abstract_inverted_index", sep = ",")
oa_list <- function(filter, n = nmax) {
  r <- request("https://api.openalex.org/works") |>
    req_url_query(filter = filter, `per-page` = n, select = oa_fields) |>
    retry() |> req_perform() |> resp_body_json()
  if (length(r$results)) do.call(rbind, lapply(r$results, oa_row))
}

eutils <- function(tool, ...) request(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/", tool, ".fcgi")) |>
  req_body_form(db = "pubmed", ...) |> retry() |> req_perform()
pm_list <- function(term) {
  ids <- unlist(resp_body_json(eutils("esearch", retmode = "json", retmax = nmax, sort = "relevance",
                                      term = term), check_type = FALSE)$esearchresult$idlist)
  Sys.sleep(0.4)
  if (!length(ids)) return(NULL)
  x <- read_xml(resp_body_raw(eutils("efetch", retmode = "xml", id = paste(ids, collapse = ","))))
  txt <- function(n, p) { v <- xml_text(xml_find_all(n, p)); if (length(v)) paste(v, collapse = " ") else NA }
  do.call(rbind, lapply(xml_find_all(x, "//PubmedArticle"), function(a) data.frame(
    source = "pubmed", key = txt(a, "./MedlineCitation/PMID"),
    doi = tolower(txt(a, "./PubmedData/ArticleIdList/ArticleId[@IdType='doi']")),
    title = txt(a, ".//ArticleTitle"),
    year = as.integer(substr(txt(a, "(.//JournalIssue/PubDate/Year | .//JournalIssue/PubDate/MedlineDate)[1]"), 1, 4)),
    authors = paste(head(xml_text(xml_find_all(a, ".//Author/LastName")), 6), collapse = "; "),
    journal = txt(a, ".//Journal/Title"), type = "article", cited = NA_integer_,
    abstract = txt(a, ".//Abstract/AbstractText"))))
}

if (sys.nframe() == 0) {
  db <- commandArgs(TRUE)[1]
  part <- function(id) file.path(cache, paste0(db, "_", id, ".rds"))
  out <- lapply(seq_len(nrow(strings)), function(i) {
    if (file.exists(part(strings$id[i]))) return(readRDS(part(strings$id[i])))  # resume
    r <- if (db == "pubmed") pm_list(strings$pubmed[i]) else
      oa_list(paste0("title_and_abstract.search:", strings$openalex[i]))
    Sys.sleep(0.4)
    cat(db, strings$id[i], NROW(r), "\n")
    if (NROW(r)) r <- cbind(search = strings$id[i], rank = seq_len(nrow(r)), r)
    saveRDS(r, part(strings$id[i]))
    r
  })
  saveRDS(do.call(rbind, out), file.path(cache, paste0("hits_", db, ".rds")))
}

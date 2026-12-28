# Reading list: the priority 1 papers, free or behind a login ------------------
#
# Asks OpenAlex for a free copy of each priority 1 paper in candidates.csv.
# "Free" is what OpenAlex reports; the links are not opened here.
#
# Run from the project root:  Rscript docs/literature/06_reading_list.R
# Writes docs/literature/reading_list.csv
source("docs/literature/02_run_searches.R")
cand <- readr::read_csv("docs/literature/candidates.csv", show_col_types = FALSE)
top <- cand[cand$priority == 1, ]
works <- readRDS(file.path(cache, "works.rds"))
# the version of the working paper without a DOI in the list
top$doi[grepl("^The boomer penalty", top$title) & is.na(top$doi)] <- "10.4054/mpidr-wp-2020-003"

look <- function(doi) {
  if (is.na(doi)) return(data.frame(oa = NA, oa_status = NA, free_link = NA))
  w <- tryCatch(request(paste0("https://api.openalex.org/works/doi:", doi)) |>
    req_url_query(select = "id,open_access,best_oa_location") |> retry() |>
    req_perform() |> resp_body_json(), error = function(e) NULL)
  b <- w$best_oa_location
  data.frame(oa = isTRUE(w$open_access$is_oa), oa_status = or_na(w$open_access$oa_status),
             free_link = if (!is.null(b$pdf_url)) b$pdf_url else or_na(b$landing_page_url))
}
top <- cbind(top[c("topic", "topic_name", "first_author", "year", "title", "journal", "doi", "why")],
             do.call(rbind, lapply(top$doi, look)))
# Corrections by hand: copies OpenAlex does not know, or gets wrong
fix <- function(start, get, link) { i <- startsWith(top$title, start); stopifnot(sum(i) == 1)
  top$get[i] <<- get; top$free_link[i] <<- link }
top$get <- ifelse(top$oa, "free", "login")
fix("La mortalité stagne", "free", "https://www.insee.fr/en/statistiques/4981416")
fix("Cause of death specific", "free", "https://www.macs.hw.ac.uk/~andrewc/papers/")  # postprint
fix("The Broad Decline", "check", "https://doi.org/10.1257/aeri.20230588")  # OpenAlex links only the appendix
top <- top[order(match(top$get, c("login", "check", "free")), top$topic), ]
readr::write_excel_csv(top, "docs/literature/reading_list.csv", na = "")
cat(sprintf("%-4s %-22s %s %-70s | %s %s | %s | %s\n", top$topic, top$first_author, top$year,
            substr(top$title, 1, 70), top$oa, top$oa_status, top$doi, top$free_link), sep = "")
print(table(top$get)); print(top[top$get != "free", c("first_author", "year", "doi", "get")], row.names = FALSE)

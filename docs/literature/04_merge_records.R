# Merge the records of all searches and rank them for screening ----------------
#
# Records are the same work if they share the DOI or the title (letters and
# digits only). The score only orders the reading of titles; it selects nothing:
#   +1 per search that finds the work, +1 per key paper linked to it (at most 5),
#   +2 if mortality, cohort and cause of death (or a main cause) are all named.
#
# Run from the project root:  Rscript docs/literature/04_merge_records.R
suppressPackageStartupMessages({ library(dplyr); library(stringr) })
source("docs/literature/01_search_strings.R")
cache <- "data_inter/lit_cache"
hits <- bind_rows(readRDS(file.path(cache, "hits_pubmed.rds")), readRDS(file.path(cache, "hits_openalex.rds")))
cit  <- readRDS(file.path(cache, "citations.rds"))
all <- bind_rows(hits, cit) |>
  filter(!is.na(title)) |>
  mutate(title = str_squish(str_remove_all(title, "<[^>]+>")), doi = na_if(doi, ""),
         tkey = str_remove_all(tolower(title), "[^a-z0-9]"))

# One id per work: join through the title first, then through the DOI
all <- all |> group_by(tkey) |> mutate(id = first(na.omit(doi), default = first(tkey))) |>
  group_by(doi) |> mutate(id = if (is.na(first(doi))) id else first(id)) |> ungroup()

has <- function(x, p) str_detect(coalesce(x, ""), regex(p, ignore_case = TRUE))
collapse <- function(x) paste(sort(unique(na.omit(x))), collapse = " ")
works <- all |> arrange(source != "openalex") |> group_by(id) |>
  summarise(title = first(title), year = suppressWarnings(min(year, na.rm = TRUE)),
            authors = first(na.omit(authors)), journal = first(na.omit(journal)),
            doi = first(na.omit(doi)), type = first(na.omit(type)),
            cited = suppressWarnings(max(cited, na.rm = TRUE)),
            searches = collapse(search), n_search = n_distinct(search, na.rm = TRUE),
            n_seed = n_distinct(seed, na.rm = TRUE), is_seed = any(link %in% "seed"),
            sources = collapse(source), abstract = first(na.omit(abstract)), .groups = "drop") |>
  mutate(cited = ifelse(is.finite(cited), cited, NA), txt = paste(title, abstract),
         on_topic = has(txt, "mortal|death|suicid") & has(txt, "cohort|generation|baby.?boom") &
           has(txt, "cause.of.death|causes of death|cause-specific|lung cancer|smoking|alcohol|drug|HIV|AIDS|cardiovasc|circulat|suicid"),
         score = n_search + pmin(n_seed, 5) + 2 * on_topic) |>
  arrange(desc(score), desc(cited))
saveRDS(works, file.path(cache, "works.rds"))
if (sys.nframe() == 0) {
  cat("records", nrow(all), "| works", nrow(works), "| from searches", sum(works$n_search > 0),
      "| only through citations", sum(works$n_search == 0), "| on topic", sum(works$on_topic), "\n")
  print(table(score = works$score))
}

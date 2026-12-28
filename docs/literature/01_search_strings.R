# Search strings of the literature review ----------------------------------------
#
# One definition of each search, written out in the syntax of PubMed, OpenAlex,
# Scopus and Web of Science, so that every database is asked the same thing.
#
# A search is a list of groups. Terms within a group are joined by OR, groups by
# AND. "*" is a wildcard; OpenAlex has none, but matches word stems by itself.
#
# Run from the project root:  Rscript docs/literature/01_search_strings.R
# Writes docs/literature/search_strings.csv (all databases) and search_strings.md
# (Scopus and Web of Science, to paste)

apc    <- c("age-period-cohort", "age period cohort", "cohort effect*")
cohort <- c(apc, "birth cohort*", "cohort analysis", "generational")
cod    <- c("cause of death", "causes of death", "cause-specific", "causes-of-death")
mort   <- c("mortality", "deaths", "death rate*")

searches <- list(
  # Strand A: method
  A1 = list(topic = "Closest rivals",
            what = "Cohort effects and causes of death in one model or split",
            groups = list(cod, apc, mort,
                          c("decompos*", "joint model*", "coherent", "multivariate",
                            "compositional", "Dirichlet", "multinomial", "common cohort",
                            "additive contribution*"))),
  A2 = list(topic = "Identification",
            what = "What age-period-cohort models can and cannot identify",
            groups = list(c("age-period-cohort", "age period cohort"),
                          c("identification problem", "identifiab*", "curvature*",
                            "intrinsic estimator", "second differences", "nonlinear effect*",
                            "linear dependency", "age-period-cohort-interaction"))),
  A3 = list(topic = "Causes and the total",
            what = "Making causes of death add up to all-cause mortality",
            groups = list(cod, mort,
                          c("compositional data", "coherent forecast*", "decomposition method*",
                            "penalized composite link", "smooth exponentials",
                            "continuous change", "Lee-Carter"))),
  A4 = list(topic = "Coding changes",
            what = "Breaks in cause-of-death series between ICD revisions",
            groups = list(c("ICD-10", "Tenth Revision"),
                          c("comparability ratio*", "bridge coding", "bridge-coding", "bridge coded",
                            "dual coding", "double coding", "comparability study",
                            "coding change*", "discontinuit*"),
                          c(cod, "mortality statistics"))),
  # Strand B: mortality context
  B1 = list(topic = "Cohort patterns",
            what = "Which cohorts did better or worse in all-cause mortality",
            groups = list(c("birth cohort*", "cohort effect*", "cohort mortality", "golden cohort",
                            "cohort life expectancy"),
                          c("all-cause mortality", "adult mortality", "mortality improvement*",
                            "life expectancy", "old-age mortality"),
                          c("stagnat*", "slowdown", "mortality improvement*", "golden cohort",
                            "inter-cohort", "intercohort", "high-income countries",
                            "developed countries", "cohort life expectancy"))),
  B2 = list(topic = "Post-war cohorts",
            what = "Mortality of baby-boom and post-war cohorts",
            groups = list(c("baby boom*", "babyboom*", "boomer*", "postwar cohort*",
                            "post-war cohort*", "postwar generation*", "post-war generation*"),
                          mort)),
  B3 = list(topic = "Country evidence",
            what = "Cohort effects by cause in the countries of the project",
            groups = list(apc, mort, cod,
                          c("Spain", "France", "Belgium", "Netherlands", "Italy", "United States",
                            "Canada", "United Kingdom", "England", "Australia", "Japan",
                            "Hungary", "Europe*"))),
  B4a = list(topic = "Smoking",
             what = "Lung cancer and smoking-attributable mortality by cohort",
             groups = list(c("lung cancer", "smoking-attributable", "smoking attributable",
                             "smoking epidemic", "tobacco-related"),
                           mort, cohort,
                           c("countries", "Europe*", "Spain", "France", "Belgium", "Netherlands",
                             "Italy", "United States", "women"))),
  B4b = list(topic = "Alcohol",
             what = "Alcohol-related mortality and liver cirrhosis by cohort",
             groups = list(c("alcohol-related", "alcohol-attributable", "alcohol attributable",
                             "alcohol-specific", "liver cirrhosis", "cirrhosis"),
                           mort, cohort)),
  B4c = list(topic = "Drugs",
             what = "Overdose and drug-related mortality by cohort",
             groups = list(c("overdose*", "drug-related", "opioid*", "heroin", "drug poisoning*",
                             "deaths of despair"),
                           mort, cohort)),
  B4d = list(topic = "HIV and hepatitis C",
             what = "HIV/AIDS and hepatitis C by cohort",
             groups = list(c("AIDS", "HIV", "hepatitis C"),
                           mort, c(apc, "birth cohort*"),
                           c("Europe*", "Spain", "Italy", "France", "United States", "Canada",
                             "Netherlands", "injecting drug", "injection drug", "drug users"))),
  B4e = list(topic = "Circulatory diseases",
             what = "Circulatory mortality by cohort and its slowdown",
             groups = list(c("cardiovascular", "circulatory", "ischaemic heart", "ischemic heart",
                             "coronary heart", "stroke"),
                           mort, apc,
                           c("countries", "Europe*", "Spain", "France", "Italy", "Netherlands",
                             "United States", "Canada", "stagnat*", "slowdown"))),
  B4f = list(topic = "Suicide",
             what = "Suicide by cohort",
             groups = list(c("suicide"), apc,
                           c("countries", "Europe*", "Spain", "France", "Belgium", "Italy",
                             "Netherlands", "United States", "Canada", "baby boom*"))),
  B5a = list(topic = "Cohort size",
             what = "Easterlin: cohort size and later mortality",
             groups = list(c("Easterlin", "relative cohort size", "cohort size", "birth cohort size"),
                           c("mortality", "suicide", "homicide", "life expectancy",
                             "cause of death"))),
  B5b = list(topic = "Early life",
             what = "War, famine and early-life conditions and adult mortality",
             groups = list(c("early-life conditions", "early life conditions", "famine",
                             "prenatal exposure", "wartime", "early-life exposure*"),
                           c("World War", "wartime", "post-war", "postwar", "hunger winter",
                             "civil war", "1940s"),
                           c("adult mortality", "later-life mortality", "mortality", "survival"),
                           c("cohort*"))),
  B5c = list(topic = "Diffusion and generations",
             what = "Smoking diffusion, education and generational identity",
             groups = list(c("smoking epidemic", "cigarette epidemic", "tobacco epidemic",
                             "smoking diffusion", "diffusion of smoking"),
                           c("stage*", "diffusion", "model"),
                           c("cohort*", "generation*"),
                           c("women", "gender", "sex", "education*", "countries"))),
  B6 = list(topic = "The baby boom",
            what = "Timing and size of the baby boom by country",
            groups = list(c("baby boom"),
                          c("fertility", "births", "marriage boom", "nuptiality"),
                          c("Europe*", "countries", "cross-national", "comparative",
                            "Western", "international")))
)

# Syntax ------------------------------------------------------------------------
quoted <- function(t) paste0('"', t, '"')
# OpenAlex needs a whole word where the other databases take a truncated one
whole <- c(decompos = "decomposition", identifiab = "identifiable", stagnat = "stagnation",
           discontinuit = "discontinuity")
full_word <- function(t) ifelse(t %in% names(whole), whole[t], t)
join <- function(groups, term) {
  g <- vapply(groups, function(x) paste0("(", paste(term(x), collapse = " OR "), ")"), "")
  paste(g, collapse = " AND ")
}
to_pubmed   <- function(g) join(g, function(t) paste0(quoted(t), "[tiab]"))
to_openalex <- function(g) join(g, function(t) quoted(full_word(sub("\\*$", "", t))))
to_scopus   <- function(g) paste0("TITLE-ABS-KEY(", join(g, quoted), ")")
to_wos      <- function(g) paste0("TS=(", join(g, quoted), ")")

strings <- do.call(rbind, lapply(names(searches), function(id) {
  s <- searches[[id]]
  data.frame(id = id, strand = substr(id, 1, 1), topic = s$topic, what = s$what,
             pubmed = to_pubmed(s$groups), openalex = to_openalex(s$groups),
             scopus = to_scopus(s$groups), wos = to_wos(s$groups))
}))

if (sys.nframe() == 0) {
  write.csv(strings, "docs/literature/search_strings.csv", row.names = FALSE)
  # Ready to paste in the two databases that need an institutional login
  md <- unlist(lapply(seq_len(nrow(strings)), function(i) { s <- strings[i, ]
    c(paste0("## ", s$id, " ", s$topic), "", s$what, "", "Scopus:", "```", s$scopus, "```", "Web of Science:", "```", s$wos, "```", "") }))
  writeLines(c("# Search strings for Scopus and Web of Science", "", md), "docs/literature/search_strings.md")
  cat(nrow(strings), "searches written\n")
}

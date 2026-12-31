# Literature review: searches, candidate list and reading table

Searches run on 28 December 2026. Two strands, one for each research question:

- **A, method:** closest rivals, identification, causes and the total, coding changes.
- **B, mortality context:** cohort patterns, post-war cohorts, country evidence, causes (smoking, alcohol, drugs, HIV and hepatitis C, circulatory diseases, suicide) and explanations (cohort size, early life, diffusion and generations, the baby boom).

## Files

| File | Content |
| --- | --- |
| `candidates.csv` | 133 candidate papers with topic, priority, reason and DOI |
| `candidates.ris` | The same list for Zotero (File > Import), with topic and priority as tags |
| `reading_list.csv` | The 31 papers to read in full (kept by decision of 28 December 2026), free or behind a login, with links |
| `reading_table.csv` | One row per paper to read: data, cohorts, method, findings by cause, explanation, what it means for us, and how it was read |
| `search_strings.md` | The 17 searches, ready to paste in Scopus and Web of Science |
| `search_strings.csv` | The same searches in the syntax of all four databases |
| `selection.txt` | The hand-made selection behind the candidate list; its reasons were written before reading |
| `01_` to `06_*.R` | Scripts that write the strings, run the searches, follow citations, merge, list, and look for free copies |

Priority 1: read in full. Priority 2: read the relevant parts. Priority 3: reserve.

## What was done

1. **Searches:** 17 in PubMed and OpenAlex, at most 200 records each, by relevance.
2. **Citations:** works cited by, and citing, 46 key papers in OpenAlex. For papers cited more than 200 times, only citing works that name both mortality and cohort were kept.
3. **Merging:** 9,070 records gave 6,319 different works.
4. **Selection:** by hand, from ranked lists of titles. Not every title was read, and only some abstracts. No paper was read in full in this step, so the reasons in the list are expectations, not findings.

## Limits

- **The searches alone miss important papers.** In a check with papers we expected to find, almost none of those recovered came from the searches; they came through citations. Many older records have no abstract to search. This is why citations were followed twice, and why Scopus and Web of Science still matter.
- **Google Scholar was not searched.** It blocks automated use. The searches below are for running by hand.
- **Thin topics:** early-life conditions, drug deaths in Europe outside the United Kingdom, and national studies of Belgium and the Netherlands. Work in French, Spanish, Italian and Dutch is probably under-represented.
- **Years** are the earliest on record, often of the online version. Check them before citing.

## Also read, not in the list

Neither of these two turned up in the databases used here:

- Villegas, Bajekal and Haberman (2023), On the decomposition of mortality models into causes of death, Living to 100 Symposium. Read for the refinement report.
- Cairns (2023), [The common cohort effect model for cause of death data](https://www.macs.hw.ac.uk/~andrewc/papers/), working paper. Main text read.

Read as background, with a row in the reading table:

- Murphy (2009), [The 'golden generations' in historical context](https://doi.org/10.1017/s1357321700005559).
- Murphy and Richards (2010), Detecting year-of-birth mortality patterns with limited data, letter and reply, JRSS A 173(4):915-924.
- MacMinn and Weber (2009), Select birth cohorts, discussion paper 2009-03, University of Munich.

## Reading so far (31 December 2026)

- **Main text read:** 22 of the 31 papers, and Cairns (2023). Figures and supplements were not seen, except the supplement of Muszyńska-Spielauer (2026). For Reynolds (2025) we read the 2019 job market version.
- **Read in an earlier session:** Graziani and Nigri (2026), and Villegas et al. (2023, symposium paper).
- **Not read, no copy yet:** 8. Several are free, but the publishers block automatic downloads, so they have to be opened by hand.

## Google Scholar searches to run by hand

- [Cohort effects by cause of death, since 2022](https://scholar.google.com/scholar?q=%22cohort+effects%22+%22causes+of+death%22+mortality+decomposition+%22age-period-cohort%22&as_ylo=2022)
- [Works on the common cohort effect model](https://scholar.google.com/scholar?q=%22common+cohort+effect%22+mortality+%22cause+of+death%22)
- [Works that mention the boomer penalty](https://scholar.google.com/scholar?q=%22boomer+penalty%22+mortality)
- [Belgium and the Netherlands](https://scholar.google.com/scholar?q=%22birth+cohort%22+mortality+%22causes+of+death%22+Belgium+OR+Netherlands+%22baby+boom%22)
- [Spain, in Spanish](https://scholar.google.com/scholar?q=mortalidad+generaciones+%22efecto+cohorte%22+%22causas+de+muerte%22+Espa%C3%B1a)
- [France, in French](https://scholar.google.com/scholar?q=mortalit%C3%A9+g%C3%A9n%C3%A9rations+%22baby-boom%22+%22causes+de+d%C3%A9c%C3%A8s%22+%22effet+de+g%C3%A9n%C3%A9ration%22)
- [Italy, in Italian](https://scholar.google.com/scholar?q=mortalit%C3%A0+%22effetto+coorte%22+%22cause+di+morte%22+Italia)

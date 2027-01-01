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
- Drugs: Miech et al. (2011), [accidental poisoning in the United States](https://doi.org/10.1111/j.1360-0443.2010.03332.x); Huang et al. (2018), [prescription opioids and heroin](https://doi.org/10.2105/AJPH.2017.304142), with the [letter by Sauer et al.](https://doi.org/10.2105/AJPH.2018.304671); Parkinson et al. (2018), [Scotland](https://doi.org/10.1186/s12889-018-5267-2).
- Chauvel et al. (2016), [suicide in 25 countries](https://doi.org/10.1371/journal.pone.0158538).
- Kraus et al. (2015), [alcohol in six European countries](https://doi.org/10.1111/add.12989).
- Deaths of despair: Case and Deaton ([2015](https://doi.org/10.1073/pnas.1518393112), [2017](https://doi.org/10.1353/eca.2017.0005)); the critics Gelman and Auerbach (2016), [age adjustment](https://doi.org/10.1073/pnas.1523465113), Masters et al. (2017), [trends of the three causes](https://doi.org/10.1080/19485565.2016.1248892), and Tilstra et al. (2021), [White and Black Americans](https://doi.org/10.1093/aje/kwab088); Dowd et al. (2023), [United States, Canada and the UK](https://doi.org/10.1136/bmjopen-2022-069905).
- Latin America, read in part: Palloni and Souza (2013), [early life and later mortality](https://doi.org/10.4054/DemRes.2013.29.21); Alvarez et al. (2020), [20 countries by cause](https://doi.org/10.1080/00324728.2019.1614651); Calazans and Queiroz (2020), [adult mortality in 10 countries](https://doi.org/10.26633/RPSP.2020.1).
- Latin America, main text read (figures not seen): Verhulst et al. (2019), [cohorts in 18 countries](https://doi.org/10.4054/DemRes.2019.40.41); Díaz et al. (2018), [mortality models for Colombia](https://doi.org/10.1186/s41118-018-0038-6); Santos et al. (2018), [heart attack in Brazil](https://doi.org/10.1590/1413-81232018235.16092016); Souza et al. (2012), [lung cancer in Brazil](https://doi.org/10.1590/S0102-311X2012000100003); Andrade et al. (2022), [homicide in São Paulo](https://doi.org/10.1590/0102-311X00254220); Borges et al. (2019), [homicide in the Northeast and Southeast of Brazil](https://doi.org/10.1590/0102-311X00008719), with its cohort figures; Franco-Marina et al. (2009), [breast cancer in Mexico](https://doi.org/10.1590/S0036-36342009000800005); Díaz et al. (2020), [stomach cancer in Argentina and Chile](https://doi.org/10.1038/s41598-020-58539-w). Found on 31 December 2026 with PubMed searches by country; SciELO was not searched directly.
- Vallin and Meslé (2004), [the cardiovascular revolution](https://doi.org/10.4054/DemRes.2004.S2.2), read in part.

## Reading so far (1 January 2027)

- **Main text read:** 26 of the 31 papers, and Cairns (2023). Figures and supplements were not seen, except the supplement of Muszyńska-Spielauer (2026). For Reynolds (2025) we read the 2019 job market version.
- **Read in an earlier session:** Graziani and Nigri (2026), and Villegas et al. (2023, symposium paper).
- **Not read, no copy yet:** 4. Several are free, but the publishers block automatic downloads, so they have to be opened by hand.

## Google Scholar searches to run by hand

- [Cohort effects by cause of death, since 2022](https://scholar.google.com/scholar?q=%22cohort+effects%22+%22causes+of+death%22+mortality+decomposition+%22age-period-cohort%22&as_ylo=2022)
- [Works on the common cohort effect model](https://scholar.google.com/scholar?q=%22common+cohort+effect%22+mortality+%22cause+of+death%22)
- [Works that mention the boomer penalty](https://scholar.google.com/scholar?q=%22boomer+penalty%22+mortality)
- [Belgium and the Netherlands](https://scholar.google.com/scholar?q=%22birth+cohort%22+mortality+%22causes+of+death%22+Belgium+OR+Netherlands+%22baby+boom%22)
- [Spain, in Spanish](https://scholar.google.com/scholar?q=mortalidad+generaciones+%22efecto+cohorte%22+%22causas+de+muerte%22+Espa%C3%B1a)
- [France, in French](https://scholar.google.com/scholar?q=mortalit%C3%A9+g%C3%A9n%C3%A9rations+%22baby-boom%22+%22causes+de+d%C3%A9c%C3%A8s%22+%22effet+de+g%C3%A9n%C3%A9ration%22)
- [Italy, in Italian](https://scholar.google.com/scholar?q=mortalit%C3%A0+%22effetto+coorte%22+%22cause+di+morte%22+Italia)

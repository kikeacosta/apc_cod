# The H method: cohort effects split by cause of death

Kike Acosta · 24 December 2026, updated 1 January 2027

**H measures how far the mortality of a group of birth cohorts lies above or below what their neighbours suggest, averaged over causes of death with the same weights for every cohort.** Because the weights are fixed, H splits exactly into causes. It also does not depend on whether each cause’s linear trend is called a period trend or a cohort trend, which no data can tell. A stricter version, **strict H**, goes beside it: it also leaves out the quadratic trend over cohorts, which can come from mortality changing faster at some ages than at others.

**Advantaged and penalised cohorts are selected in each population with one rule, and both count equally.** H is computed for every group of nine consecutive cohorts. The groups where it is clearly lowest are advantaged, and those where it is clearly highest are penalised. The main result is the change between them: a **fall** when relative mortality improves from one group to the next, and a **rise** when it worsens. In US men H falls by 5.6 points (95% interval 2.1 to 9.1) to the cohorts of 1941–1949, and then rises by 11.6 (7.7 to 15.5) to those of 1953–1961. The 22 populations of 11 high-income countries have 18 falls and 21 rises. Seven Latin American countries are analysed apart, as a second cluster.

The worked example of this document uses fixed cohorts, 1946–1964, because the tests of the method were run on them. For US men, H of these cohorts is +6.8 (95% interval 5.0 to 8.5). Averaged over causes of death, their mortality is about 7.0% above the line between the cohorts born before and after them. Drug overdose adds 2.4 of those points and HIV/AIDS 2.1, and circulatory diseases take 2.8 away. Strict H is +8.3 (6.7 to 10.0). The most cautious test, strict H with different speeds by age, still gives +6.6 (5.5 to 7.7); it uses 16 causes, where H is +6.7 and strict H +8.3.

## H in brief

1. **Model each cause.** Fit an age-period-cohort (APC) model to the deaths from each cause.
2. **Measure the bend.** For each cause, compare a group of cohorts with the straight line between the groups born before and after it, such as 1946–1964 with 1925–1943 and 1967–1985. This gives the effect of the cause, Δ (delta).
3. **Average with fixed weights.** Weight each effect by w, the cause’s share of deaths in the cohorts compared: half from the cohorts studied and a quarter from each neighbouring group.
4. **Read the split.** The contribution of each cause is its weight times its effect, and the contributions add up to H.
5. **Put strict H beside it.** Repeat the comparison without the quadratic trend over cohorts.
6. **Select the cohorts.** Do this for every group of nine cohorts in a population. Study the groups where H is clearly lowest and clearly highest, and the change between them.

```math
H \;=\; \sum_k w_k\,\Delta_k ,\qquad \sum_k w_k = 1
```

**A useful analogy is a price index.** A price index follows the cost of a fixed basket of goods, so it moves only when prices move, not when people buy different things. In H the goods are causes of death, the basket is their fixed weights, and the prices are the cohort effects. H changes only when cohort effects change, not when the mix of causes does.

### How to read a value

| H for US men born in 1946–1964 is +6.8 | Correct? | Why |
| --- | --- | --- |
| Averaged over causes, mortality is about 7.0% above the line between neighbouring cohorts | Yes | exp(0.068) = 1.070, a weighted geometric mean of the cause ratios |
| HIV/AIDS contributes 2.1 of the 6.8 points | Yes | Contributions add up exactly |
| These cohorts had 7.0% more deaths from all causes | No | That is a ratio of deaths, which G measures, not H |
| HIV/AIDS explains 32% of the penalty | Avoid | Some causes are negative, so the positive shares add up to more than 100% |
| Every cohort born in 1946–1964 has this excess | No | H is the mean of 19 cohorts |

Values are in log points × 100 throughout. They are close to percentages when small: +6.8 is a factor of 1.070, but +85 is a factor of 2.34.

## Which cohorts are compared, and where they are observed

The results use the advantaged and the penalised cohorts of each population, selected as explained after strict H. To explain and test the method, the document uses one fixed example: cohorts 1946–1964, compared with 19 cohorts on each side, 1925–1943 and 1967–1985. The centres of the three groups (1934, 1955, 1976) are 21 years apart, which matters in step 2.

Deaths come from the WHO Mortality Database and population from WPP 2024: ages 20–79 in five-year groups, single years 1979–2019 (some countries start later). An age group is placed at its middle, so 20–24 counts as 22. Birth cohort is year minus that age, so it is right only to within two or three years.

![Lexis diagram of years 1979-2019 and ages 20-80 with three diagonal bands of cohorts, and bars of the ages at which each group is observed: 35 to 80, 20 to 74 and 20 to 53](../figures/Hdoc_lexis.png)

**Figure 1. The three groups of cohorts of the worked example in the data window.** Each cohort moves up a diagonal as it ages. The ages are those seen for at least one cohort of the group.

The groups are seen at different ages. Their raw death rates therefore cannot be compared directly. The model in step 1 makes them comparable, and it does so by assuming that the effect of a cohort, and that of a year, is the same at every age.

## Step 1. One model per cause

For each cause k, the death rate m at age a in year p is a product of an age pattern, a trend, period effects and cohort effects. In logs these add up:

```math
\log m_k(a,p) \;=\; A_k(a) \;+\; d_k\,(p-\bar p) \;+\; P_k(p) \;+\; C_k(c) \;+\; S_k(a,p), \qquad c = p-a
```

| Term | What it captures | Example |
| --- | --- | --- |
| A(a) | Age pattern, one level per age group | Lung cancer rises steeply with age |
| d | Average yearly change, the long-term trend | Circulatory mortality falls every year |
| P(p) | Period bends: years above or below the trend, at all ages | HIV/AIDS peaks in the mid-1990s |
| C(c) | **Cohort bends: cohorts above or below the trend, at all ages** | Overdose is high in the 1950s cohorts |
| S(a,p) | A jump in the year the country starts using ICD-10, varying with age | Deaths that move between causes when the coding changes |

P and C contain no straight line. All of the linear change sits in d, and step 2 explains why.

**Why cause by cause, and not all deaths together?** Because the log of a sum is not the sum of the logs. When causes change at different speeds, the mix of causes shifts, and the all-cause rate bends even if no single cause has a cohort effect. An all-cause model can read that bend as a cohort effect. On deaths simulated from the model above, cause by cause and with no cohort effect at all, it reported −3.8 on average over six populations, against −0.1 for H.

## Step 2. Keep only what the data can tell: the bend

**The slope of a cohort effect cannot be known, but its bend can, as long as the model of step 1 holds.** Cohort is year minus age, so for any number λ (lambda):

```math
\lambda\,(c - p + a) \;=\; 0
```

This zero can be added to the model of any cause. It tilts the cohort curve by λ per year and tilts age and period to compensate, and every fitted death rate stays the same. If mortality from a cause falls 2% a year, no data can say whether each year is better than the last or each cohort is better than the one before.

So we use a comparison that ignores tilts: the mean of the cohorts studied minus the average of the two neighbouring means. In the worked example:

```math
\Delta_k \;=\; \overline{C_k}\,(1946\text{–}1964) \;-\; \tfrac12\Big[\,\overline{C_k}\,(1925\text{–}1943) + \overline{C_k}\,(1967\text{–}1985)\Big]
```

For any straight line α + λc this is exactly zero, because 1955 lies halfway between 1934 and 1976:

```math
(\alpha + 1955\,\lambda) - \tfrac12\big[(\alpha + 1934\,\lambda) + (\alpha + 1976\,\lambda)\big] \;=\; 0
```

![Three panels with the cohort curve of lung cancer for Spanish men tilted by different slopes; the height of cohorts 1946-1964 above the line between their neighbours is 56.9 in each](../figures/Hdoc_lines.png)

**Figure 2. Three cohort curves that fit the same deaths equally well: lung cancer, Spanish men.** From left to right, the cohort curve is tilted by −2, 0 and +2 log points a year. Dots are the means of the three groups. The red line is Δ, the height of the boom cohorts above the line between their neighbours, and it is the same in all three.

The three curves tell different stories about which cohorts did best, and the data cannot choose between them. All three agree that cohorts 1946–1964 stand 56.9 log points above the line, a factor of 1.77.

**What this comparison cannot see.** A cause that gets steadily worse from cohort to cohort has Δ = 0. And Δ depends on the neighbours: a value of zero means “in line with them”, not “no disadvantage”.

**When the bend can mislead.** Step 1 assumes that a year changes mortality by the same factor at every age. If mortality falls faster at some ages than at others, the model lacks a term in age × year. That term contains a quadratic trend over cohorts, because c = p − a:

```math
a\,p \;=\; \tfrac12\,\big(a^2 + p^2 - c^2\big)
```

The first two parts go to age and period, and the third goes to the cohort curve. Step 2 does not cancel it: the comparison of c² is 1955² − ½(1934² + 1976²) = −441, not zero. Strict H, explained after step 4, leaves it out.

## Step 3. Average the causes with the same weights for every cohort

**This is the step that makes H different.** The weight of a cause is half its share of the deaths of the cohorts studied, here 1946–1964, plus a quarter of its share in each neighbouring group, and every cohort gets that same weight:

```math
H(c) \;=\; \sum_k w_k\, C_k(c), \qquad w_k \;=\; \tfrac12\, s_k(1946\text{–}1964) \;+\; \tfrac14\,\big[\, s_k(1925\text{–}1943) + s_k(1967\text{–}1985) \,\big]
```

Here sₖ is the share of cause k in all deaths of a group. H(c) is a curve over cohorts. The single number H applies the comparison of step 2 to it, which is the same as averaging the effects Δ.

**Why the weights come from all three groups.** Both sides of the comparison count equally: half of the weight comes from the boom cohorts and half from their neighbours. If the two sides swap roles, H only changes its sign, so a penalty and an advantage are measured in the same way. With the weights of one side alone, its size would change too. A Törnqvist price index averages two baskets for the same reason. H is also the exact mean of two versions: one with the weights of cohorts 1946–1964 alone, which was the main version until 26 December 2026 (+7.4 for US men), and one with the weights of their neighbours alone (+6.2).

**Why fixed weights matter.** The cohort curve of each cause hides its own unknown tilt. With fixed weights, the tilts add up to one straight line, which the comparison removes. With weights that change from cohort to cohort, they add up to a curve, and part of an unknowable quantity leaks into the result.

```math
\underbrace{\sum_k w_k\,(\alpha_k+\lambda_k c)}_{\text{fixed weights: a straight line, removed}} \qquad\text{but}\qquad \underbrace{\sum_k w_k(c)\,(\alpha_k+\lambda_k c)}_{\text{changing weights: a curve, stays}}
```

### A small example with two causes

Causes A and B have no cohort bend at all, so the right answer is zero. Suppose the trend of A, −2 a year, is placed in cohorts. That is allowed, since the data cannot object.

|  | Cohort 1934 | Cohort 1955 | Cohort 1976 | Boom minus neighbours |
| --- | --- | --- | --- | --- |
| Effect of cause A | +42 | 0 | −42 | 0 |
| Effect of cause B | 0 | 0 | 0 | 0 |
| **Fixed weights** (A is 50% in every cohort) | +21 | 0 | −21 | **0** |
| **Changing weights** (A is 75%, 50%, 25%) | +31.5 | 0 | −10.5 | **−10.5** |

In the last row, 0 − ½(31.5 − 10.5) = −10.5: a deficit made of nothing. Had the trend of A been +2, the same sum would give +10.5, an equally false penalty. With the trend left in period it gives 0. All three describe the same deaths.

![Two rows: with fixed weights the average effect is a straight line and the contrast is 0; with weights that change over cohorts it is a curve and the contrast is minus 10.5](../figures/Hdoc_weights.png)

**Figure 3. The same example over all cohorts.** Top: fixed weights keep the average straight. Bottom: changing weights bend it.

## Step 4. Split the total into causes

**The contribution of a cause is its weight times its effect,** and the contributions add up to H with nothing left over. For US men, with 35 causes (sums of rounded values can differ by 0.1):

| Cause | Weight, w | Effect, Δ | Contribution, w × Δ |
| --- | --- | --- | --- |
| HIV/AIDS | 2.5% | +85.1 | +2.1 |
| Drug overdose | 4.0% | +60.4 | +2.4 |
| Other infectious | 2.1% | +38.1 | +0.8 |
| Lung cancer | 6.3% | +13.3 | +0.8 |
| Circulatory diseases | 25.7% | −11.1 | −2.8 |
| The other 30 causes | 59.3% | +5.7 | +3.4 |
| **Total** | **100%** | **+6.8** | **+6.8** |

![Nine small panels with the weighted cohort curve of each cause group for US men, and below them their sum H(c), where cohorts 1946-1964 stand 6.8 points above the line between their neighbours](../figures/Hdoc_buildup.png)

**Figure 4. From causes to H, US men.** Top: the cohort curve of each cause group times its weight, on one scale. Bottom: their sum, H(c). Dots are group means.

![Bars for US and Spanish men whose width is the weight of a cause and whose height is its effect; the area is the contribution to H](../figures/Hdoc_skyline.png)

**Figure 5. A contribution is an area: weight (width) times effect (height).** The areas add up to H, and H is also the mean height.

The areas show why the two countries differ:

- **US men: small causes with large effects.** Drug overdose has 4.0% of the weight and adds 2.4, and HIV/AIDS has 2.5% and adds 2.1. No other group adds as much, and the two are too close to say which is larger. Circulatory diseases and diabetes, with 28.5% of the weight, pull the total down by 3.1.
- **Spanish men (H = +22.2): a common cause with a large effect.** Lung cancer has 10.1% of the weight and an effect of +56.9, so it alone adds 5.7. No group lowers the total.

Report contributions in points, with the negative ones shown.

## Strict H: the same comparison without the quadratic trend

**Strict H takes any quadratic trend over cohorts out of H.** Such a trend may be a cohort effect, but it may also come from mortality changing at different speeds by age (step 2). Redondo Lourés and Cairns (2021) also show cohort effects by cause without their linear and quadratic trends.

**Why it is needed.** Suppose no cause has a cohort effect, but mortality falls 2% a year at age 30, not at all at age 70, and along a straight line in between. The change then contains the term 0.0005 × age × year, which equals −0.00025 c² plus terms of age and of year. The comparison of c² is −441, so H reports −0.00025 × (−441) = 0.110, or +11.0 points, that are not there. Strict H reports 0. If mortality fell faster at older ages instead, H would report an equally false deficit.

**How it is computed.** Fit a quadratic curve b₀ + b₁c + bc² to H(c) by least squares, over cohorts 1915–1995. The comparison of that curve is −441 b, and strict H takes it away:

```math
H_{\text{strict}} \;=\; H + 441\,b \;=\; \sum_k w_k\,\big(\Delta_k + 441\,b_k\big)
```

Here bₖ is the same coefficient for the curve C(c) of cause k. So strict H also splits exactly into causes, with the same weights.

| Case | H | Strict H |
| --- | --- | --- |
| No cohort effect, change at different speeds by age (example above) | +11.0 | 0.0 |
| Planted effect, a bump that is the same in every cause | +6.8 | +5.0 |
| US men | +6.8 (5.0 to 8.5) | +8.3 (6.7 to 10.0) |
| Spanish men | +22.2 (19.7 to 24.8) | +10.2 (7.9 to 12.4) |

**Strict H is a check, not the true value.** A real bump also looks partly quadratic, so a planted effect of 6.8 comes out as 5.0. H may count a part that is false, and strict H may drop a part that is real. H stays the main measure, and strict H goes beside it.

For US men the quadratic trend lowers H, so strict H is larger. For Spanish men it makes up about half of H. The leading causes stay the same: drug overdose in US men (+2.3) and lung cancer in Spanish men (+3.0).

**For US men, too, H is the number to report first.** The result of the most cautious test goes beside it: strict H with different speeds by age, described below, gives +6.6 (5.5 to 7.7). That test uses 16 causes, where H is +6.7 and strict H +8.3. Two warnings go with H for US men: it is no larger than the largest false penalty in our tests (+6.7 against +10.6), and its size depends on the method.

## Selecting the advantaged and the penalised cohorts of each population

**Both sides get the same treatment.** Some studies look at penalised cohorts, others at “golden” ones. Both are relative: a group is only advantaged or penalised against its neighbours, so one side alone hides the other. If the curve of H is turned upside down, the rule below selects the same groups with the opposite sign.

**Countries have different cohort effects, so the cohorts to study are chosen case by case.** Cohorts 1946–1964 are the baby boom of the United States. Elsewhere the penalty can fall on other cohorts, and a fixed group would dilute or miss it. The selection uses 42 causes (15 in Latin America) and this rule:

1. **Keep cohorts seen in at least four age groups.** This drops the corners of the data window, where a cohort has very few observations. Cohorts 1917–1982 remain in most countries.
2. **Compute H for every group of nine consecutive cohorts,** against the nine on each side and with the weights of step 3. Groups can be centred on cohorts 1930 to 1969.
3. **Allow for the search.** The 95% band around H holds for all the groups of a population at once, so it is wider than an interval for a single group. Standard errors here are multiplied by 1.25, because simulations showed that they were too small (see below).
4. **Select the lows and the highs.** Where the band stays below zero over consecutive groups, the group with the lowest H is advantaged. Where it stays above zero, the group with the highest H is penalised. A population can have more than one of each, or none.
5. **Mark incomplete groups.** If the low or the high is the first or last group that can be computed, the true one may lie outside the data.
6. **Add the error in the population.** The band of rule 3 has only the noise of deaths. If the population of a cohort is estimated too small, its mortality looks too high in every cause, and H reads that as a cohort effect. We compare WPP with the population that each country reported to WHO (Colombia: its statistics office) and compute the H that the difference would produce alone. Two sources can agree and both be wrong, so the error is at least the median of the cluster of countries. The bands and intervals reported below include it. It does not change which cohorts are selected.

**HIV/AIDS gets one more term here.** The epidemic hit some ages in some years, and then ended. The model of HIV/AIDS therefore has an age-by-year interaction that is zero from 2002 on, next to a cohort effect that lasts. Without it, the model gives part of the epidemic to the cohorts that were young at the time. The term changes H by at most 0.9 points, in Italian men (+8.1 to +7.3).

### Falls and rises

**The change between two selected groups of opposite sign is the main result.** A fall goes from penalised to advantaged cohorts, so relative mortality improves. A rise goes from advantaged to penalised cohorts, so it worsens. For a rise from an advantaged group A to a penalised group P:

```math
\text{rise} \;=\; \sum_k \tfrac12\big(w_k^{A} + w_k^{P}\big)\,\big(\Delta_k^{P} - \Delta_k^{A}\big)
```

A fall from P to A is the same expression, so both sizes are positive. The weights are the same at both ends: the mean of those of the two groups. Linear trends therefore cancel and causes add up, as in H. The size is close to the difference between the two values of H, but not equal to it, because each of those uses its own weights.

**The change avoids choosing which side is the unusual one.** H is relative, so one unusual group leaves a shadow. If a single group of nine cohorts had 10 points more mortality, its H would be +10, and the groups beside it would show −5, a false advantage. The data cannot say which of two groups is the unusual one. In the high-income countries, 20 of the 23 advantaged groups are small enough to be the shadow of the penalties around them, against 4 of the 38 penalised groups. The size of a fall or a rise still includes any shadow.

### The selected cohorts in the high-income countries

**The countries are analysed in two clusters.** This part covers 11 high-income countries, 22 populations: nine Western countries, Hungary and Japan. Seven Latin American countries come after the tests, because their epidemiological history is different and the size of their cohorts is less certain.

**Relative mortality turns at similar cohorts almost everywhere.** All 22 populations have an advantaged group. Its centre lies between cohorts 1937 and 1950. In 21 populations a penalised post-war group follows, centred on cohorts 1952 to 1969.

**Post-war penalties appear in 21 of 22 populations.** In UK women the band includes zero even with the noise of deaths only: +2.3 (−0.2 to 4.7) for cohorts 1962–1970. The complete peaks run from cohorts 1948–1956 to 1961–1969, and in UK and Australian men they reach the limit of the data.

![Curves of H by birth cohort in the 22 populations of the high-income countries; blue points mark the advantaged groups, mostly born around 1940-1950, and red points the penalised ones, mostly born around 1930 and in the 1950s and 1960s](../figures/turns_scan_west.png)

**Figure 6. H of every group of nine cohorts, by population.** Dark grey: 95% band for the whole curve, with the noise of deaths only; it selects the groups. Light grey: with the error in the population too. † The light band includes zero. Blue: advantaged groups. Red: penalised groups. Hollow: at the limit of the data. Dashed line: falls. Thick line: rises.

| Population | Fall starts at | Size of the fall | Advantaged cohorts | Size of the rise | Penalised post-war cohorts |
| --- | --- | --- | --- | --- | --- |
| Hungarian men | – | – | 1939–1947 | 20.3 (17.3 to 23.3) | 1955–1963 |
| Hungarian women | 1926–1934\* | 5.2 (2.4 to 8.1) | 1939–1947 | 18.6 (15.7 to 21.6) | 1955–1963 |
| Spanish men | – | – | 1939–1947 | 17.3 (14.4 to 20.1) | 1960–1968 |
| Spanish women | 1927–1935\* | 7.4 (4.4 to 10.4) | 1940–1948 | 14.6 (11.9 to 17.3) | 1959–1967 |
| French men | 1926–1934\* | 8.2 (3.7 to 12.6) | 1937–1945 | 14.2 (10.2 to 18.2) | 1953–1961 |
| Belgian men | – | – | 1933–1941 | 12.1 (9.7 to 14.5) | 1951–1959 |
| Japanese men | 1928–1936 | 12.9 (7.9 to 17.8) | 1938–1946 | 11.6 (6.4 to 16.8) | 1948–1956 |
| US men | 1926–1934\* | 5.6 (2.1 to 9.1) | 1941–1949 | 11.6 (7.7 to 15.5) | 1953–1961 |
| US women | 1926–1934\* | 7.9 (5.7 to 10.1) | 1944–1952 | 10.3 (7.6 to 12.9) | 1957–1965 |
| Dutch women | 1926–1934\* | 6.2 (3.6 to 8.8) | 1936–1944 | 10.1 (7.6 to 12.6) | 1952–1960 |
| Australian men | 1926–1934\* | 9.9 (7.6 to 12.3) | 1943–1951 | 9.9 (7.3 to 12.5) | 1965–1973\* |
| Belgian women | – | – | 1933–1941 | 9.8 (7.5 to 12.1) | 1951–1959 |
| UK men | 1926–1934\* | 3.5 (−4.3 to 11.2)† | 1943–1951 | 9.4 (1.8 to 17.1) | 1965–1973\* |
| French women | – | – | 1937–1945 | 9.2 (6.4 to 12.0) | 1956–1964 |
| Japanese women | 1929–1937 | 6.7 (2.1 to 11.3) | 1939–1947 | 7.6 (2.9 to 12.3) | 1949–1957 |
| Italian men | 1926–1934\* | 8.8 (6.2 to 11.5) | 1936–1944 | 7.2 (4.6 to 9.7) | 1959–1967 |
| Canadian men | 1926–1934\* | 6.0 (3.5 to 8.5) | 1940–1948 | 6.7 (4.1 to 9.2) | 1953–1961 |
| Australian women | 1926–1934\* | 7.3 (5.2 to 9.5) | 1946–1954 | 5.8 (3.2 to 8.3) | 1961–1969 |
| Canadian women | 1926–1934\* | 4.1 (1.9 to 6.2) | 1944–1952 | 5.6 (3.0 to 8.2) | 1955–1963 |
| Italian women | 1926–1934\* | 4.5 (1.9 to 7.2) | 1935–1943 | 5.5 (2.9 to 8.2) | 1958–1966 |
| Dutch men | 1926–1934\* | 5.4 (2.9 to 7.9) | 1937–1945 | 5.4 (2.9 to 7.9) | 1951–1959 |
| UK women | 1926–1934\* | 7.1 (1.4 to 12.7) | 1939–1947 | – | – |

Sizes in log points × 100, from the largest rise. Brackets: 95% interval at the selected cohorts; it includes the error in the population, but does not allow for their choice. – None. \* At the limit of the data. † The interval includes zero. US men also have a second fall, of 13.3 (8.9 to 17.8), from cohorts 1953–1961 to 1965–1973, where the data end.

![Bars with the contribution of each group of causes to every fall and every rise, for men and women; heart disease, stroke and diabetes are large in most falls, and tobacco, HIV, drugs and external causes add more to the rises](../figures/turns_swing.png)

**Figure 7. Every fall and every rise, by group of causes.** Bars: contributions to the change in H. Points: the total, with its 95% interval, thick with the noise of deaths only and thin with the error in the population too. Years: central cohorts of the two groups. The causes are grouped by their main origin, as in the refinement report.

The advantaged groups:

| Population | Cohorts | H (95% band) | Strict H | All-cause model | Three largest causes |
| --- | --- | --- | --- | --- | --- |
| Spanish women | 1940–1948 | −5.7 (−8.4 to −2.9) | −6.4 | −7.7 | Ischaemic heart disease −0.7, lung cancer −0.7, other circulatory diseases −0.7 |
| Japanese men | 1938–1946 | −5.6 (−10.1 to −1.1) | −6.7 | −5.8 | Stroke −0.9, lung cancer −0.7, ischaemic heart disease −0.7 |
| French men | 1937–1945 | −5.6 (−9.5 to −1.6) | −6.6 | −6.0 | Ischaemic heart disease −0.8, other circulatory diseases −0.7, lung cancer −0.5 |
| Australian men | 1943–1951 | −5.1 (−7.5 to −2.7) | −4.4 | −7.6 | Ischaemic heart disease −1.3, liver and other digestive cancers −0.4, other circulatory diseases −0.4 |
| Belgian men | 1933–1941 | −4.7 (−7.0 to −2.4) | −5.9 | −6.3 | Ischaemic heart disease −0.9, other circulatory diseases −0.6, pneumonia and other respiratory diseases −0.4 |
| US men\* | 1965–1973 | −4.5 (−8.8 to −0.2) | −4.9 | −7.4 | Accidental overdose −1.3, ischaemic heart disease −0.5, liver cirrhosis −0.5 |
| US women | 1944–1952 | −4.4 (−6.7 to −2.0) | −4.4 | −6.4 | Ischaemic heart disease −0.8, lung cancer −0.7, COPD and asthma −0.7 |
| Belgian women | 1933–1941 | −4.1 (−6.4 to −1.8) | −5.1 | −6.2 | Other circulatory diseases −0.8, ischaemic heart disease −0.7, lung cancer −0.5 |
| Japanese women† | 1939–1947 | −4.1 (−8.3 to 0.2) | −4.4 | −5.7 | Stroke −0.7, other circulatory diseases −0.6, liver and other digestive cancers −0.4 |
| US men | 1941–1949 | −4.0 (−7.3 to −0.6) | −4.2 | −6.8 | Ischaemic heart disease −0.8, other circulatory diseases −0.7, COPD and asthma −0.3 |
| Hungarian women | 1939–1947 | −3.7 (−6.2 to −1.2) | −7.4 | −5.6 | Ischaemic heart disease −1.2, stroke −0.6, other circulatory diseases −0.5 |
| Spanish men | 1939–1947 | −3.5 (−6.0 to −1.1) | −6.1 | −3.7 | Ischaemic heart disease −0.7, other circulatory diseases −0.5, lung cancer −0.3 |
| Australian women | 1946–1954 | −3.2 (−5.5 to −0.9) | −3.1 | −4.8 | Ischaemic heart disease −0.9, other circulatory diseases −0.5, stroke −0.4 |
| French women | 1937–1945 | −3.1 (−6.0 to −0.3) | −3.8 | −4.2 | Lung cancer −0.6, other circulatory diseases −0.6, ischaemic heart disease −0.5 |
| Dutch women | 1936–1944 | −2.9 (−5.2 to −0.6) | −4.7 | −4.8 | Other circulatory diseases −0.6, COPD and asthma −0.5, ischaemic heart disease −0.5 |
| Italian men | 1936–1944 | −2.7 (−5.1 to −0.3) | −3.2 | −3.2 | Ischaemic heart disease −0.8, other circulatory diseases −0.8, stroke −0.4 |
| Hungarian men | 1939–1947 | −2.6 (−5.1 to 0.0) | −7.3 | −2.4 | Ischaemic heart disease −0.8, other circulatory diseases −0.5, stroke −0.4 |
| Canadian men | 1940–1948 | −2.6 (−4.8 to −0.3) | −2.7 | −4.3 | Ischaemic heart disease −0.7, other circulatory diseases −0.3, COPD and asthma −0.3 |
| Dutch men | 1937–1945 | −2.4 (−4.6 to −0.2) | −2.5 | −3.6 | Ischaemic heart disease −0.7, COPD and asthma −0.6, lung cancer −0.6 |
| UK men† | 1943–1951 | −2.1 (−10.3 to 6.1) | −1.6 | −4.5 | Ischaemic heart disease −1.3, other circulatory diseases −0.5, stroke −0.5 |
| UK women† | 1939–1947 | −2.1 (−7.3 to 3.1) | −2.0 | −2.9 | Ischaemic heart disease −1.1, stroke −0.6, other circulatory diseases −0.4 |
| Italian women† | 1935–1943 | −2.0 (−4.5 to 0.4) | −2.8 | −3.4 | Ischaemic heart disease −0.6, stroke −0.5, lung cancer −0.5 |
| Canadian women† | 1944–1952 | −1.3 (−3.6 to 0.9) | −2.1 | −2.2 | Ischaemic heart disease −0.4, other circulatory diseases −0.3, diabetes −0.2 |

\* The low is at the limit of the data. † The band includes zero. The band and the all-cause model are as in the next table.

The penalised post-war groups:

| Population | Cohorts | H (95% band) | Strict H | All-cause model | Three largest causes |
| --- | --- | --- | --- | --- | --- |
| Hungarian men | 1955–1963 | +18.0 (14.7 to 21.3) | +13.5 | +18.6 | Liver cirrhosis +3.2, ischaemic heart disease +2.6, lung cancer +2.4 |
| Spanish men | 1960–1968 | +16.5 (13.0 to 20.0) | +13.6 | +13.7 | HIV/AIDS +5.6, accidental overdose +1.6, liver cirrhosis +1.3 |
| Hungarian women | 1955–1963 | +15.4 (12.2 to 18.6) | +11.6 | +16.6 | Lung cancer +3.7, liver cirrhosis +2.4, ischaemic heart disease +2.1 |
| Spanish women | 1959–1967 | +10.4 (7.4 to 13.4) | +9.0 | +9.3 | HIV/AIDS +3.2, lung cancer +2.2, liver cirrhosis +0.6 |
| UK men\* | 1965–1973 | +9.1 (0.4 to 17.8) | +10.2 | +8.3 | Suicide +1.8, other external causes +1.3, accidental overdose +1.1 |
| French men | 1953–1961 | +8.8 (4.7 to 12.8) | +7.6 | +6.4 | Lung cancer +1.9, mouth and throat cancer +1.2, suicide +0.7 |
| US men | 1953–1961 | +8.3 (4.7 to 11.9) | +7.7 | +6.1 | Accidental overdose +1.1, HIV/AIDS +1.0, lung cancer +0.8 |
| Dutch women | 1952–1960 | +7.7 (5.0 to 10.3) | +5.6 | +7.8 | Lung cancer +3.1, COPD and asthma +0.7, stroke +0.6 |
| Italian men | 1959–1967 | +7.3 (4.2 to 10.3) | +6.5 | +3.6 | HIV/AIDS +3.6, drug use and other mental disorders +1.3, liver cirrhosis +0.8 |
| Belgian men | 1951–1959 | +7.2 (4.6 to 9.8) | +6.1 | +5.0 | Lung cancer +1.5, mouth and throat cancer +1.2, liver cirrhosis +0.9 |
| French women | 1956–1964 | +6.8 (3.7 to 9.9) | +5.7 | +6.8 | Lung cancer +2.2, ill-defined causes +0.7, HIV/AIDS +0.6 |
| US women | 1957–1965 | +6.3 (3.8 to 8.9) | +6.4 | +4.7 | Lung cancer +1.3, accidental overdose +1.0, HIV/AIDS +0.5 |
| Belgian women | 1951–1959 | +6.1 (3.6 to 8.6) | +4.8 | +6.6 | Lung cancer +2.0, COPD and asthma +0.7, liver cirrhosis +0.5 |
| Australian men\* | 1965–1973 | +6.0 (2.9 to 9.2) | +6.5 | +5.9 | Suicide +2.0, transport accidents +0.9, other external causes +0.8 |
| Japanese men | 1948–1956 | +5.9 (1.0 to 10.8) | +5.0 | +5.1 | Lung cancer +1.0, stomach cancer +0.9, liver and other digestive cancers +0.7 |
| Italian women | 1958–1966 | +4.9 (1.9 to 8.0) | +3.9 | +3.6 | HIV/AIDS +2.3, lung cancer +0.9, liver cirrhosis +0.3 |
| Canadian men | 1953–1961 | +4.1 (1.7 to 6.5) | +3.9 | +1.5 | Lung cancer +0.9, suicide +0.7, accidental overdose +0.5 |
| Canadian women | 1955–1963 | +4.0 (1.6 to 6.4) | +3.5 | +1.8 | Lung cancer +3.4, suicide +0.2, accidental overdose +0.2 |
| Japanese women† | 1949–1957 | +3.8 (−0.5 to 8.2) | +3.4 | +3.4 | Breast cancer +1.2, stomach cancer +1.0, lung cancer +0.7 |
| Dutch men | 1951–1959 | +3.5 (1.2 to 5.9) | +3.1 | +2.1 | Lung cancer +0.7, suicide +0.6, mouth and throat cancer +0.5 |
| Australian women | 1961–1969 | +2.8 (0.2 to 5.4) | +3.0 | +1.6 | Lung cancer +0.4, suicide +0.4, drug use and other mental disorders +0.4 |

\* The peak is at the limit of the data. † The band includes zero. The band allows for the search and for the error in the population. The all-cause model is one model for all deaths, on the same cohorts. The table lists post-war penalties only. Most populations also show one around cohorts 1926–1934, nearly always at the limit of the data.

How to read these results:

- **Circulatory diseases lead the advantage.** One of them comes first in 21 of 23 advantaged groups, most often ischaemic heart disease (17), and in none of the 21 post-war penalties. The order of single causes is less certain: in 17 of the 23 groups the two largest are too close to rank, but in 11 of those both are circulatory.
- **Falls and rises differ less than their two ends.** In 16 populations a fall is followed by a rise. With one set of weights, circulatory diseases add 39% of these falls and 29% of these rises, and the falls add up to 68% of the rises. Ages matter too: we see the advantaged cohorts mostly after age 40 and the post-war ones from younger ages.
- **Most falls are not seen in full.** In 16 of 18 one end is at the limit of the data, mostly the start. Only those of Japanese men and women are complete. Among the rises this happens in 2 of 21.
- **Strict H stays above zero in all 21 post-war penalties,** with its own 95% interval, and keeps 86% of H overall. The all-cause model is also clearly above zero in all of them. In the 23 advantaged groups both strict H and the all-cause model are clearly below zero.
- **The all-cause model shows larger advantages and smaller penalties than H,** in 22 of 23 advantaged groups and 17 of 21 post-war penalties.
- **Do not compare these values with those for 1946–1964.** They use nine cohorts instead of 19, closer neighbours and other causes. In Spanish men, lung cancer leads in the worked example and HIV/AIDS leads here.
- **Closer neighbours reduce one known problem.** For groups of nine, the comparison of c² is −81 instead of −441. The example with mortality falling at different speeds by age would then give a false +2.0, not +11.0.
- **The smallest advantages and penalties are the least certain.** The tests in the next sections use the fixed cohorts 1946–1964. For selected cohorts we tested false results and the split into causes, as follows.
- **The penalised cohorts are not where the worsening began.** H compares cohorts with those on both sides, so a lasting turn for the worse shows as an advantage at the turning point. In the United States, all-cause mortality bends upwards at cohort 1946 for men and 1949 for women (Reynolds 2019). H is lowest close to there, at 1945 and 1948, and peaks later, at 1957 and 1961.
- **A study of sudden breaks finds one at similar cohorts.** Jones et al. (2022) look for jumps between single cohorts, for all causes together. They find a small improvement at cohort 1948, without a later setback, in England and Wales, Canada and the United States. H is lowest at 1947 in men and 1943 in women in the UK, 1944 and 1948 in Canada, and 1945 and 1948 in the United States. The two are not the same thing: theirs is one birth year, ours the centre of nine. They see no clear effect for cohorts 1926–1945, where H falls. A smooth advantage is hard to see in their maps of yearly change, which may be the reason; that is our inference.
- **In Europe the turn comes at similar cohorts in another study.** Muszyńska-Spielauer (2026) studies all causes together at ages 65–94, with the same type of model and other data. Mortality is relatively low around cohort 1940 and then rises again in some populations, most clearly in France. The low point is close to the cohort where H is lowest: 1940 against 1941 in French men, 1937 against 1941 in French women, 1940 against 1939 in Italian women and 1939 against 1940 in Dutch women. In England and Wales it is 1948 in men and 1949 in women, against 1947 and 1943 for the UK. Italian and Dutch men have no low point there. This supports the timing of the turn, not the penalties, because that study sees cohorts born after 1945 at few ages.
- **For older cohorts in Europe the agreement is partial.** Janssen and Kunst (2005) study ages 60 and over in seven countries, for all causes and eight single causes, without adding the causes up. Improvement stalls in French men born after 1920, and in women born after 1920 except in England and Wales and Finland. Their cohorts end in 1935, so only the start of our series overlaps. At cohort 1930, H is above zero in French men (+2.6) and Dutch women (+3.0), as expected, but close to zero in French women (+0.1) and high in UK women (+4.6).
- **The cohorts that improve fastest are not those with the lowest mortality.** In Britain the “golden generations”, born in 1925–1945, are known for their fast improvement. Murphy (2009) shows with two simple models that such cohorts are where the curve bends, and that their mortality is middling. Our comparison of nine cohorts, applied to those models, first falls below zero at 1931 and 1932, next to the fastest improvement. In the UK, H does so at 1933 for men and 1937 for women. This fits the models but does not prove them. In our terms, these generations belong to a fall, not to its low point.
- **Choosing cohorts from the data is not new.** Acosta et al. (2020) and Blanpain (2020) did so with other rules. MacMinn and Weber (2009) compared each cohort with its neighbours on both sides, but only to find advantaged cohorts, one birth year at a time, without causes or error bands. Here one rule serves all populations, and its band allows for the search. Comparing both sides is not new either: Acosta et al. split by cause the difference between advantaged and disadvantaged cohorts, for the worsening in Canada and the United States.
- **Overdose in the United States has a cohort part and a strong period part.** It leads in US men and comes second in US women. Miech et al. (2011), Huang et al. (2018), Sauer et al. (2018) and Zang et al. (2019) find a cohort part, minor in women in the last of them. In Huang et al. the excess is highest in cohorts 1953–1956, inside our 1953–1961 for men. Masters et al. (2018) find little cohort effect, but they cover only Whites aged 25–54, and in Miech et al. the period also dominates in Whites. H measures only the cohort part. That part holds when the period curve may differ by age band, but its size remains uncertain.
- **Drugs and suicide in British and Australian men have some outside support.** In Scotland drug deaths are high in cohorts 1960–1980, most of all in 1970–1975 (Parkinson et al. 2018), but Scotland is a small part of the UK, with a much higher rate. For male suicide, Chauvel et al. (2016) use the same database and also leave out linear trends. Their peak comes around cohort 1970 in the UK and Australia and around 1960 in Hungary, close to our groups. The low comes around cohort 1940 in eight countries, near our advantaged cohorts.
- **The effect of a cohort on suicide can change with age.** H assumes that it does not. Chauvel et al. find it stable in six of twelve countries, among them the UK, Italy, the Netherlands, Canada and Hungary. It fades with age in Spain, France and Australia and grows in the United States.
- **Alcohol can be checked only for France.** Kraus et al. (2015) find that deaths due to alcohol fall strongly from the cohorts of the 1960s on in six European countries, but over all cohorts in French men. Hungary, where cirrhosis matters most, is not covered.
- **Deaths of despair have a cohort part in most countries, but explain a smaller part of the penalty.** Accidental overdose, suicide and liver cirrhosis together add to the post-war penalty in 19 of 21 populations, all except Japanese men and women. They make up 19% of the penalties: 23% in men and 13% in women. In US men they add 2.1 of 8.3, and in US women 1.6 of 6.3. They add most in Hungarian men (4.5), UK men (3.3) and Spanish men (3.3). In US men the three are highest in almost the same cohorts, in groups centred on 1954 to 1956. In Australian men they are not. The same timing does not prove a common cause.
- **This does not settle whether they are a cohort or a period effect.** Case and Deaton (2015, 2017) argue by cohort: a disadvantage that accumulates from one birth cohort to the next among White Americans without a university degree. Their critics read drug deaths as a period effect and reject a common cause (Masters et al. 2017, 2018; Tilstra et al. 2021). Gelman and Auerbach (2016) show that part of the first rise came from ageing within the age group. Dowd et al. (2023) see more period than cohort effects in the United States, Canada and the UK, except for the baby boomers in the United States. H leaves out straight lines, so it cannot test a steady worsening. It shows which cohorts stand out from their neighbours, and does not measure the period part. We have no data by education or race, and we count accidental overdose only.
- **Lung cancer in US women may depend on age.** It is their first cause here, but Zang et al. find no rise for cancer as one group. One reason may be that their data stop at age 54, while ours reach 79.
- **Smoking is a reason to expect cohort effects, but smoking rates do not explain the later peak in the United States.** People start to smoke in adolescence, and what is usual then differs between cohorts (Pampel 2005). The deaths follow decades later, at different times in men and women (Thun et al. 2012, by calendar year). Against all causes, lung cancer does worst in cohorts 1935–1943 (+7.3) and 1956–1964 (+10.6) in men, and 1936–1944 (+9.1) and 1958–1966 (+16.7) in women. In Pampel, the share of Whites who ever smoked is highest in cohorts 1923–1938, just before the first peak. By the second it is clearly lower: 62% of men and 58% of women in cohorts 1958–1961. Age at starting, the amount smoked and quitting may matter. We have not tested this.
- **HIV/AIDS in Spain has outside support.** New AIDS cases among people who inject drugs peak in men born in 1962 and women born in 1961–1964, in data that end before combination therapy (Castilla et al. 1997). AIDS deaths peak in cohorts of the early 1960s (Valdes 2013). That study suspects, without direct evidence, that some AIDS deaths were recorded under other causes. If so, part of our overdose or ill-defined deaths in Spain may belong to HIV/AIDS.
- **HIV/AIDS in Italy still has to be checked.** Castilla et al. cite an Italian study of AIDS cases that found no clear cohort effect (Verdecchia et al. 1994). We have not read it yet.
- **The fall in circulatory mortality is only the background to the advantage.** Vallin and Meslé (2004) describe a “cardiovascular revolution” that has driven the gains in life expectancy since the 1970s. A fall shared by all ages is a period effect and does not enter H, so it does not explain by itself why some cohorts gained more than their neighbours.

### Could these results be errors in the population?

The bands above include the error in the population. Counting it changes what can be said about some levels, but little about the turns.

- **The turns hold.** All 21 rises and 17 of 18 falls stay above zero. The exception is the fall in UK men, 3.5 (−4.3 to 11.2).
- **Most post-war penalties hold too,** 20 of 21. The exception is Japanese women, +3.8 (−0.5 to 8.2).
- **The advantages are weaker: 18 of 23 hold.** Those of UK men, −2.1 (−10.3 to 6.1), UK women, −2.1 (−7.3 to 3.1), Italian women, −2.0 (−4.5 to 0.4), Canadian women, −1.3 (−3.6 to 0.9), and Japanese women, −4.1 (−8.3 to 0.2), could be errors in the population. A group can fail while the change that starts or ends there holds, because the change is larger than either end.
- **The error is largest in the UK and Japan.** Its typical size is 2.7 points in UK men, 1.7 in UK women, 1.4 in Japanese men and 1.3 in Japanese women, against 0.7 at the median of the 11 countries.
- **The split into causes is less exposed.** This error moves all causes by the same proportion, so it changes how much each adds more than which one leads. The intervals of single causes do not include it.

### Does the search find effects that are not there?

We simulated deaths without any cohort effect in 24 populations (these 22 and Colombia) and ran the whole selection on them: 1,195 data sets, from our own models without cohorts and from four rival models.

- **All 21 real penalties are larger than every false one in the same population.** The closest are Dutch men (+3.5 against +2.8 at most) and Australian women (+2.8 against +1.9).
- **False penalties are common but small.** With the rival models, 32–52% of data sets have one, of 1.5 to 3.4 on average. So a band above zero is not enough: look at the size too.
- **Part of a large penalty could still be false.** Lee-Carter gives about 8 in Hungarian and Spanish men, half of their penalties, though it may copy part of a real cohort effect.
- **The bands were too narrow, so we widened them.** In simulated deaths that contain the estimated effects, the original band held the whole true curve in only 85% of data sets. With standard errors 1.25 times as large it does so in 96%. This removes one penalty, that of UK women. We do not know yet why the original errors were too small.
- **The search finds the right cohorts.** In the same data it finds all the penalties, and 98% of these peak within two cohorts of the true one.

We read the same data sets again for advantages, falls and rises, with rules written before that reading:

- **False advantages are rarer than false penalties.** With the rival models, 4–9% of data sets have one, against 32–68% with a false penalty in any cohorts.
- **Of the 22 complete advantages, 21 are firm:** larger than 95% of the largest false ones of their population, under every model. The exception is Hungarian men, −2.6 against a limit of −2.7.
- **All 21 rises and 17 of 18 falls are firm** in a harder test, against the largest change found anywhere on the false curves. The exception is Hungarian women, where the limit for a fall is 8.8.
- **The role of circulatory diseases is not an artefact of the models we tried.** In deaths from the four rival models without any cohort effect, they add clearly less to the same cohorts than in real deaths, in 21 of 23 advantaged groups and 17 of 18 falls.

### Is the split into causes right for the selected cohorts?

We planted known cohort effects by cause in simulated deaths of the 21 populations with a post-war penalty, and ran the whole method on them: eight situations, 840 data sets. In the first four the deaths come from our own type of model. In the last four they come from rival models, with our estimated cohort effects added.

We wrote the rules before the first run. The split is reliable in a situation if at most 20% of H goes to the wrong cause in the median data set, the leading cause is right in at least 80% of data sets, and the 95% intervals hold the true value for at least 90% of causes.

| Simulated deaths | H given to the wrong cause | Leading cause right | Intervals that hold the true value | Estimated / true H | Meets the rules |
| --- | --- | --- | --- | --- | --- |
| Our own models, as estimated | 11% | 98% | 90.6% | 0.94 | Yes |
| An effect in one cause only | 18% | 100% | 98.7% | 0.97 | Yes |
| The same small effect in every cause | 27% | Not asked | 40.8% | 0.55 | No |
| Causes that partly cancel | 9% | 93% | 97.8% | 0.97 | Yes |
| All causes: a trend for each age | 12% | 91% | 91.7% | 1.10 | Yes |
| All causes: age + period | 12% | 91% | 89.8% | 1.06 | No |
| All causes: age × period surface | 17% | 92% | 86.4% | 1.18 | No |
| Lee-Carter by cause | 21% | 87% | 87.9% | 1.27 | No |

- **The split meets the rules in 4 of the 8 situations.** The first row is the most favourable test, because the deaths come from our own model. The leading cause is usually right.
- **A small effect shared by every cause is badly understated.** H finds only 55% of it. The model pulls weak effects towards zero, mostly in small causes. A broad, mild penalty would look smaller than it is, and concentrated in a few causes.
- **With deaths from rival models, H comes out 6 to 27% too high.** Those models were fitted to the real deaths, so they may already contain some of the real cohort effect.
- **In 9 of the 21 populations the two largest causes are too close to rank:** men in Hungary, the UK, Belgium, Japan, the United States, Canada and the Netherlands, and women in Japan and Australia. There, name both causes together.
- **Australian women need the most care.** Even with deaths from our own models, 35% of their H goes to the wrong cause. There are only five data sets per population in each situation, so results for one population are rough.

**The split holds best for the falls.** The same test covers advantages, falls and rises, in the same 24 populations, Colombia included, and nine situations, with the same rules. It uses 1,065 data sets, one of which did not finish. Each cell gives the share given to the wrong cause, how often the leading cause is right, and how many intervals hold the true value. Bold: meets the rules, before rounding.

| Simulated deaths | Advantages | Falls | Rises |
| --- | --- | --- | --- |
| Our own models, as estimated | **16% / 81% / 92%** | **12% / 90% / 91%** | 12% / 88% / 90% |
| A dip in one cause | **8% / 100% / 99%** | **7% / 100% / 99%** | **14% / 100% / 99%** |
| A dip in one cause and a hump in another | **8% / 100% / 99%** | **9% / 100% / 99%** | **10% / 96% / 99%** |
| Causes that partly cancel | **4% / 94% / 98%** | **4% / 95% / 99%** | **8% / 86% / 99%** |
| The same small effect in every cause | 13% / – / 59% | 13% / – / 68% | 17% / – / 69% |
| All causes: a trend for each age | **19% / 87% / 91%** | **13% / 91% / 93%** | **12% / 87% / 92%** |
| All causes: age + period | 22% / 85% / 87% | **12% / 94% / 92%** | 13% / 90% / 90% |
| All causes: age × period surface | **20% / 88% / 91%** | **14% / 97% / 91%** | 17% / 86% / 86% |
| Lee-Carter by cause | 35% / 72% / 86% | **18% / 88% / 92%** | **17% / 81% / 91%** |

- **The falls meet the rules in 8 of 9 situations, the advantages in 6 and the rises in 5.** The rises fail mostly on their intervals. With our own models they miss narrowly, 89.9% against 90%.
- **The advantage is harder to split with some rival models.** With Lee-Carter deaths, 35% of it goes to the wrong cause.
- **A small effect shared by every cause fails on every side.** Its size is understated and the intervals are too narrow.
- **The leading role of circulatory diseases survives.** When another cause truly leads the advantage, the split puts a circulatory one first in 7% of cases. When a circulatory one leads, the split misses it in 8%. We added this check after seeing the other results.

### Latin America: a separate cluster

Earlier versions analysed Colombia together with the high-income countries. Its epidemiological history is too different for that, so it now belongs to a cluster of seven countries: Uruguay, Costa Rica, Chile, Argentina, Mexico, Colombia and Brazil. The models, the weights of H and the rule that selects cohorts are the same. Two things change. The list has 15 causes, because the older lists do not name the finer ones: HIV/AIDS, for example, is joined with endocrine and immunity disorders. And the size of the cohorts is less certain: the typical error in the population is 2.3 points of H, against 0.7.

- **For total mortality, no advantaged or penalised cohorts can be claimed.** With the noise of deaths alone, the rule selects 26 complete groups in 14 populations. None holds when the error in the population is counted.
- **Four changes between cohorts have support, in their direction but not in their size.** They are the fall in Uruguayan men, 10.4 (2.9 to 17.8), the rise in Uruguayan women, 9.6 (2.7 to 16.6), and the falls in Colombian men, 10.2 (2.4 to 18.1), and women, 17.0 (9.2 to 24.9). The Colombian falls begin at the limit of the data. With other populations most of these changes are smaller. A fifth, the rise in Uruguayan men, 8.7 (0.8 to 16.6), almost disappears: it is 2.7 with the census counts and 1.3 with GBD 2019.
- **In Chile the population makes the turns.** With WPP, H of Chilean men is −7.9 for cohorts 1949–1957 and +5.7 for 1960–1968. With the Human Mortality Database it is −1.4 and −1.6.
- **The causes are firmer than the total.** An error in the population moves all causes by the same proportion, so it mostly cancels when each cause is compared with all causes together, as Δ minus H. Lung cancer does worse around cohorts 1950–1960 in Uruguay, Chile, Argentina and Brazil, and HIV/AIDS around 1964–1969 in five countries. Homicide does better in men born around 1955 to 1962 in Mexico, Brazil and Colombia. This says how a cause compares with the rest, not that the cohort is penalised overall.
- **The contrast is not evidence that Latin America lacks the turn.** In the high-income countries 20 of 21 post-war penalties hold, and here none of 10. But with these populations we could not see a turn of the usual size. Lung cancer is worst in similar cohorts in both clusters. HIV/AIDS seems to peak later in Latin America, though the cause is defined differently.
- **We cannot test the cohort explanation proposed for the region.** Palloni and Souza (2013) expect slower progress at old ages in cohorts born after about 1930–1940, because medicine let more children with poor early health survive. Such a change would last over many cohorts, which H does not show well. The weight of homicide in Colombian men fits the violence that Alvarez et al. (2020) describe. Calazans and Queiroz (2020) find the lowest adult survival, and the fastest gain, in Colombian men. These two studies compare years, not cohorts.
- **Later studies leave that explanation open.** Verhulst et al. (2019) find in 18 countries that adult mortality falls less, for the same fall in child mortality, in cohorts born after 1935 than in earlier ones. They call their evidence fragile and name other possible explanations. For Colombia, Díaz et al. (2018) fit models with cohorts to all-cause mortality. For men most do not converge, and the others fit worse than models with age and period only. The authors add that this does not show that cohorts do not matter.
- **Studies of single causes in Latin America agree with us only in part.** Here too each cause is compared with all causes together. Lung cancer in Brazilian men is highest in cohorts 1928–1933 for Souza et al. (2012), and does worst against all causes in our cohorts 1928–1936 (+5.8). We also find a second high, 1951–1959 (+8.7), where they report lower risk. For homicide, one study agrees in part and another does not. In Brazil as a whole we find homicide better than all causes in men of cohorts 1954–1962 (−6.1). In Borges et al. (2019), the risk in the Southeast falls up to the cohorts of the 1960s and rises from those of 1975–1979 on, and in the Northeast it rises from cohorts 1960–1964 on. Read by eye, both fit our low. In the city of São Paulo, Andrade et al. (2022) find the opposite, with the highest risk in men born in 1956–1960. In Borges et al. the state of São Paulo is also an exception. This is not a proof: they give no national estimate, and their curves include the linear trend.
- **Two published bends are of the kind H can show.** Breast cancer in Mexico rises fastest in women born between about 1935 and 1955, and more slowly afterwards (Franco-Marina et al. 2009). Stomach cancer in Argentina and Chile stops falling in women born since 1950 (Díaz et al. 2020). We cannot check them yet, because our Latin American list does not have these cancers apart. Heart attack in Brazil mostly falls over the cohorts born from the 1940s on, except in the Northeast (Santos et al. 2018), and H leaves out a steady fall.

Section 6 of the refinement report has the full results, with figures.

## What can be proved about H

**1. H is identified, given the model.** Replace every C(c) by C(c) + α + λc, with a different α and λ for each cause. Each Δ is unchanged (step 2), so H and every contribution are unchanged too. Two conditions apply. The additive model of step 1 must hold: if mortality changes at different speeds by age, part of that change enters C(c) as a quadratic trend, and H counts it. And the weights, cohorts and cause list are our choices, not facts in the data. Strict H stays the same under more changes: each cause may also gain a quadratic trend, C(c) + α + λc + γc². That only the linear parts are not identified is well established (review by Fosse and Winship 2019).

**2. The split is exact.** H is a sum over causes by definition, so there is no residual or interaction term. The same holds for strict H.

**3. H is zero when no curve C(c) bends.** The reverse is not true: H can be zero because causes cancel out. US women have H = +0.4, with circulatory diseases at −3.1 and lung cancer at +1.4.

**4. H is a geometric mean.** Each cause has a ratio, exp(Δ), of its mortality in the boom cohorts to the line between neighbours. H averages these ratios:

```math
e^{H} \;=\; \prod_k \big(e^{\Delta_k}\big)^{w_k}
```

**5. Splitting a cause into parts with equal effects changes nothing.** The weights of the parts add up to the weight of the whole. Joining causes with different trends can change H, because the joined rate may bend for the reason given in step 1. This is why the results here use a fine list of 38 causes. The project’s refinement report splits three of them further, into 42 in all, so its values of H differ by up to 1.4 points.

**6. H and compositional analysis (CoDA) are two halves of the same picture.** The log ratio of two causes has cohort bend C(c) of one minus C(c) of the other, so CoDA can only see how causes differ. Measured against the average cause, what it sees is:

```math
\Delta_k - H \qquad\text{with}\qquad \sum_k w_k\,(\Delta_k - H) = 0
```

An effect shared by every cause is invisible to CoDA, and H is exactly that missing part.

## Estimation and uncertainty

**Likelihood.** Deaths are Poisson with mean population × rate, and the variance is scaled up by a factor estimated for each cause (quasi-Poisson).

**Smooth curves.** P and C are natural cubic splines with knots every 3 years and every 4 cohorts, with their level and slope removed. A penalty on second differences keeps them smooth, and REML chooses its strength for each cause. Evenly spaced knots matter: with knots placed where the deaths are, a lung cancer effect came out 22–28% too large even without noise.

**ICD-10 step.** With x = (a − 50)/30 and p₀ the first year of ICD-10 in the country:

```math
S_k(a,p) \;=\; \mathbf{1}[p \ge p_0]\,\big(s_{0k} + s_{1k}\,x + s_{2k}\,x^2\big)
```

**Standard error.** H is a linear function of the cohort coefficients of all causes, so its variance follows from their joint covariance V. The vector g stacks, for each cause, its weight times the comparison of step 2:

```math
\mathrm{Var}(H) \;=\; g^{\top} V\, g, \qquad 95\%\text{ interval} \;=\; H \pm 1.96\,\sqrt{\mathrm{Var}(H)}
```

V allows errors to be shared between causes. It has three parts, estimated from the residuals:

- noise in a single age and year;
- departures that last several years in one age group (correlation 0.8 per year apart);
- shocks to a whole year at all ages (correlation 0.3 per year apart).

The interval takes the weights, the degree of smoothing and the additive model as given. Strict H uses the same formula, with its own comparison in g. P-values are adjusted for testing many populations (Holm).

## How well H recovers a known effect

**When deaths follow our own type of model, H is close to unbiased in five of eight situations; it understates a small effect shared by every cause, and a rise in overdose after 2000 gives it a small false deficit.** We removed all cohort effects from the fitted deaths, planted a known one centred on cohort 1956, added realistic noise and estimated H again.

| What was planted | True H | Mean error | Typical error | 95% interval covers truth |
| --- | --- | --- | --- | --- |
| Nothing | 0.0 | 0.0 | 0.8 | 94% |
| Nothing, plus coding jumps | 0.0 | 0.0 | 0.6 | 96% |
| Nothing, but overdose and other external causes rise after 2000 below age 50 | 0.0 | −0.6 | 1.1 | 92% |
| Lung cancer only | 2.0 | +0.1 | 0.9 | 96% |
| Four causes that partly cancel | 0.4 | +0.2 | 1.0 | 95% |
| Effects that differ by age | 2.2 | −0.3 | 0.8 | 94% |
| The same effect in every cause | 6.8 | −0.6 | 1.4 | 91% |
| The same effect in every cause, plus coding jumps | 6.8 | −0.9 | 1.7 | 73% |

Fixed cohorts 1946–1964. Means over men and women in the United States and Spain, 50 data sets each, 38 causes. Typical error is the root mean squared error. Left out: 108 of 1,600 data sets, all for Spanish women, where a fit did not converge.

The weak spot is Spain, not the United States. Smoothing flattens small effects in causes with few deaths: for Spanish women, H finds 4.3 of the 6.8 points in the last row, and the interval covers the truth in only 26% of data sets. So, when the model holds, H errs towards too small an effect in small populations.

These data were simulated from the same family of models that H uses, which favours it. The next tests do not start from that family.

### Tests on deaths that do not come from our model

**No method passes every test, H included.** These tests use 16 causes and the fixed cohorts 1946–1964. Colombia is included, only to test the methods. A score of 100 is an exact answer, and 0 is an error as large as a typical true effect. “Always zero” is a rule that reports no effect whatever the deaths. To pass, a method had to beat it in the first two tests, by a rule written before the first run. The weights of H were changed after that run; the rules and the data are the same. With the former weights the three results of H were 91, 2 and +3.6 to +8.2.

| Test | H | Comparison |
| --- | --- | --- |
| Real deaths of 24 populations, with a known effect added | 92 of 100 | Always zero: 20 |
| Lee-Carter deaths: each cause changes at its own speed at each age | 2 of 100 | Always zero: 44 |
| Deaths from four models without any cohort effect, Lee-Carter among them | +3.6 to +7.4 on average | True value: 0 |

So H finds an effect that is there, but it can also report one that is not. US men are the clearest warning: their H on this list is +6.7, and one of the four models gives them a false +10.6. Real deaths fit our model better than Lee-Carter in all 24 populations, but they may mix both patterns.

**Strict H holds in a direct test of this problem.** We let each cause also change at its own speed at each age, next to the cohort effect, and the data divided the change between the two. On deaths without a cohort effect, the average false penalty of strict H fell from 0.3–3.5 to 0.0–0.9. This was partly to be expected, because the model was chosen on such deaths. On real deaths:

- **All 11 clear penalties hold.** These are the populations where every version of H is above zero on this list of 16 causes. Together they keep 94% of strict H. US men go from +8.3 to +6.6 (5.5 to 7.7).
- **Only part of H can be tested.** Strict H is 59% of H in these 11 populations. The rest is the quadratic trend, which no model can tell apart from change at different speeds by age.
- **Japanese men and Italian women are tentative.** Japanese men are a clear case only on the list of 38 causes, and they do not pass: +0.8 (−1.9 to 3.6). Italian women keep +1.7 (0.0 to 3.4), barely above zero and no more than some of the false penalties that remain.
- **Canada and US women are not firm.** Strict H is above zero there (+3.1 for Canadian women, +3.3 for Canadian men, +2.5 for US women), but false penalties of about that size remain.

## The other methods

| Method | Question it answers | How it works |
| --- | --- | --- |
| **H** | How large is the cohort effect, averaged over causes? | Cause models, averaged with fixed weights |
| **Strict H** | The same, without the quadratic trend over cohorts? | H, with that trend taken out of the cohort curves |
| **G** | How many times more deaths did the cohort have, from all causes? | Cause models; ratio of deaths with and without the cohort effects |
| Fixed-age G | The same, if every cohort had the causes of ages 30–59 | G with one set of cause weights |
| Joint model (after Camarda et al. 2016) | As G | All causes estimated together and tied to total deaths |
| Age × cohort | As G, if the effect may change with age | Joint model plus a smooth age-by-cohort surface |
| All-cause APC model | Does total mortality bend by cohort? | One model for all deaths |
| APC-I (Luo and Hodges 2020) | Does a cohort depart from what its ages and years predict? | Cohort effect defined as an age-by-period interaction |
| Improvement rates (Villegas et al. 2023) | Which causes drive the cohort part of yearly mortality improvement? | Splits an all-cause model of improvement rates |
| CoDA (as in Graziani and Nigri 2026) | Which causes are over-represented in a cohort? | Models the shares of causes |
| Cohort rates (Acosta et al. 2020) | Which causes explain the gap between two cohorts at ages 35–54? | Direct difference in rates, no APC model |

### Attributes side by side

**Given an additive age-period-cohort model for each cause, H is invariant to how linear trends are allocated between period and cohort, and it splits exactly into causes.** G is not invariant. An exact split is not new: Villegas et al. (2023) proved one for the cohort effect of an all-cause model of improvement rates. What sets H apart is that it is built from the causes, not from a model of all deaths.

● yes · ◐ partly · ○ no · – does not apply

| Method | Gives a total | Splits exactly into causes | Same answer wherever linear trends are placed | Not misled by a changing cause mix | Effect may vary with age | On the scale of all-cause mortality | False penalty in the tests, points |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **H** | ● | ● | ● | ● | ○ | ○ | +3.6 to +7.4 |
| **Strict H** | ● | ● | ● | ● | ○ | ○ | +0.3 to +3.5 |
| **G** | ● | ● | ○ | ◐ | ○ | ● | +3.5 to +6.7 |
| Fixed-age G | ● | ● | ◐ | ◐ | ○ | ◐ | +3.6 to +7.3 |
| Joint model | ● | ● | ○ | ◐ | ○ | ● | +3.5 to +6.8 |
| Age × cohort | ● | ● | ○ | ◐ | ● | ● | +3.8 to +6.9 |
| All-cause APC model | ● | ○ | ● | ○ | ○ | ● | −0.1 to +5.1 |
| APC-I | ● | ○ | ● | ○ | ● | ● | 0.0 to +5.5 |
| Improvement rates | ● | ● | ◐ | ○ | ○ | ○ | −0.2 to +2.8 |
| CoDA | ○ | ◐ | ● | – | ○ | ○ | – |
| Cohort rates | ◐ | ● | – | ◐ | ○ | ◐ | not run |

Notes on the table:

- **Cause mix, G family:** not misled if the trends of the causes are period trends.
- **Improvement rates:** the row describes the model we ran, which has age, period and cohort terms (APCi). In it a cohort trend in improvement is not identified, so a quadratic part of the mortality effect is lost. Compare it with strict H. Another model of the same authors has no age term (PCi). It keeps the quadratic part, and the next section compares it with H.
- **CoDA:** gives each cause relative to the average cause, not its contribution to a total.
- **Cohort rates:** a gap between two chosen cohorts, which mixes cohort with period change.
- **False penalty:** the average result on deaths from each of the four models without a cohort effect, where the true value is 0 (16 causes). Strict H was run on other data sets from the same models, where H gives +4.4 to +7.7. A small value is not enough on its own: on deaths from our type of model without a cohort effect, the all-cause model gives −3.8 and APC-I −2.3.

### Why keep G next to H

**H and G answer different questions.** H says how strong the cohort effect is, averaged over causes. G says what it did to total deaths, which is often what a reader wants to know. The price is an assumption about trends.

Let D be the fitted deaths of a cohort from a cause, D⁰ the same deaths without its cohort bend, and s(c) the cause shares of cohort c itself:

```math
\begin{aligned} G(c) &= \log\frac{\sum_k D_k(c)}{\sum_k D_k^0(c)} \;=\; -\log \sum_k s_k(c)\,e^{-C_k(c)} \\[4pt] &\approx\; \sum_k s_k(c)\,C_k(c) \;-\; \tfrac12 \mathrm{Var}_{s(c)}\!\big[C_k(c)\big] \end{aligned}
```

So G differs from H in two ways. Its weights change with the cohort, and it subtracts a term that grows when effects differ a lot between causes. For men, in points:

| Version | US men | Spanish men |
| --- | --- | --- |
| **H:** fixed weights | +6.8 | +22.2 |
| Each cohort’s own weights | +5.4 | +22.4 |
| **G:** own weights and ratio of deaths, trends in period | +3.8 | +19.5 |
| G, half of each trend in cohorts | −1.2 | +19.3 |
| G, all of each trend in cohorts | −2.5 | +22.2 |
| H, half or all of each trend in cohorts | +6.8 | +22.2 |

In the G rows the deaths fit equally well. For Spanish men the assumption matters little and G is a useful second number. For US men it decides the sign: if each cause may move none or all of its deviation from the all-cause trend into cohorts, G runs from −7.1 to +8.0. **Report H first, strict H beside it, and G with that range.**

## The same deaths under each method

**Most methods agree on which causes matter; they differ more on the size of the total.** This comparison uses the fixed cohorts 1946–1964 and 16 causes, because the other methods were run only on them. H therefore differs slightly from the values above (US men +6.7 instead of +6.8).

![Stacked bars of cause contributions under eight methods for US men, Spanish men and French women, with the total of each method as a dot](../figures/Hdoc_methods.png)

**Figure 8. Cohorts 1946–1964 against their neighbours, eight methods.** Black dot: total. APC-I and the all-cause model have no split. \*Improvement rates are on another scale, because the model we ran loses the quadratic part of the cohort effect.

- **Where the effect is large, every method finds it.** In the nine populations where H is above 10, all eight totals are positive. Their size still varies: +15.0 to +21.5 for Spanish men, leaving aside improvement rates.
- **Where it is modest, the method decides.** US men go from +6.7 (H) to −4.8 (all-cause model). HIV/AIDS and overdose raise the total and circulatory diseases lower it in all the cause-based splits except improvement rates.
- **Circulatory diseases, lung cancer and overdose change most.** Lung cancer and overdose are smaller under G than under H in most populations (19 and 21 of 24).

Over 24 populations (the 11 high-income countries and Colombia, which serves here only to test the methods):

| Method | Total minus H, mean | Opposite sign to H | Points moved between causes | Same cause stands out most |
| --- | --- | --- | --- | --- |
| G | −1.3 | 3 | 1.1 of 5.2 | 18 of 24 |
| Fixed-age G | −1.2 | 4 | 1.3 of 5.1 | 18 of 23 |
| Joint model | −1.2 | 3 | 1.2 of 5.2 | 18 of 24 |
| Age × cohort | −1.7 | 3 | 1.3 of 5.2 | 18 of 24 |
| CoDA | no total | – | 0.3 of 5.2 | 24 of 24 |
| Improvement rates | −1.0 | 2 | 2.7 of 2.5 | 14 of 24 |
| APC-I | −4.6 | 7 | no split | – |
| All-cause APC model | −4.2 | 9 | no split | – |

“Points moved” is how much would have to move between causes to turn a method’s split into that of H, out of the points that set the causes apart under H. Improvement rates are compared with strict H. Fixed-age G leaves out Hungarian women, where it cannot be estimated.

CoDA agrees with H by construction (property 6), so it is a check of the cause models, not independent evidence.

**On data simulated from our own type of model, H, fixed-age G and G tie at 52 of 100.** The joint model scores 50 and improvement rates 10. With the former weights H was slightly ahead, at 54. Always zero scores 50, because the true effect is small or absent in many of these situations. Without the one situation where cause trends really are cohort trends, H and fixed-age G score 56 and G 55. This test favours the methods built on that model, H included.

**Five artificial causes show where H gains.** These deaths come from formulas, not from our fits, but they still follow an additive model for each cause. If all linear trends are period trends, H, fixed-age G, G and the joint model all score 93. If part of them are cohort trends, H stays at 93, fixed-age G falls to 81, and G and the joint model to 53. On deaths from other kinds of model no method is robust, as the tests above show.

### H against PCi, its closest published rival

**H splits the cohort effect into causes better than PCi, but neither is clearly better for the size of the total.** PCi is the model of Villegas et al. (2023) without an age term. Its cohort effect also splits exactly into causes, and does not depend on where linear trends are placed. It answers a close but different question: how much each cause adds to the cohort effect of a model of all deaths.

We ran PCi on the same simulated deaths as the two tests for penalised cohorts above, with rules written before the run. It was judged by the truth of H and also by its own aim, the effect in all deaths together. The count of wins is the same.

| Test | H better | PCi better | Tie |
| --- | --- | --- | --- |
| Split into causes, 8 situations | 8 | 0 | 0 |
| Size of the total, 8 situations | 3 | 1 | 4 |
| False penalties, 5 kinds of deaths without a cohort effect | 4 | 0 | 1 |

A method is better when the 95% interval of the mean difference in error, over populations, leaves out zero. PCi without smoothing.

- **The split of PCi is off even without noise.** It gives 22–33% of the effect to the wrong cause in seven situations, and 83% when only one cause has an effect. With noise the figures are 33–44% and 129%, against 9–27% for H.
- **The reason is the cause mix.** What a cause adds to total improvement also changes when its share of deaths changes. And when causes have different trends, the total does not follow the additive model. We checked this with an effect in one cause only: with fixed shares and an additive total, the error falls from 1.8 points to almost zero.
- **This is not an error in their method.** It splits the all-cause model exactly, as they prove. The problem comes from reading its parts as the cohort effects of the causes.
- **PCi is better for a small effect shared by every cause.** It finds 88% of it, and H only 55%.
- **Smoothing PCi does not help it.** Our rules named a version with the penalty of H as the main one. It gives fewer false penalties than H in 4 of 5 kinds of deaths, but finds only about half of the effect in deaths simulated from our estimates, and loses 6 of 8 situations for the total. The table shows the version that suits PCi better.
- **In real deaths both find the 21 post-war penalties.** Their totals have a correlation of 0.97, and PCi is 1.0 point lower on average. The leading cause is the same in 13 of 21. In US men it changes from overdose to HIV/AIDS.
- **Limits.** PCi is adapted to five-year ages, 1979–2019 and a smooth cohort curve; the authors use single ages, 1959–2019 and one parameter per cohort. Four of the eight situations come from our own type of model, and the cohorts were selected with H. The comparison covers penalties, not advantages, falls or rises.

## Limits, and choices open to discussion

**H does not depend on where linear trends are placed, but it does depend on the additive model and on choices we make.** For the fixed cohorts 1946–1964, changing one choice at a time:

| Choice | Main version | Alternative | US men | Spanish men |
| --- | --- | --- | --- | --- |
| Main version |  |  | **+6.8** | **+22.2** |
| Weights | Half from cohorts 1946–1964, half from their neighbours | All deaths at ages 20–79 | +2.6 | +20.1 |
| Weights |  | All deaths at ages 30–59 | +7.4 | +24.2 |
| Weights |  | Deaths of cohorts 1946–1964 alone | +7.4 | +24.9 |
| Neighbours | 1925–1943 and 1967–1985 | 1930–1943 and 1967–1980 | +8.4 | +19.4 |
| Coding change | Step at ICD-10 | No step | +7.2 | +24.3 |
| Smoothing | Even knots with penalty | Original knots, no penalty | +7.2 | +22.5 |
| Cause list | 38 causes | 16 causes | +6.7 | +21.5 |
| Quadratic trend over cohorts | Kept | Taken out: strict H | +8.3 | +10.2 |

![H and strict H with 95 percent intervals in the 22 populations of the high-income countries, and six alternative versions of H as grey marks](../figures/Hdoc_populations.png)

**Figure 9. H and strict H of the fixed cohorts 1946–1964 in the 22 populations of the high-income countries.** Blue: H, main version. Orange: strict H. Bars are 95% intervals. Grey marks: H with one choice changed, as in the table.

For US men the weights matter most, and for Spanish men the quadratic trend. Weights from all deaths are dominated by older cohorts and circulatory diseases, which lower H almost everywhere.

Strict H is above zero in 11 of the 12 populations where every version of H is. The exception is Japanese men (+2.3), whose interval reaches zero.

### Limits of the method

- **Change at different speeds by age can look like a cohort effect.** H can then report a penalty, or a deficit, that is not there. Strict H removes the part that looks like a quadratic trend, and the test with different speeds by age checks the rest. Luo and Hodges (2020) make this objection to all additive models. Murphy (2010) makes it for all-cause mortality: improvement that starts at young ages and later reaches older ones looks like a cohort effect. Murphy’s other objection, that a steady decline fits period and cohort equally well, does not affect H, which leaves linear trends out.
- **One effect for all ages.** H assumes that a cohort’s excess is the same at 25 and at 70. The three groups are seen at different ages, so this assumption carries the comparison.
- **Steady trends are invisible.** A penalty that grows evenly from cohort to cohort gives H = 0. This is the price of using only what the data can tell.
- **A smooth arch counts as an excess.** H is positive whenever the cohorts studied lie above the line, even without a clear peak there. Look at the curve H(c) and at strict H, not only at the number.
- **H reads smooth curves, and not everyone accepts that.** Jones et al. (2022) also leave linear trends out, but they read only sudden jumps from one cohort to the next. A smooth curve, they say, cannot be interpreted without its linear part. They are right that an unknown slope can turn a peak into a pause in a steady decline, so H cannot say that mortality was higher than in earlier cohorts. But the comparison with the groups on both sides is the same whatever the slope is, and that is the only reading we give it. Strict H and the test with different speeds by age are for the other risk, a smooth curve that does not come from cohorts.
- **Small shared effects are understated** where deaths are few. In the selected cohorts, H finds only about half of a small effect shared by every cause.
- **H is not a count of excess deaths,** and its contributions cannot be read as deaths or years of life.
- **The selection sees only part of the cohorts.** It cannot place a low or a peak outside groups centred on 1930 to 1969, and its size depends on the width of nine cohorts.
- **H cannot say which side is the unusual one.** Most advantages could be the shadow of the penalties around them. So say “advantaged relative to their neighbours”, never that a cohort is unusual by itself.
- **Most falls begin at the limit of the data.** Their size, and the causes at that end, may change with more years or ages.
- **Sudden waves were tested only for HIV/AIDS and overdose.** A wave of deaths that hits some ages in certain years can be read as a cohort effect. HIV/AIDS has its own term in the models of the selected cohorts. For overdose we gave each age band its own period curve, in the six populations where it adds at least 0.5 points to the main rise. The cohort part stays above zero in all six. In US men it adds 0.9 points to the rise (95% interval 0.7 to 1.1), the same as with one period curve for all ages. Suicide, liver cirrhosis and the other causes were not tested this way.
- **Migration can enter H.** The people who die in a country are not a closed cohort: some were born elsewhere, and some born there died abroad (Murphy 2009). If migration differs between cohorts and migrants have lower or higher mortality, H includes the difference. We have not measured it.
- **The error in the population is known only in part.** It is measured from the difference between two sources, so an error that both share is counted only through the minimum we set. It is included for the selected cohorts, but not for cohorts 1946–1964, for single causes or in the simulated tests, which take the population as exact.

### Questions for discussion

1. Are weights from both sides of the comparison the right ones? They measure a penalty and an advantage in the same way, but they no longer answer “what did these cohorts die from”, and they include only the ages observed so far.
2. Should every table show a second set of weights next to the main one?
3. How should an age-varying effect be checked, given that H cannot show it?
4. Is the ICD-10 step the right size? It could be tested against published comparability ratios.
5. Where a reader needs a statement about all-cause mortality, is G with its range enough?
6. Are groups of nine cohorts the right width? Wider groups would leave out the most recent cohorts.
7. Can the falls be seen in full? That needs cohorts born before 1917, so earlier years or ages above 79.

## Notation, code and sources

| Symbol | Meaning |
| --- | --- |
| a, p, c | Age, period (year) and birth cohort, c = p − a |
| k | Cause of death |
| C(c) | Cohort bend of a cause: its cohort effect without the straight line |
| Δ | Effect of a cause: boom cohorts minus the line between their neighbours |
| w | Weight of a cause: half its share of the deaths of the cohorts studied plus a quarter of its share in each neighbouring group |
| H(c), H | Weighted average of the C(c); the same average of the Δ |
| b | Coefficient of c² when a quadratic curve is fitted to H(c) over cohorts 1915–1995 |
| Strict H | H + 441 b: H without its quadratic trend over cohorts |
| Fall, rise | Change in H between two selected groups of opposite sign, with the same weights at both ends |
| s(c) | Cause shares of cohort c itself, used by G |

**Code in the apc\_cod repository:** H is defined in `code/index_functions.R` and computed in `code/33_index_main.R`; strict H is computed in `code/45_strict_H.R`. The method comparison is in `code/35b_all_methods_contrast.R` and `code/35d_method_scorecard.R`, and the five artificial causes in `code/43_artificial_causes.R` and `code/43b_artificial_scores.R`. The tests on real deaths and on other kinds of model are in `code/35e_neutral_tests.R`, `code/35f_neutral_scores.R` and `code/35g_neutral_checks.R`, and the test with different speeds by age in `code/35h_age_speed.R`. The figures and worked examples here come from `code/42_H_method_figures.R`, which stops if H, strict H, the split, the tilt test of figure 2 or the example of different speeds by age fails to reproduce.

**Weights in the code:** the scripts use the weights of step 3 when the environment variable `H_WEIGHTS` is `symmetric`, and the names of their tables then end in `_sym`. Without it they use the former weights, those of cohorts 1946–1964 alone. `code/46_general_H.R` computes H for any group of cohorts, and `code/47_symmetric_scores.R` repeats the scores with the weights of step 3.

**Selection in the code:** `code/49_dynamic_cohorts.R` fits the models with the HIV/AIDS term, selects the cohorts and splits their H into causes. The script `code/50_dynamic_false_alarms.R` tests the selection on simulated deaths, and `code/51_dynamic_split_test.R` tests the split into causes. Their results are the tables `output/tables/dynamic_*.csv`.

**Falls and rises in the code:** `code/53_cohort_turns.R` selects the advantaged and the penalised groups with one rule, computes the falls and rises, and runs their tests. Its results are the tables `output/tables/turns_*.csv` and figures 6 and 7. `code/59_population_error.R` adds the error in the population to the bands (tables `output/tables/poperr_*.csv`), and `code/60_population_sources.R` compares the sources for Latin America. Scripts 54 to 58 cover the Latin American cluster, and script 62 compares the two clusters.

**Deaths of despair in the code:** `code/80_despair_causes.R` adds up overdose, suicide and cirrhosis in the selected post-war penalties. Its results are the tables `output/tables/despair_*.csv`.

**Period curves by age band in the code:** `code/70_period_beside_cohort.R` runs the test for HIV/AIDS and overdose. Its results are the tables `output/tables/period_ages*.csv`, explained in the supplement of the refinement report.

**PCi in the code:** `code/52_pci_comparison.R` runs PCi on the real deaths and on the simulated deaths of the two scripts above. Its results are the tables `output/tables/pci_*.csv`.

**Sources.** Descriptions of published methods follow the project’s method comparison (`docs/refinement_report.html`); check the papers before citing.

- Acosta E, Gagnon A, Ouellette N, Bourbeau RR, Nepomuceno MR, van Raalte AA (2020). [The boomer penalty](https://doi.org/10.4054/mpidr-wp-2020-003). MPIDR WP-2020-003.
- Alvarez JA, Aburto JM, Canudas-Romo V (2020). [Latin American convergence and divergence towards the mortality profiles of developed countries](https://doi.org/10.1080/00324728.2019.1614651). Population Studies 74(1).
- Andrade FR, Menezes FS, Oliveira MM, et al. (2022). [Effects of age, period, and birth cohort on homicide mortality in the city of São Paulo, Brazil, from 1996 to 2015](https://doi.org/10.1590/0102-311X00254220). Cadernos de Saúde Pública 38(1).
- Blanpain N (2020). La mortalité stagne à l’âge adulte pour les générations nées entre 1941 et 1955. INSEE, working paper F2020-04.
- Borges LF, Souza ER, Ribeiro AP, et al. (2019). [Male homicides in two regions of Brazil](https://doi.org/10.1590/0102-311X00008719). In Portuguese. Cadernos de Saúde Pública 35(12).
- Calazans JA, Queiroz BL (2020). [The adult mortality profile by cause of death in 10 Latin American countries](https://doi.org/10.26633/RPSP.2020.1). Revista Panamericana de Salud Pública 44.
- Camarda CG, Eilers PHC, Gampe J (2016). [Sums of smooth exponentials to decompose complex series of counts](https://doi.org/10.1177/1471082X16641796). Statistical Modelling 16(4).
- Carstensen B (2007). Age-period-cohort models for the Lexis diagram. Statistics in Medicine 26.
- Case A, Deaton A (2015). [Rising morbidity and mortality in midlife among white non-Hispanic Americans](https://doi.org/10.1073/pnas.1518393112). PNAS 112(49).
- Case A, Deaton A (2017). [Mortality and morbidity in the 21st century](https://doi.org/10.1353/eca.2017.0005). Brookings Papers on Economic Activity 2017(1).
- Castilla J, Pollán M, López-Abente G (1997). [The AIDS epidemic among Spanish drug users](https://doi.org/10.2105/ajph.87.5.770). American Journal of Public Health 87(5).
- Chauvel L, Leist AK, Ponomarenko V (2016). [Testing persistence of cohort effects in the epidemiology of suicide](https://doi.org/10.1371/journal.pone.0158538). PLoS ONE 11(7).
- Díaz G, Debón A, Giner-Bosch V (2018). [Mortality forecasting in Colombia from abridged life tables by sex](https://doi.org/10.1186/s41118-018-0038-6). Genus 74:15.
- Díaz MP, Icaza G, Núñez L, Pou SA (2020). [Gastric cancer mortality trends in the Southern Cone](https://doi.org/10.1038/s41598-020-58539-w). Scientific Reports 10:1526.
- Dowd JB, Angus C, Zajacova A, Tilstra AM (2023). [Comparing trends in mid-life “deaths of despair” in the USA, Canada and UK, 2001–2019](https://doi.org/10.1136/bmjopen-2022-069905). BMJ Open 13(8).
- Fosse E, Winship C (2019). [Analyzing age-period-cohort data: a review and critique](https://doi.org/10.1146/annurev-soc-073018-022616). Annual Review of Sociology 45.
- Franco-Marina F, Lazcano-Ponce E, López-Carrillo L (2009). [Breast cancer mortality in Mexico: an age-period-cohort analysis](https://doi.org/10.1590/S0036-36342009000800005). Salud Pública de México 51(suppl 2).
- Gelman A, Auerbach J (2016). [Age-aggregation bias in mortality trends](https://doi.org/10.1073/pnas.1523465113). Letter. PNAS 113(7).
- Graziani R, Nigri A (2026). [An age-period-cohort model in a Dirichlet framework](https://doi.org/10.1016/j.insmatheco.2025.103194). Insurance: Mathematics and Economics 126.
- Holford TR (1983). The estimation of age, period and cohort effects for vital rates. Biometrics 39.
- Huang X, Keyes KM, Li G (2018). [Increasing prescription opioid and heroin overdose mortality in the United States, 1999–2014](https://doi.org/10.2105/AJPH.2017.304142). American Journal of Public Health 108(1).
- Janssen F, Kunst AE (2005). [Cohort patterns in mortality trends among the elderly in seven European countries, 1950–99](https://doi.org/10.1093/ije/dyi123). International Journal of Epidemiology 34(5).
- Jones PM, Minton J, Bell A (2022). [Methods for disentangling period and cohort changes in mortality risk over the twentieth century](https://doi.org/10.1007/s11135-022-01498-3). Quality & Quantity 57.
- Kraus L, Østhus S, Amundsen EJ, et al. (2015). [Changes in mortality due to major alcohol-related diseases in four Nordic countries, France and Germany](https://doi.org/10.1111/add.12989). Addiction 110(9).
- Lee RD, Carter LR (1992). Modeling and forecasting U.S. mortality. Journal of the American Statistical Association 87(419).
- Luo L, Hodges JS (2020). [The age-period-cohort-interaction model](https://doi.org/10.1177/0049124119882451). Sociological Methods & Research 51(3).
- MacMinn R, Weber F (2009). Select birth cohorts. Discussion paper 2009-03, University of Munich.
- Masters RK, Tilstra AM, Simon DH (2017). [Mortality from suicide, chronic liver disease, and drug poisonings among middle-aged U.S. White men and women](https://doi.org/10.1080/19485565.2016.1248892). Biodemography and Social Biology 63(1).
- Masters RK, Tilstra AM, Simon DH (2018). [Explaining recent mortality trends among younger and middle-aged White Americans](https://doi.org/10.1093/ije/dyx127). International Journal of Epidemiology 47(1).
- Miech R, Koester S, Dorsey-Holliman B (2011). [Increasing US mortality due to accidental poisoning: the role of the baby boom cohort](https://doi.org/10.1111/j.1360-0443.2010.03332.x). Addiction 106(4).
- Murphy M (2009). [The “golden generations” in historical context](https://doi.org/10.1017/s1357321700005559). British Actuarial Journal 15(S1).
- Murphy M (2010). [Reexamining the dominance of birth cohort effects on mortality](https://doi.org/10.1111/j.1728-4457.2010.00334.x). Population and Development Review 36(2).
- Muszyńska-Spielauer M (2026). [Why life expectancy improvements slowed](https://doi.org/10.1186/s41118-026-00303-5). Genus, article in press.
- Palloni A, Souza L (2013). [The fragility of the future and the tug of the past](https://doi.org/10.4054/DemRes.2013.29.21). Demographic Research 29(21).
- Pampel FC (2005). [Diffusion, cohort change, and social patterns of smoking](https://doi.org/10.1016/j.ssresearch.2003.12.003). Social Science Research 34(1).
- Parkinson J, Minton J, Lewsey J, Bouttell J, McCartney G (2018). [Drug-related deaths in Scotland 1979–2013](https://doi.org/10.1186/s12889-018-5267-2). BMC Public Health 18:357.
- Redondo Lourés C, Cairns AJG (2021). [Cause of death specific cohort effects in U.S. mortality](https://doi.org/10.1016/j.insmatheco.2021.03.026). Insurance: Mathematics and Economics.
- Reynolds N (2019). The broad decline in health and human capital of Americans born after 1947. Working paper. Published in 2025 in [AER: Insights](https://doi.org/10.1257/aeri.20230588); its numbers may differ.
- Santos J, Meira KC, Camacho AR, et al. (2018). [Mortality due to acute myocardial infarction in Brazil and its geographical regions](https://doi.org/10.1590/1413-81232018235.16092016). In Portuguese. Ciência & Saúde Coletiva 23(5).
- Sauer T, Ebeling M, Rau R (2018). [The fateful cohorts](https://doi.org/10.2105/AJPH.2018.304671). Letter. American Journal of Public Health 108(10).
- Souza MC, Vasconcelos AGG, Cruz OG (2012). [Trends in lung cancer mortality in Brazil from the 1980s into the early 21st century](https://doi.org/10.1590/S0102-311X2012000100003). Cadernos de Saúde Pública 28(1).
- Thun M, Peto R, Boreham J, Lopez AD (2012). [Stages of the cigarette epidemic on entering its second century](https://doi.org/10.1136/tobaccocontrol-2011-050294). Tobacco Control 21(2).
- Tilstra AM, Simon DH, Masters RK (2021). [Trends in “deaths of despair” among working-aged White and Black Americans, 1990–2017](https://doi.org/10.1093/aje/kwab088). American Journal of Epidemiology 190(9).
- Valdes B (2013). [Demographic analysis of AIDS mortality in Spain](https://doi.org/10.3917/popu.1303.0539). Population (English edition) 68(3).
- Vallin J, Meslé F (2004). [Convergences and divergences in mortality](https://doi.org/10.4054/DemRes.2004.S2.2). Demographic Research Special Collection 2(2).
- Verdecchia A, Mariotto A, Capocaccia R, Mariotti S (1994). An age and period reconstruction of the HIV epidemic in Italy. International Journal of Epidemiology 23. Not read, cited from Castilla et al.
- Verhulst A, Beltrán-Sánchez H, Palloni A (2019). [Impact of delayed effects on human old-age mortality](https://doi.org/10.4054/DemRes.2019.40.41). Demographic Research 40(41).
- Villegas AM, Bajekal M, Haberman S (2023). [On the decomposition of mortality models into causes of death](https://www.researchgate.net/publication/367238452_On_the_decomposition_of_mortality_models_into_causes_of_death). Society of Actuaries.
- Zang E, Zheng H, Yang YC, Land KC (2019). [Recent trends in US mortality in early and middle adulthood](https://doi.org/10.1093/ije/dyy255). International Journal of Epidemiology 48(3).

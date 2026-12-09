# Follicle-cycle specification (Phase 0 deliverable 0.1) — DRAFT

**Status:** draft, 2026-12-09. Not reviewed by a domain expert. Every number below is
either sourced (with what was read: abstract or full text) or marked **ASSUMPTION**.
Nothing here is biologically reviewed.

## 1. Scope

The cycle of a single terminal scalp hair follicle in healthy adult human scalp, and of a
population of independently cycling follicles (D4). Miniaturisation, disease and
interventions come later and change parameters of this cycle, not its structure.

## 2. States and transitions

| State | Meaning | Visible hair? | Leaves by |
|---|---|---|---|
| anagen | growth | yes | → catagen |
| catagen | regression | yes | → telogen |
| telogen | rest; club hair retained | yes | shedding event, then → latency |
| latency (kenogen) | empty follicle before the next anagen | no | → anagen |

Shedding is an event, not a state (D1, [decisions.md](decisions.md)). Each follicle keeps
its identity and history across cycles: cycle count and cumulative variables persist;
only time-in-phase resets on phase entry.

Sources for the structure: R1 (review); R2 (full text) and Courtois 1994/1995 (PMIDs
8003330, 7756156; abstracts only) for the latency phase in human scalp.

## 3. Parameters

### 3.1 Primary source: R2 (full text read, owner-supplied PDF, 2026-12-09)

Halloy et al. 2000 analysed the Courtois phototrichogram cohort: 10 male volunteers,
balding and not balding; about 100 follicles in a 1 cm² scalp area per subject,
photographed once a month for 144 months; about 9,000 cycles from about 930 follicles.
Subjects 1, 2 and 3 of R2 are subjects A, F and G of Courtois et al. 1994.

Measured duration statistics, in months, as reported (R2, Fig. 2A–C, Fig. 3 and Fig. 4
legends; text p. 8329–8330):

| Subject | Status (Hamilton) | Anagen μ / σ | Telogen μ / σ | Latency μ / σ |
|---|---|---|---|---|
| 1 | not balding | 16.91 / 19.49 | 1.79 / 0.82 | 5.23 / 5.18 |
| 2 | balding | 5.16 / 4.50 (text: 5.12) | 2.09 / 1.06 | 3.53 / 5.43 |
| 3 | balding | 6.49 / 10.16 | 2.17 / 1.11 | 4.56 / 9.57 |

Values for the other seven subjects were used by the authors but not published ("data
not shown").

**What these numbers are, and caveats recorded for review:**

1. **Telogen includes catagen.** Catagen lasts under a month and cannot be told apart
   from telogen at monthly sampling, so R2 lumps it into T. R2's T is our catagen +
   telogen.
2. **Monthly resolution.** Durations are in whole months; phases shorter than a month
   (in particular short latencies) can be missed, and R2's model sets every phase's
   minimum duration to one month.
3. **Distribution family.** R2 models each phase's duration as log-normal (its Eq. 1)
   and notes that the model under-weights the 1–2 month durations present in the data.
4. **Ambiguity in μ and σ.** R2 calls σ the "variance", yet the figure labels and the
   remark that "the variance is of the order of the mean" for A and L read more
   naturally as a standard deviation; and Eq. 1 is written with μ and σ as log-scale
   parameters, while the values inserted are arithmetic statistics of durations in
   months (the simulated histograms reproduce means of 17.32 vs. 16.91 for A, so the
   implementation must have converted). **We take μ as the arithmetic mean and σ as the
   standard deviation of the duration, and moment-match the log-normal.** An expert
   should confirm; the alternative (σ = variance) changes the spreads, not the means.
5. **Anagen is much shorter than the textbook figure.** Subject 1 (not balding) has a
   mean anagen of 16.9 months (about 1.4 years), not "about 3 years". Its spread is large
   (coefficient of variation about 1.15). This is one person's 1 cm² sample, site not
   stated in R2.
6. **Spread.** For A and L the standard deviation is about the size of the mean; for T
   it is about half the mean. A coefficient of variation near 1 is also what an
   exponential distribution has; the histogram shape (mode at 1–2 months, long tail),
   not the CV alone, is what argues against it.

### 3.2 Parameter table for the healthy-scalp model

| Parameter | Value | Unit | Status | Source |
|---|---|---|---|---|
| Anagen duration | log-normal, mean 16.91, SD 19.49 | month | calibration data (one subject) | R2, subject 1 |
| Catagen + telogen duration | log-normal, mean 1.79, SD 0.82 | month | calibration data (one subject) | R2, subject 1 |
| Catagen share of the C+T interval | catagen log-normal mean 0.5, SD 0.15; telogen mean 1.29, SD 0.806 (the remainder of R2's C+T mean and variance) | month | **ASSUMPTION** (no human data at monthly resolution; 0.5 month ≈ the textbook two weeks); catagen is kept as a state so that premature anagen → catagen entry (telogen effluvium) is representable | — |
| Latency duration | log-normal, mean 5.23, SD 5.18 | month | calibration data (one subject) | R2, subject 1 |
| Minimum phase duration | none in the model; R2's 1-month floor is a sampling artefact, so observables are compared at monthly resolution instead | — | decision, see D2 | R2 |
| Follicle independence | independent | — | **ASSUMPTION** (D4); R2 makes the same assumption | R2 |
| Follicles per scalp | about 10⁵ | — | order of magnitude | R2 (introduction, no primary citation) |
| Month | 1/12 Julian year (30.44 days) | — | convention (R2 does not define it) | — |
| Telogen-effluvium trigger | anagen → catagen hazard × 30 for 7 days | — | **ASSUMPTION**: sets the size of the response, not its timing | — |
| Textbook values (anagen ≈ 3 years, catagen ≈ 2 weeks, telogen ≈ 3 months, no latency) | — | — | **ASSUMPTION**, used only for the zero-latency oracle consistency check | Phase 0 plan §5.3 |

Subjects 2 and 3 (balding) are reserved for A4 (androgenetic alopecia); they are not used
for the healthy model.

Secondary values seen while searching, **not used as parameters**: a clinical reference
text gives anagen "almost 4 years", rest "about 4 months", about 85 % anagen and 15 %
telogen (Hughes et al., StatPearls, PMID 28613598, abstract). R2's primary data
disagree with the anagen figure by a factor of about 2.8 for its non-balding subject.

## 4. What is needed to finish this document

1. ~~R2 full text~~ (read 2026-12-09). Still wanted: Courtois 1994/1995 full texts
   (the other seven subjects, and the scalp site), and a source for catagen duration in
   human scalp.
2. More than one healthy subject: one person's 1 cm² sample is the entire healthy
   calibration set, which is too thin to call the model representative.
3. Expert review of the state structure, the μ/σ interpretation (§3.1 item 4) and the
   parameter table.

Until then, A2's engine, mechanisms and tests proceed with the parameter table marked as
assumptions, which keeps every model built on it visibly unreviewed.

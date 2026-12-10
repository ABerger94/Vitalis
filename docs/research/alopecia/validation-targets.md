# Validation targets (Phase 0 deliverable 0.3) — FROZEN 2026-12-09

**Status:** the calibration / held-out split below is **frozen** as of the commit that
introduced this line. Held-out targets are never used for fitting, and the split is not
re-made after results are seen. New targets may be added later only as additional
held-out targets, and only before any simulation is compared with them.

**Deviation recorded:** the plan asks for at least five human-scalp targets before
freezing. Four independent held-out targets exist (T1, H1–H3). The owner cannot obtain
the Courtois 1994/1995 full texts or a classic primary telogen-effluvium source, so the
split is frozen now (freezing early is strictly safer against post-hoc tuning) and the
missing fifth target is an open gap reported at the A2 exit gate.

Each target: value, uncertainty, species, site, method, sample, source, and what was
read.

## Candidates

| # | Quantity | Value | Context | Method | Source (read) | Proposed set |
|---|---|---|---|---|---|---|
| T1 | Telogen fraction, healthy adult male vertex | 17.8 ± 2.8 % | human, scalp vertex, healthy adult men; n not stated in abstract | phototrichogram | R14 (abstract, truncated) | **held-out** |
| T2 | Hair density, healthy adult male vertex | 204 ± 10 hairs/cm² | as T1 | phototrichogram | as T1 | not a cycle target (needs a follicle-density model); recorded for A3/A4 |
| C1 | Phase-duration statistics, non-balding man (A, C+T, L) | see follicle-cycle-spec §3.1 | human scalp, 1 cm², ~100 follicles, 144 months | phototrichogram, monthly | R2, subject 1 (full text) | **calibration** |
| C2 | Phase-duration statistics, two balding men | see follicle-cycle-spec §3.1 | as C1 | as C1 | R2, subjects 2 and 3 | calibration for A4 only |
| H1 | Lag from trigger (fever onset) to telogen-effluvium hair loss, post-SARS-CoV-2 pneumonia | 68.4 days (women 72.4, men 54.0); SD not reported | human scalp, adults after hospitalization, n = 30 of 96 | prospective, monthly dermatological evaluation (resolution about 30 days) | R12 (full text) | **held-out** |
| H2 | Lag from infection onset to hair-loss complaint, SARS-CoV-2-associated TE | 64.8 ± 25.6 days | human scalp, adults, n = 52 | retrospective; lag truncated at about 90 days by the PCR-within-3-months inclusion rule | R13 (full text) | **held-out** |
| H3 | Lag from trigger to hair-loss complaint, TE due to other causes | 133.5 ± 5.8 days (SD as printed) | human scalp, adults, n = 40, heterogeneous triggers | retrospective | R13 (full text) | **held-out** (weak: trigger timing self-reported and heterogeneous) |
| — | Phase-fraction time courses (R2 Fig. 4) | — | same follicles as C1/C2 | — | R2 | **not a validation target**: derived from the same data as C1/C2, so agreement is a consistency check of the renewal model, not independent validation |

Comparing T1 with C1: with C1's means, the renewal model predicts a stationary
non-growing fraction (C+T) of about 1.79 / (16.91 + 1.79 + 5.23) ≈ 7.5 % of follicles, or
about 9.6 % of follicles that hold a visible hair. T1 reports 17.8 ± 2.8 %. Either the
definitions differ (T1's measurement interval and what counts as "telogen") or one
subject's 1 cm² sample is not representative. This disagreement is recorded now, before
any fitting, so that it cannot be tuned away later.

T1's "telogen" in a phototrichogram means non-growing hairs over a measurement interval,
which may include catagen; the observable compared with it must use the same definition.

### What the held-out lag targets test

The healthy calibration (C1) fixes the catagen + telogen duration at a mean of 1.79
months (about 54 days) before any telogen-effluvium data are used. A trigger that pushes
anagen follicles into catagen should then produce shedding after roughly that interval,
plus the delay until loss is noticed (R13 measures complaint, not onset). H1–H3 therefore
test a prediction of the calibrated healthy model rather than a fit. Comparisons must
state which time origin (trigger, fever, discharge) and which end point (shedding onset,
noticed loss, complaint) they model.

## Open gaps

- More healthy subjects: R2 publishes one non-balding subject. The Courtois 1994/1995
  full texts, which may hold the rest, are unavailable to the owner and to this
  environment (permanent unless another route appears).
- Independent held-out targets: so far only T1, whose definition must be matched.
- Telogen-effluvium **peak and recovery** in humans from a primary source (H1–H3 give
  the onset lag only). A classic primary source is unavailable to the owner; recovery
  is therefore not validated in A2, and the exit gate reports it as blocked.
- A fifth independent target (see the deviation above).
- Daily shedding counts in healthy scalp from a primary source.

Where no held-out human data exist for a quantity, it is recorded here as **blocked**
and the corresponding exit-gate comparison reports that, instead of a pass.

## A5 targets: alopecia areata (added and frozen 2026-12-09, before any A5 model existed)

These targets were added under the rule above: they are held-out only, and they were
written before any areata simulation was built or run. Sources were checked
bibliographically in Europe PMC by the AI assistant. The registry is in
[references.md](references.md), R20–R24. Text in **what was read** says whether the full
text or only the abstract was read.

### Observable definitions (fixed now, so they cannot be chosen after the results)

- **Hair-bearing follicle:** a follicle that holds a hair, i.e. it is in anagen,
  catagen or telogen and its hair has not been shed. Follicles in latency (empty
  after shedding) do not count. A newly re-entered anagen follicle counts at once,
  although a visible new hair takes weeks to emerge. This is a known bias towards
  earlier regrowth, and comparisons must report it.
- **Hair loss** L(t) = 1 − H(t) / H₀, where H is the number of hair-bearing
  follicles and H₀ is the healthy, pre-disease value. This is the model's analogue
  of SALT / 100 (the percentage of scalp without hair).
- **Loss of benefit** (as defined in R24): L rises by more than 0.20 above its value
  at the moment immune suppression is withdrawn.
- **Regrowth fraction** R(t) = (L(t₀) − L(t)) / L(t₀), measured from the start t₀ of
  immune suppression.
- A single simulated scalp stands for the **median patient** of a trial population.
  This mapping is an assumption, recorded with every comparison: the trials report
  proportions of patients, not one scalp's time course.

### Targets

| # | Quantity | Value | Context | Method | Source (what was read) | Acceptance criterion | Set |
|---|---|---|---|---|---|---|---|
| AA1 | Time from withdrawal of JAK inhibition to loss of benefit, in responders | 0 % had lost benefit at 4 weeks, 10–11 % at 8 weeks, 50–60 % by 24 weeks and 80 % by 100 weeks (n = 40 withdrawn) | human, severe AA (SALT ≥ 50 at entry), responders (SALT ≤ 20) after 52 weeks of baricitinib | randomized withdrawal; SALT at scheduled visits (LOCF) | R24 (full text, open access) | median patient: no loss of benefit by 4 weeks, and loss of benefit after 8 and by 24 weeks of withdrawal; i.e. the model's time to loss of benefit lies in (8, 24] weeks | **held-out** |
| AA2 | Time from stopping JAK inhibition to relapse | "relapse in 8.5 weeks" (statistic and n of responders not given in the abstract) | human, AA with > 50 % scalp loss, AT and AU; tofacitinib for 3 months; 66 treated, 32 % with ≥ 50 % SALT improvement | open-label, single arm | R22 (abstract only) | the AA1 time to loss of benefit lies within a factor of 2 of 8.5 weeks (4.25–17 weeks) | **held-out** (weak: statistic unstated) |
| AA3 | Regrowth during sustained JAK inhibition | 9 of 12 patients reached ≥ 50 % regrowth by the end of 3–6 months of drug; responders averaged 92 % regrowth | human, moderate-to-severe AA; ruxolitinib | open-label pilot, n = 12 | R21 (abstract only; full text not retrievable here) | from a scalp with established loss, R ≥ 0.5 within 26 weeks of the start of suppression | **held-out** (weak: small, open-label; duration 3–6 months not resolved per patient) |
| AA4 | Persistence without intervention | 3.3–6.2 % of placebo patients reached SALT ≤ 20 at week 36 | human, severe AA (SALT ≥ 50), no improvement in the 6 months before entry; n = 1200 over two trials | randomized, placebo-controlled phase 3 | R23 (abstract only) | median patient: with immune activity unchanged, L stays above 0.20 for 36 weeks from a state of L ≥ 0.5 | **held-out** |
| AA5 | Cycle-phase shift during attack | subacute stage: fewer anagen and more catagen and telogen hairs; recovery: more terminal anagen hairs and no inflammation | human scalp biopsies, 50 consecutive new AA patients, horizontal sections | histology, follicle counts | R20 (abstract only) | direction only: during attack, the anagen fraction falls and the catagen + telogen fraction rises relative to healthy; during recovery, the anagen fraction rises while the inflammatory signal falls towards its healthy level | **held-out** (qualitative) |
| — | Time from onset of immune attack to shedding, in humans in vivo | — | — | — | none found | **blocked**: no primary human in vivo time course. The human-scalp xenograft transfer of Gilhar et al. 1998 (J Clin Invest 101:62–67, PMID 9421466) shows that T cells cause the loss, but its abstract gives no timing and its full text could not be retrieved |
| — | Chronic stage: miniaturized hairs increase (R20) | — | — | — | R20 | **not compared**: A5 does not couple areata to the A4 miniaturization state; recorded as a limitation |

### What these targets test, and what they do not

- AA1 and AA2 test the **relapse** direction: with immune activity restored, hair loss
  returns, and not instantly. A2's calibrated healthy cycle already fixes catagen +
  telogen at about 7.8 weeks (C1: 1.79 months), before any areata parameter is chosen.
- AA3 tests **recovery** when immune activity decreases. AA4 tests that the disease
  state persists without intervention.
- None of the targets constrains the absolute level of any immune signal. The immune
  layer stays on a relative scale. The JAK inhibition in AA1–AA3 enters the model as a
  perturbation of JAK/STAT signalling. The model is not a pharmacological model of
  baricitinib, ruxolitinib or tofacitinib, and no dose is represented.
- Patient heterogeneity (responders and non-responders) is outside the model. Only
  the median-patient mapping above is compared.

## Adoption draft — TE recovery candidate targets (NOT ADOPTED, prepared 2026-12-10)

**Status: ADOPTION DRAFT ONLY. These are NOT part of the frozen registry above.**
Adoption is the owner's decision (findings-2026-12-09.md §3). Until Alek enters them
through the freeze/adoption process, **no simulation is compared against them**, and they
do not count toward any exit gate. They are written here, in the registry format, only so
the endpoint definitions are ready for his decision. They would enter as **held-out**
targets if adopted. Sources are literature-scout values as read from the cited published
summaries; neither is yet registered in `references.md`.

### Endpoint definitions (what a model observable would have to match, if adopted)

- **TE episode duration** (for TD1): model time from the shedding-rate peak to recovery,
  where recovery uses the codebase convention already in `shedding_response` — the first
  interval where the excess shedding rate over control stays at or below 3 Poisson SE of
  the control expectation for 4 consecutive intervals (28 days). This matches the model's
  existing, measured recovery observable (~94 days after a single trigger; findings §5).
  Note the unit mismatch to resolve before adoption: the JAAD endpoint is *shedding-episode
  duration* measured clinically (monthly follow-up, ~30-day resolution), not the
  peak-to-recovery interval as defined here; the two are close but not identical.
- **Complete regrowth** (for TD2): requires a **visible-hair observable** the model does not
  yet define — regrowth is later than cessation of shedding. A hair-bearing-follicle
  fraction returning to within a stated band of its pre-trigger baseline would be the
  analogue, but the band and the emergence delay (a re-entered anagen follicle shows a
  visible hair only weeks later) must be fixed **before** adoption, not after. Flagged as
  blocked on that definition.

### Draft targets

| # | Quantity | Value (as read) | Context | Method | Source (what was read) | Acceptance criterion (if adopted) | Set |
|---|---|---|---|---|---|---|---|
| TD1 | Median duration of acute TE episode | median **47.5 days** (IQR 45, range 12–100) | human scalp, post-COVID-19 acute TE; only patients followed monthly until recovery eligible; small brief-report cohort | prospective, monthly follow-up to recovery | JAAD 2021, "Time of onset and duration of post-COVID-19 acute telogen effluvium" (S0190-9622(21)02149-6) — published summary | model's peak-to-recovery interval (above) lies within the IQR of 47.5 days, once the duration-vs-episode-duration definition mismatch is resolved | **candidate held-out (NOT ADOPTED)** |
| TD2 | Cumulative complete regrowth after acute TE | **81%** by 6 months (20.7% by 3 months; 7.5% chronic) | human, 77 severe-COVID inpatients, 53 with TE; prospective | clinical assessment of regrowth at 3 and 6 months | Damevska et al. 2024, *Acta Dermatovenerol Croat* 32(1):33–38 (PMID 38946185) — published summary | **blocked**: needs a visible-hair observable definition (above) frozen before any comparison; endpoint is regrowth, later than shedding cessation | **candidate held-out (NOT ADOPTED, def. pending)** |

### Why not adopted now

- Adoption is Alek's call, and the frozen rule requires it to happen **before** any
  comparison, so that agreement cannot be manufactured post hoc.
- TD1 has a real definition mismatch (clinical episode duration vs the model's
  peak-to-recovery interval) to settle first.
- TD2 needs a visible-hair observable the model does not have; defining it after seeing
  results would defeat the held-out discipline.
- The still-unfilled gap from A2 — a human TE **shedding-rate / phase-fraction time
  course** from a primary source (the "peak" half) — remains open; these two endpoints do
  not fill it.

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

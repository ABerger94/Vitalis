# Validation targets (Phase 0 deliverable 0.3) — DRAFT, NOT FROZEN

**Status:** draft, 2026-12-09. The calibration / held-out split is **not frozen**: the
plan requires at least five human-scalp targets before freezing. Nothing may be fitted to any target until the split is frozen and
committed.

Each target: value, uncertainty, species, site, method, sample, source, and what was
read.

## Candidates

| # | Quantity | Value | Context | Method | Source (read) | Proposed set |
|---|---|---|---|---|---|---|
| T1 | Telogen fraction, healthy adult male vertex | 17.8 ± 2.8 % | human, scalp vertex, healthy adult men; n not stated in abstract | phototrichogram | Friedel et al. 1989, Ann Dermatol Venereol, PMID 2688520 (abstract, truncated) | held-out |
| T2 | Hair density, healthy adult male vertex | 204 ± 10 hairs/cm² | as T1 | phototrichogram | as T1 | not a cycle target (needs a follicle-density model); recorded for A3/A4 |
| C1 | Phase-duration statistics, non-balding man (A, C+T, L) | see follicle-cycle-spec §3.1 | human scalp, 1 cm², ~100 follicles, 144 months | phototrichogram, monthly | R2, subject 1 (full text) | **calibration** |
| C2 | Phase-duration statistics, two balding men | see follicle-cycle-spec §3.1 | as C1 | as C1 | R2, subjects 2 and 3 | calibration for A4 only |
| — | Phase-fraction time courses (R2 Fig. 4) | — | same follicles as C1/C2 | — | R2 | **not a validation target**: derived from the same data as C1/C2, so agreement is a consistency check of the renewal model, not independent validation |

Comparing T1 with C1: with C1's means, the renewal model predicts a stationary
non-growing fraction (C+T) of about 1.79 / (16.91 + 1.79 + 5.23) ≈ 7.5 % of follicles, or
about 9.6 % of follicles that hold a visible hair. T1 reports 17.8 ± 2.8 %. Either the
definitions differ (T1's measurement interval and what counts as "telogen") or one
subject's 1 cm² sample is not representative. This disagreement is recorded now, before
any fitting, so that it cannot be tuned away later.

T1's "telogen" in a phototrichogram means non-growing hairs over a measurement interval,
which may include catagen; the observable compared with it must use the same definition.

## Needed before freezing (blockers)

- More healthy subjects: R2 publishes one non-balding subject; Courtois 1994/1995
  (PMIDs 8003330, 7756156) may hold the rest. Full texts not readable from this
  environment.
- Independent held-out targets: so far only T1, whose definition must be matched.
- Telogen-effluvium time course in humans (onset lag after a trigger, peak shedding,
  recovery time) from a primary source. R7 (review) and Kligman's original telogen
  effluvium work are candidates; the Kligman paper was not found in Europe PMC by the
  searches run so far.
- Daily shedding counts in healthy scalp from a primary source.

Where no held-out human data exist for a quantity, it is recorded here as **blocked**
and the corresponding exit-gate comparison reports that, instead of a pass.

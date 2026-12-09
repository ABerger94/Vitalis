# Alopecia platform buildout log

The resume point for the campaign in [full-buildout-plan.md](full-buildout-plan.md).
One entry per milestone: what shipped, tests run, assumptions introduced, blockers,
deviations from the plan and why. Newest entries last.

## Campaign setup (2026-12-09)

Owner decisions on the plan review:

- Work continues on `claude/vitalis-tech-spec-9v0fnm`, kept in sync with `main`.
- One pull request per milestone.
- The assistant may perform **bibliographic** verification of references against
  Europe PMC / PubMed. That checks that a publication exists as cited; it does not
  assess whether the publication supports a claim (an evidence assessment, recorded with
  the citing component) and it is never a biological review.

Plan corrections made on review (see the plan's diff): section cross-references (§11 →
§13), branch and PR protocol, the UNIT_POPULATION engine path (shares the agent engine's
exact-event core, selected by representation), A7 ordering before A4, the A4
sensitivity test's precondition, A3 tissue mechanisms built on demand, frozen targets
for A5, and D3 designed in A2.

Environment: Europe PMC (`www.ebi.ac.uk`) and PubMed E-utilities
(`eutils.ncbi.nlm.nih.gov`) were added to the session's network allowlist with the
owner's approval.

Reference registry: R1–R8, R10 and R11 bibliographically verified against Europe PMC
(R9 was already verified by the owner). All 11 matched as cited; full citations and
identifiers are in [references.md](references.md). No evidence assessment yet.

## A2 — Healthy follicle cycle and telogen effluvium

*In progress.*

- Phase 0 drafts: [follicle-cycle-spec.md](follicle-cycle-spec.md) (0.1) and
  [validation-targets.md](validation-targets.md) (0.3, not frozen); decisions D1, D3–D5
  recorded in [decisions.md](decisions.md); D2 open.
- **D1 changed the plan's default reasoning:** primary human sources (R2; Courtois
  1994/1995) describe a latency (kenogen) phase between shedding and the next anagen,
  lengthened in AGA and ageing. Shedding is an event; latency is a phase.
- **Blocker (data):** per-phase human duration data are in full texts that are not
  readable from this environment (R2, Courtois 1994/1995, R1 are not open access).
  Two target candidates found (Friedel 1989, abstract). The owner can unblock this by
  supplying the full texts. Engine, mechanism and test work in A2 proceeds with
  parameters marked as assumptions.
- **R2 full text supplied by the owner** (not committed: copyright). Extracted per-phase
  duration statistics for three subjects; healthy calibration set = subject 1. D2
  decided: log-normal durations as age-dependent hazards (Erlang cannot represent
  CV ≥ 1 with a non-zero mode). Recorded before any fitting: subject 1's renewal
  telogen fraction (≈ 7.5–9.6 %) disagrees with Friedel's 17.8 ± 2.8 %, and its mean
  anagen (16.9 months) is far below the textbook 3 years.
- Remaining data blockers: more healthy subjects (Courtois full texts), catagen
  duration, human telogen-effluvium time course, independent held-out targets (≥ 5).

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

*Code complete 2026-12-09; milestone PR #7 open.*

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
- The owner cannot obtain the Courtois 1994/1995 full texts or a classic primary TE
  source. Open-access substitutes found and read: R12 (Monari 2022, prospective, TE lag
  68.4 days after fever) and R13 (Kazan 2024: SARS-CoV-2 TE lag 64.8 ± 25.6 days; other
  causes 133.5 ± 5.8 days). Added R12–R14 to the registry (bibliographically verified).
- **Validation targets frozen** with 4 independent held-out targets (T1, H1–H3) instead
  of the plan's 5: a recorded deviation. The TE lag is a genuine out-of-sample test:
  the healthy calibration (C+T ≈ 54 days) predicts it before any TE data are used.
- Remaining data gaps (reported at the exit gate, not blocking code): one healthy
  subject only; no catagen duration; no primary TE peak/recovery data; fifth target.
- Next: A2 code (categorical state, UNIT_POPULATION, STATE_TRANSITION mechanisms,
  `until` interventions with D3, observables, models, tests).

### A2 code (2026-12-09)

Shipped (one execution path per representation; the cell-population and molecular paths
are unchanged):

- **Typed state:** `StateVariableSpec.kind` (continuous / categorical) and `values`,
  omitted when default. `Representation.UNIT_POPULATION` (time, length and
  dimensionless variables). `ExecutionType.STATE_TRANSITION`, `SolverKind.UNIT_EVENTS`.
  `MechanismBinding.transition` (source, target, optional counted event), omitted when
  unset; the structure check rejects a transition on a non-transition mechanism and
  vice versa. Time units `week`, `month` (1/12 Julian year) and `year`.
- **Mechanisms** (`domain/mechanisms/library/state_transition.py`):
  `vitalis.state.lognormal_transition@1.0.0` (moment-matched mean and SD, optional
  `hazard_multiplier`) and `vitalis.state.constant_hazard_transition@1.0.0`; each gives
  H, h, the inverse of H and a length-biased sampler.
- **Compiler and engine** (`simulation/units/`): population ⊃ unit with one categorical
  variable; initial count plus `initial_state` (`stationary` or a named state). Exact
  event sampling against Exp(1) thresholds with accumulated hazard kept across
  parameter changes; closed-form inversion for one exit, bracketed root finding for
  competing exits, exit chosen in proportion to the hazards. Vectorized rounds;
  segments and checkpoints as in the other engines; resume is bit-identical.
- **Interventions:** `until` on `Intervention` (parsed as `... at X until Y`), D3 as
  implemented (decisions.md). Parameter targets `<binding>.<parameter>`.
- **Outputs:** per-state counts and cumulative event counts; per-unit snapshots (state,
  phase age, event counts; first and last by default, `snapshot_every` for more);
  optional sojourn table (`record_sojourns`, with censoring and left-truncation flags).
- **Observables:** `fraction`, `rate`, `peak_rate_time`, `return_to(f)`.
- **Models:** `biology/hair/cycle.py` (R2 subject 1, evidence-linked with parameter
  sources), `biology/hair/telogen_effluvium.py` (trigger as a sustained intervention;
  shedding-response analysis), `biology/units.py` (generic builder). CLI `hair-demo`.
- **UI:** Construct's Add-entity dialog declares the named states of a structure; Simulate
  and Construct suggest the representation from the model's structure; Discover shows
  state shares as bars and sojourn summaries; time units up to years.
- **Tests:** `tests/scientific/test_unit_populations.py` (13 oracle checks),
  `tests/unit/test_unit_population_types.py` (15), two UI tests.
- **Validation:** [a2-validation-report.md](a2-validation-report.md). Renewal oracles
  pass. T1 not reproduced (predicted before simulation). TE shedding lag emerges at
  about 52 days (mean) / 45 days (peak) against H1 68.4 and H2 64.8 ± 25.6 days (shorter;
  end points differ), H3 not reproduced. TE recovery **blocked** on data. One lag
  definition was replaced after the first comparison (bias from clipped noise); both are
  reported.

Deviations from the plan, and why:

- Mechanism module is `state_transition.py`, not `hair_cycle.py`: the contracts are
  generic (any named-state unit), and hair specifics live in the model.
- Persistent history is identity plus per-unit event counts (the cycle count is the
  shedding count); phase-local state (entry time, accumulated hazard, threshold) resets
  on entry. Declared persistent *continuous* unit variables (e.g. follicle size) are
  deferred to A4, where miniaturization first needs them; the engine already separates
  phase-local from persistent state.
- Sojourns reuse the result's per-individual `lineage` table (columns differ from cell
  lineage) rather than a new store table, so persistence needs no schema change.
- Sensitivity treats unit populations as stochastic (replicate-aware), like cells.

### A3 code (2026-12-09)

Shipped (exit gate met: a follicle with the full compartment graph and all 16 cell
populations gives the same `data_hash`, event log and metadata as the A2 follicle for
the same seed, with and without a telogen-effluvium trigger; existing suites unchanged;
A2 results checked bit-identical against `main` for the stationary cycle, the TE trigger
and a competing-exit model). Semantics: decision D6.

- **Typed state:** `StateKind` adds `count` and `boolean`; `StateVariableSpec` adds
  `valid_range`, `uncertainty` and `evidence_ids`, all omitted when unset (existing
  documents keep their hashes).
- **Transition updates:** `StateTransition.updates` (`StateUpdate`: set / add /
  multiply one unit variable), omitted when empty; overridable as
  `<binding>.<update name>` (overrides and sensitivity).
- **Mechanisms:** bridgeable `vitalis.state.lognormal_transition@1.1.0` and
  `constant_hazard_transition@1.1.0` (1.0.0 unchanged; hashes pinned by a test);
  `fixed_duration_transition@1.0.0`; `below_threshold_transition@1.0.0` and
  `above_threshold_transition@1.0.0` (port `watch`).
- **Compiler:** unit variables from the unit's containment tree, shared environment
  variables, update and bridge validation (units, ranges, kinds, aggregation, bridgeable
  targets, no value-and-bridge), threshold units, exclusive fixed durations; the
  stationary start ignores threshold exits not met at the start.
- **Engine:** per-unit variable array; per-unit parameter arrays only for bridged
  parameters (unbridged models take the A2 float path, so their draws and outputs are
  unchanged); updates at firing with clip counts; threshold exits; environment
  interventions with D3; checkpoints and resume carry it all (bit-identical, tested).
  Outputs add `<population>.<entity>.<variable> (mean)` and environment columns, and
  per-unit snapshot columns, only when the model has them.
- **Hair:** `biology/hair/ontology.py`: spec §4 compartments and cell populations as a
  selectable containment graph (`add_anatomy`), and `add_structural_state` (the AGA
  hook): relative follicle diameter, shaft diameter (on the hair-shaft compartment),
  anagen-duration modifier and a cycle count, updated at re-entry into anagen by
  caller-supplied factors; the modifier scales anagen's mean and SD through two
  per-follicle bridges (ASSUMPTION: constant CV). No factor values are asserted: they
  are A4's calibration. The follicle's biological scale is corrected to `tissue` so it
  can contain compartments (results unchanged; the model hash changes).
- **Generic builder:** `biology/units.py` takes compartments, variables (unit,
  compartment, environment), updates, bridges, fixed and threshold transitions.
- **Tests:** `tests/scientific/test_compartments.py` (11: exit gate x2, exact update
  oracle against each follicle's history, KS of bridged anagen durations by cycle,
  statistical match at modifier 1, exact fixed durations and rescheduling, immediate
  threshold exits, environment window against the Markov-chain solution, rejected
  interventions, resume x2); `tests/unit/test_typed_state.py` (14).

Deviations from the plan, and why:

- No vector variables and no separate "event-driven" kind: nothing needs a vector yet,
  and per-unit event counts already record events.
- No `interacts_with` edges in the anatomy: an interaction is a biological claim and
  enters with the module that cites evidence for it. The surrounding dermis is the
  shared environment (D4), not a per-follicle compartment.
- Compartment variables change only at transitions; continuous compartment dynamics and
  local signalling, tissue mechanisms, branch probabilities and delayed effects are
  built when A4/A5 first need them (built-on-demand rule).
- Initial values are the same for every unit; heterogeneity is A4's.
- Next: A4 (androgenetic alopecia) on this state.
- Merged to `main` as PR #8 (2026-12-09).

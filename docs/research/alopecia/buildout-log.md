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

## A4 — Androgenetic alopecia

### A4 code (2026-12-09)

Shipped. The exit gate is met; details are in [models/aga.md](models/aga.md):

- **Emergence.** Miniaturization emerges from the mechanism. Every follicle's diameter,
  shaft diameter and anagen modifier match the exact oracle min(1, g_i/setpoint)^cycles_i,
  where g_i is computed independently from that follicle's own receptor and enzyme
  values. No per-cycle factor is scripted.
- **Direction.** Anagen shortening under elevated androgen signalling matches C2's
  direction. Male balding profile: mean anagen falls from 14.3 to 8.2 months between
  years 0–2 and 6–10. At double testosterone it falls from 11.3 to 2.7. The occipital
  site stays at about 16 months. C2's balding subjects show 5.2 and 6.5 months against
  16.9 for the non-balding subject. The model is not calibrated to C2.
- **Discrepancies, documented.** In R2, the balding subjects' latency is shorter and
  their telogen slightly longer; the model changes anagen only. C2 is cross-sectional.

What was built:

- **Engine: transition rules (decision D7).** `ExecutionType.TRANSITION_RULE`
  mechanisms run at a binding's transition after its updates, in dependency order.
  - Inputs may be unit or environment variables. Outputs are continuous unit variables.
  - All variables are dimensionless.
  - Conflicts and cycles are compile errors.
  - Clips are counted (`clipped_rule_values`).
  - The result metadata lists each rule: what it reads, what it writes, and its
    transition.
- **Per-unit starting spreads.** An `InitialDistribution(kind="lognormal", cv)` on an
  initial condition is omitted when unset. Spreads are drawn after all other initial
  draws, so existing models are unchanged. They are rejected outside unit populations,
  for environment variables, and under a stationary start when the variable feeds a
  bridge or a threshold. Initial overrides keep the spread.
- **Sensitivity.** `local_sensitivity` takes initial-value targets
  (`<entity>:<variable>`).
- **Mechanisms (registered, 1.0.0):** `vitalis.hair.androgen_conversion`,
  `receptor_activation`, `papilla_response`, `miniaturization`.
- **Model:** `biology/hair/diseases/aga.py`.
  - Systemic testosterone (environment, exposure).
  - Per-follicle 5-alpha-reductase (outer root sheath) and androgen receptor (dermal
    papilla), log-normal with CV 0.2. These are the sensitivity.
  - DHT, receptor activation and growth signal as derived papilla variables.
  - Profiles: occipital, male balding, female frontal.
  - The threshold setpoint.
  - Observables: diameter and shaft-diameter distributions, functional fraction, growth
    output, and anagen durations by window.
  - `sensitivity` against competing drivers, and `sweep`.
  - Evidence records R4, R10 and R15–R19, with context, bibliographic verification and
    species-transfer annotations. Every rule parameter has an assumption source.
- **Tests.**
  - `tests/scientific/test_aga.py` (12): exact oracle ×2, progressive and bimodal
    sizes, direction against C2, regional and exposure ordering, sensitivity ranking
    against competitors, monotone sweeps, bit-identical resume, rule ordering and
    errors, distribution checks, setpoint, provenance.
  - `tests/unit/test_transition_rules.py` (9).
  - A2/A3 digests (stationary cycle, TE trigger, competing hazards) are unchanged
    against `main`.

Sensitivity result, reported as found: the DHT pathway is among the dominant drivers.
Receptor content ranks 3rd of 12, with |S| = 2.4. It is not the top driver: the assumed
threshold (setpoint) and the Wnt drive rank above it. Testosterone, 5-alpha-reductase
and the conversion constant cannot be told apart, because they enter only as a product.

Assumptions introduced (all flagged in code and in the model card):

- the relative scale and unit parameter values;
- the threshold at receptor 1.25;
- CV 0.2;
- the power-law response per cycle;
- the cap at terminal size;
- the functional cut-off at 0.5;
- growth output as shaft cross-section.

Deviations from the plan, and why:

- **No sweep machinery.** The plan names the project sweep machinery. A4 adds a
  model-level `sweep` helper instead, because the project sweep needs a stored
  experiment; the helper uses the same overrides. Hooking AGA into a project experiment
  is left for A8's intervention work.
- **Lumped signalling.** TGF-β/BMP, PGD2 and DKK1 are two lumped terms rather than
  separate pathways. The cited evidence supports directions, not separate kinetics.
- **Rules only at transitions.** No within-phase signalling, which D6/D7 keep for now.
- **Female frontal profile.** It does not miniaturize under the assumed threshold.
  This is reported, not tuned away.
- **Next:** A5 (alopecia areata and immune signalling).
- Merged to `main` as PR #9 (2026-12-09).

## A5 — Alopecia areata and immune signalling

### A5 targets (2026-12-09)

- Frozen in `validation-targets.md` (commit 55620a7) before any model code: AA1–AA5,
  from R20–R24.
- Blocked: human attack-to-shedding timing. No source with timing was found.
- Not compared: chronic-stage miniaturization.

### A5 code (2026-12-09)

**Engine: decision D8.**
- Environment rules (`environment_rule`) compute derived shared variables. They are
  ordered and re-evaluated at the start, after interventions and on resume.
  Interventions on derived variables are rejected.
- The stationary start ignores exits whose rate is zero at time zero, and states
  reachable only through them start empty.
- The A2/A3 digests (hair, TE, competing hazards) are unchanged.

**Library.**
- `domain/mechanisms/library/immune.py` adds `jak_stat_signalling`,
  `interferon_response`, `cytotoxic_activity` and `privilege_restoration`.
- Each is normalized to 1 at the disease reference.
- Immune suppression (JAK) and restored regulation act through different terms.

**Model.**
- `biology/hair/diseases/areata.py`: privilege collapse, restoration, cytotoxic attack
  and premature catagen added to the A2 cycle, each rate bridged from a shared signal.
- Observables: hair loss, phase fractions, immune infiltration, inflammatory signal,
  viability.
- Interventions: onset, JAK inhibition and restored regulation, each over a window.
- Model card: `models/areata.md`. References R25–R27 added.

**Protocol.** Model and protocol were committed before comparison (b85d180). The first
comparison exposed a protocol defect in AA5: it compared the suppressed signal with
itself. The fix reads the "before" values from the untreated run. No parameters
changed, and the model card records it.

**Results** (seeds 1–5, all pass):

| Target | Result |
|---|---|
| AA4 | minimum L 0.50–0.52 over 36 weeks |
| AA3 | R ≈ 0.80 at 26 weeks |
| AA1/AA2 | relapse lag 9 weeks |
| AA5 | directions hold |

The AA1 margin is thin: the lag is 9 weeks against a lower bound of 8, and doubling
the collapse rate makes AA1 fail at that boundary. A robustness table in the model card
reports this. It follows the band-reporting lesson of `findings-2026-12-09.md` §1.

**Tests.**
- `tests/scientific/test_areata.py` (11), covering:
  - targets × 3 seeds, and attack ordering;
  - healthy start matching A2;
  - the exact signal oracle and exponential sojourns;
  - remission and relapse on re-challenge;
  - suppression and regulation acting through distinct terms;
  - rejection of interventions on derived variables;
  - bit-identical resume.
- `tests/unit/test_environment_rules.py` (6).

**Assumptions introduced:**
- all four transition rates;
- the JAK capacity left (10 %);
- the IFN-γ drive as an input, with the feedback loop lumped;
- the anagen clock restarting on restoration;
- shared, kinetics-free signals.

**Deviations from the plan:**
- No explicit T-cell population or recruitment kinetics; signals are quasi-steady
  (D8).
- No coupling to the A4 structural state.

**Owner findings note** (`findings-2026-12-09.md`, agent-run, unreviewed) was merged
into this branch. Its A7 implications are carried forward:
- anchor or band the AGA threshold;
- do not tune to C2 and then cite C2;
- the TE recovery candidates stay **not adopted** until entered as held-out targets.

**Next:** A6 (effluvium, injury and scarring modules, and fibrosis).
- Merged to `main` as PR #10 (2026-12-09).

## A6 — Effluvium, injury, scarring and fibrosis

### A6 code (2026-12-09)

**Fibrosis library** (`domain/mechanisms/library/fibrosis.py`): environment rules
(decision D8), each normalized to 1 at the fibrotic reference:
- `tgf_beta_signalling`, `fibroblast_activation`, `ecm_remodelling` (net ECM = production
  / degradation), `niche_injury`.
- Anti-fibrotic levers: TGF-β blockade, raised MMP degradation, niche protection.

**Decision D9** (`decisions.md`): reversibility lives in the follicle state machine, not
in environment dynamics. Reversible change = a state with a path back to the cycle;
permanent change = an absorbing state with no exit. The library stays quasi-steady and
memoryless; the environment is unchanged (D4/D8), so existing models stay bit-identical.

**Scarring module** (`biology/hair/diseases/scarring.py`, `models/scarring.md`):
- states `inflamed` and `niche_damaged` (reversible) and `scarred` (absorbing);
- rates bridged from the fibrosis signals; two subtypes (`lymphocytic`, `neutrophilic`)
  as distinct rate configurations (R28);
- the four research outcomes reported **separately** (`OutcomeClasses`): prevent damage,
  preserve survivors, restore viable follicles, and regenerate lost ones — the last is
  **0 by construction** (absorbing state), never merged into a score.

**Injury module** (`biology/hair/diseases/injury.py`, `models/injury.md`):
- anagen effluvium: `injured_matrix` (reversible) and `lost` (absorbing, = secondary
  fibrosis);
- scenarios `toxic_insult` (transient, full recovery) and `traction` (sustained, partly
  permanent); extensible injury-mechanism interface over two inputs.

**Reproduced disease-associated behavior** (exit gate — reproduce ≥1 behavior or a
documented failure analysis):
- scarring: progressive, irreversible loss untreated; neutrophilic more destructive than
  lymphocytic; early anti-inflammatory prevents damage but cannot reverse scarring;
  viable follicles recover while scarred do not.
- injury: toxic pulse → ~70% peak shedding then full recovery; shedding is prompt
  (~3 days) while the hair-loss peak lags months (regrowth cycle); traction → ~35%
  permanent loss; `persistence` = 0 loses no follicle.

**References** R28–R33 added (Europe PMC bibliographic verification; abstracts only;
directions/natural history only, every rate an assumption).

**Tests.**
- `tests/scientific/test_scarring.py` (9): progressive/irreversible loss, intervention
  prevents but cannot reverse, healthy start matches A2 with disease states empty, exact
  fibrosis-rule oracle, viable recovery vs frozen scarred, subtype contrast, the four
  outcomes with regeneration zero, derived-intervention rejection, bit-identical resume.
- `tests/scientific/test_injury.py` (7): reversible toxic effluvium, permanent traction
  loss, prompt shedding with delayed regrowth, healthy baseline, persistence switch,
  absorbing `lost`, bit-identical resume.
- `tests/unit/test_fibrosis_rules.py` (5): registration, normalization, zero without
  drive, anti-fibrotic levers, optional ports.
- A2/A3/A4/A5 digests and suites unchanged.

**Deviations from the plan:**
- Fibrosis is quasi-steady, not an integrated ECM mass (D9); persistence is a follicle
  state.
- No explicit immune populations in scarring; subtypes are rate configurations (the
  lymphocytic subtype could later be driven by the A5 immune library).
- The injury `lost` state is a single absorbing transition, not the full fibrosis
  pathway; the two modules compose for mechanistic secondary fibrosis.

**Next:** A7 (evidence ingestion and calibration), carrying the findings-note lessons
(anchor/band the AGA threshold; do not tune to C2 then cite C2; TE recovery candidates
stay not adopted until registered as held-out targets).
- Merged to `main` as PR #11 (2026-12-09). Full suite on the merge: 457 passed,
  1 skipped.

## A7 — Evidence ingestion and calibration

**Goal.** Bring real outside data into the engine with full provenance, make automated
extraction *propose* (never trust) claims, and add calibration tooling that fits against
the frozen calibration set only — all demonstrated end-to-end on one real dataset. See
D10 and `evidence-pipeline.md`.

**Evidence schema completion (additive, hashes bit-identical).**
- `domain/evidence.py`: three optional `EvidenceContext` fields (disease subtype,
  biological population, conditions) added to reach the Phase 0 schema, with a serializer
  that omits them when unset so existing content hashes are unchanged.
- `domain/component_provenance.py`: new `CalibrationProvenance` (method, dataset, fit time,
  `value_low`/`value_high` range) and a `calibration` field on `ParameterSource`, both
  omitted when unset. A fitted parameter must name its calibration dataset in
  `evidence_ids`.

**Ingestion pipeline (`src/vitalis/evidence/`).**
- `provenance.py`: `SourceProvenance`, `DataLayer` (raw/normalized/derived),
  `Transformation`; raw payload hash kept so layers stay distinguishable.
- `ingestion.py`: `Transport` protocol with a live `UrllibTransport` (proxy + CA bundle,
  generic User-Agent, https-only) and a fixture-backed `RecordingTransport`; deterministic
  Europe PMC and GEO URL builders.
- `normalization.py`: `normalize_europepmc` → `EvidenceRecord` with bibliographic-identity
  verification only (no claim, empty `supported_claims`); `normalize_geo` → normalized
  `DatasetRecord` (metadata only, transformation history, missing-data policy).
- `datasets.py`: idempotent `DatasetRegistry`, `DatasetConflict` on a different record
  under the same id, versions preserved side by side.
- `claims.py`: eight distinct evidence classes; `classify()` requires a context and never
  returns `ESTABLISHED_HUMAN`; `propose_claims` emits claims at status PROPOSED, left
  unclassified when there is no context; repetition never promotes.
- `quality.py`: `qc_dataset` — nine checks on a normalized dataset record.
- `calibration.py`: `fit_parameter` (bounded, uncertainty as a range) with a
  `FitResult.provenance()` writing back a calibration-sourced `ParameterSource`;
  `audit_parameter_sources` flags any parameter citing outside the calibration set.
- `demo.py` + CLI `evidence-demo`: the full chain on one dataset.

**Exit gate met.** `python -m vitalis evidence-demo --offline --fixtures tests/data/evidence`
runs the real dataset **GSE66664** (balding vs non-balding dermal papilla, NCBI GEO) with
its linked publication (PMID 27060448, JID 2016) end-to-end: dataset with full provenance
→ bibliographically verified publication → QC PASS (9 checks) → one claim at status
PROPOSED, unclassified pending review → **CLEAN** calibration audit of the healthy cycle
(4 evidence-backed parameters resting on calibration source C1/R2 only, 4 assumptions,
0 offenders). A negative control with an empty calibration set flags all four evidence
parameters as offenders, so the audit is doing real work. References R34.

**Hard rule enforced in code.** Automated ingestion only proposes; a claim becomes trusted
only through an A1 human review record. The AI assistant creates no review records and
marks nothing accepted (D10).

**Tests.**
- `tests/unit/test_evidence_schema.py` (6): additive context fields omitted-when-unset and
  hash-stable; `CalibrationProvenance` range validation; `ParameterSource` calibration
  xor/validator rules.
- `tests/integration/test_evidence_pipeline.py` (7): GEO normalize + provenance layers,
  publication bibliographic verification, registry idempotency + conflict, QC pass, claims
  only ever PROPOSED, repetition does not promote, full offline demo.
- Captured real fixtures in `tests/data/evidence/` (GEO esummary + Europe PMC core JSON)
  keep the suite offline. A1–A6 digests and suites unchanged.

**Deviations from the plan.**
- GEO ingestion is metadata only (no expression matrix / derived layer yet); the record
  states this in its `units` field. The `derived` layer exists in the schema for later
  milestones.
- The dataset registry covers the registry/provenance/QC contract for all source types;
  only the GEO path has a live normalizer at this milestone. Other source types
  (single-cell, spatial, proteomics, pathway DBs, trial results) register through the same
  `DatasetRecord` contract when their normalizers land.

**Next:** A8 (interventions + discovery), carrying forward the findings-note lessons the
A7 audit now enforces mechanically (calibration-set-only fitting; held-out targets stay
held out; TE recovery candidates remain not adopted until registered as held-out targets).

## A8 — Interventions and discovery (docs-first boundary, 2026-12-10)

**Docs-first deliverables written, no A8 code yet** (reporting at the boundary as asked):

- `sprint-a8-plan.md`: intervention-contract design (a provenance-bearing description that
  compiles down to the existing `Intervention` events and `ExperimentCondition` overrides —
  no second experiment system); the eight perturbation types mapped to existing model
  handles with their timed/static nature; discovery extensions (global sensitivity,
  uncertainty propagation, multi-objective, model comparison, robustness, combination
  analysis, active experiment selection); the multi-criteria ranking rule (no single
  composite; a poorly-supported large effect cannot outrank a robust smaller one without a
  written explanation); and the language rule (no "treatment"/"therapy"/"effective" except
  in explicit negation, enforced by a test).
- `decisions.md` **D11** (PROPOSED, awaiting Alek): AGA setpoint semantics, absolute vs
  relative. Proposes **absolute** as the default with reasoning, lists options A/B/C, and
  states the interim rule A8 enforces — every AGA result carries a mandatory
  `setpoint_reading` label, and the two readings are never averaged or quoted side by side
  unlabeled. The "shrunk follicle never regrows" reversal question is flagged as a separate
  open design item, not settled.
- `aa-chronicity-design.md`: a per-follicle chronicity/damage variable for areata, to give
  the model the memory Milk's JAK-timing test showed it lacks (start time changes nothing:
  no damage accumulator, quasi-steady signals D8, non-scarring). Draft validation targets
  CH1–CH3 (duration→response gradient) **frozen 2026-12-10, held-out candidates, NOT in the
  trusted registry, NOT compared** until adopted.
- `validation-targets.md`: TE recovery **adoption draft** (TD1 JAAD 2021 median 47.5 d;
  TD2 Damevska 2024 81% regrowth by 6 mo) in registry format, **NOT ADOPTED, NOT compared**;
  adoption is Alek's decision.

**Scope decision (AA chronicity).** Adding the chronicity variable is a **model change**
to areata with its own freeze-before-code targets and exit gate — a milestone-sized unit,
**not** a rider on A8. It is **not built inside A8**. Recommendation: a separate milestone
(A8.5 or folded into A9), scheduled by Alek. A8 proceeds as planned on the models as they
exist. This is the scope expansion flagged in the plan.

**Carried forward unchanged:** the findings-note lessons the A7 audit now enforces
mechanically (calibration-set-only fitting; held-out targets stay held out; TE recovery
candidates remain not adopted).

**Owner rulings (Alek, 2026-12-10).** (1) D11: **ADOPT A (absolute)** — setpoint is a
follicle property, fixed at build; conditions: band-reporting ×0.85–1.15 stays mandatory
until the value is anchored, static overrides stay available always labeled `relative`, and
the A4 model card relabels its override sensitivity as relative-reading (done). (2) AA
chronicity: **confirmed a separate milestone, sequenced immediately after A8, before A9**;
A8's AA example runs on the current no-memory model with the limitation stated. (3) TD1/TD2:
**ADOPTED as held-out** (R35/R36), TD2's "complete regrowth" observable pinned at adoption;
no comparison runs in A8. (4) `sprint-a8-plan.md` **signed off**, with active experiment
selection protected if any discovery extension must slip.

**Next:** A8 code under the signed-off plan (task #53); report at the exit gate.

## A8 — Interventions + discovery (code), 2026-12-10

Built on the signed-off plan. No second experiment system: every intervention and
combination runs through `ExperimentDefinition` / `ExperimentCondition`.

- **Contract.** `domain/intervention.py`: `InterventionContract` (frozen, `extra="forbid"`,
  omit-when-unset serializer so existing hashes are untouched) with the required
  provenance fields, the eight-way `PerturbationType`, `InterventionKind` (timed/static),
  `SetpointReading` (D11), `ValidationStatus` (never `validated`), `DoseResponsePoint`,
  `OffTargetEffect`, `forbidden_language()` (language rule, line-based with negation
  markers), and `combine()` (merges pieces; raises on a conflicting override or on mixing
  setpoint readings). A validator enforces timed-xor-static and the language rule.
- **Discovery extensions** (`discovery/`), each a pure function of a `predict` callable so
  it tests on a cheap surrogate and reuses on the real model via
  `evaluator.py::ModelEvaluator`: `global_sensitivity.py` (Sobol S1/ST + bootstrap SE),
  `uncertainty.py` (Monte-Carlo propagation to a distribution, never a point),
  `multi_objective.py` (Pareto front), `comparison.py` (model comparison),
  `robustness.py` (fragility from paired samples), `combinations.py`
  (additive/synergy/sub-additive/antagonism), `active_selection.py` (cheapest
  discriminating experiment — *protected*), `ranking.py` (multi-criteria, no single
  composite; mandatory written explanation on any effect-vs-support inversion; the
  not-separated band uses combined SE in **quadrature**, and an always-present
  `order_rationale`).
- **Worked examples** (`biology/hair/interventions/`): one per family
  (`aga`/`areata`/`effluvium`) built on `worked_example.py`, each baseline + two singles +
  combination, reporting effects, uncertainty (replicate spread + optional parameter
  propagation), evidence quality, off-target observables, combination interaction, and the
  ranking rationale. AGA carries the D11 absolute reading and the mandatory ×0.85–1.15
  band; areata states the no-memory limitation; effluvium reports but does not score the TE
  observable against TD1/TD2.
- **CLI.** `vitalis intervention-demo <family>` renders a worked-example report.
- **Tests.** `tests/unit/test_intervention_contract.py`,
  `tests/unit/test_discovery_algorithms.py` (surrogates), and
  `tests/scientific/test_intervention_examples.py` (tiny-scale exit-gate run + the language
  rule over rendered reports).
- **Doc.** `interventions.md` (this milestone's reference), including the three places the
  code departs from the plan sketch (language-test file name; AGA second lever is
  `latency_exit.mean` not the bridged `anagen_exit.mean`; effluvium recovery lever is
  `matrix_recovery.rate`).

**Exit-gate status:** three worked examples run end to end; each report carries
uncertainty, evidence quality and off-target observables; the ranking rationale is always
present and the mandatory demotion explanation is exercised by the areata example (the
combination's larger-but-weaker-evidence effect is demoted below the single JAK lever with
a written reason). Active experiment selection shipped (not slipped).

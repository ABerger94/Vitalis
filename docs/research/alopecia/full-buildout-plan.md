# VITALIS Alopecia Research Platform — Full Buildout Plan for Claude

**Purpose:** One continuous execution campaign for Claude to build the complete alopecia research platform inside ABerger94/Vitalis, from the current baseline (Sprints 1–8 + Sprint A1 governance merged) through the research interface and final validation report — without stopping for redesign between milestones.

**Baseline:** `main` after PR #6 (Sprint A1 merged 2026-12-09). Inputs: specification v1.1 (`docs/research/alopecia/specification.md`), Phase 0 plan + Phase 1 design (`docs/research/alopecia/phase-0-plan.md`), Sprint A1 plan (implemented), Sprint A2 plan (Phase 1: healthy cycle + telogen effluvium), and the v1.0 design document Alek supplied 2026-12-09.

## 0. The honest boundary of "done"

This campaign can finish the **software platform**: models, engines, evidence system, disease modules, intervention framework, discovery tooling, UI, tests, docs, and validation reports.

It cannot finish **biological validation**. No run of this plan may:

- mark any biology `BIOLOGICALLY_REVIEWED` (named human expert only — Claude must never create a `human_expert` review record);
- claim a simulated intervention works, is a treatment, or predicts a clinical outcome;
- present calibration data as validation data.

Where a human expert, a licensed dataset, or a verified source is unavailable, the deliverable is still built — with the gap recorded as an explicit assumption or blocker, never papered over with invented numbers. "Platform complete, biology unreviewed" is the correct end state if no expert review has happened.

## 1. Non-negotiable rules (apply to every milestone)

1. **No fabricated science.** Every parameter has a source in `references.md` (PubMed/Europe PMC verified) or is explicitly flagged `assumption` with a stated rationale. Every citation must be verified before use; an unverifiable citation is not used.
2. **Human scalp is the reference context.** Mouse/in-vitro/organoid evidence is labelled with species and system, carries a species-transfer annotation, and never silently calibrates the human model.
3. **Calibration ≠ validation.** Calibration and held-out validation sets are disjoint, frozen in `validation-targets.md` before fitting, and never re-split after results are seen.
4. **Existing behavior is sacred.** Golden project, Sprint 7 tests, SBML round-trip, and all existing model/experiment hashes stay bit-identical. New fields are omitted when unset. New representations get their own execution paths; existing engines are not re-routed.
5. **No parallel architecture.** Reuse the Living Systems Graph, mechanism contracts, hybrid engine, evidence/provenance, experiment management, sweeps, persistence (SQLite index, Parquet observations). No second simulation engine, no second experiment system.
6. **Provenance on everything.** Every run records model hash, mechanism versions, seed, environment, code fingerprint, parameter sources, intervention definitions, and the review snapshot it ran under. Unreviewed stays visibly unreviewed in every UI surface and report.
7. **Compartment before spatial.** Tissue modeling is compartment-graph based. No 3D geometry, no spatial rendering, no molecular dynamics, no whole-body simulation in this campaign.
8. **Fail loudly.** No silent fidelity reduction, no swallowed validation failures, no arbitrary pass thresholds. Statistical tests use justified tolerances; biological acceptance ranges come from `validation-targets.md` only.

## 2. Execution protocol (how Claude runs this)

- **Branch:** `claude/vitalis-tech-spec-9v0fnm`, kept in sync with `main` (owner decision 2026-12-09; replaces the separate campaign branch).
- **Rhythm per milestone:** implement → targeted tests → full-suite spot check → update docs → commit. Commit messages name the milestone (e.g. `A3: typed tissue state and UNIT_POPULATION engine`).
- **Do not stop between milestones** for approval or redesign. Stop only on: a hard regression that cannot be fixed within the milestone's scope, a missing decision listed in §13 that blocks correctness, or a source/licence blocker. Record the blocker in `docs/research/alopecia/buildout-log.md` and continue with the next unblocked milestone.
- **Keep a buildout log** (`docs/research/alopecia/buildout-log.md`): per milestone — what shipped, tests run and results, assumptions introduced, blockers, deviations from this plan and why.
- **CI green at every commit.** If CI and local disagree (cf. the Sprint 8 SIMD golden-test issue), diagnose to root cause; never loosen a golden test to make CI pass — scope bit-exactness to the recording environment per the established precedent and require 1e-9 agreement elsewhere.
- **Pull requests:** one PR per milestone (owner decision 2026-12-09), each with the full test suite passing and its buildout-log entry. The final PR (A10) carries the final report in §12.
- **Resume point:** a campaign this size spans several sessions. Every milestone ends committed, pushed and logged in `buildout-log.md`, which is where the next session resumes.

## 3. Milestone map

| # | Milestone | Depends on |
|---|---|---|
| A2 | Healthy follicle cycle + telogen effluvium (Phase 0 docs + Phase 1) | A1 (done) |
| A3 | Typed tissue state + compartment tissue foundation | A2 |
| A4 | Androgenetic alopecia module | A3 |
| A5 | Alopecia areata + immune signaling module | A3 |
| A6 | Effluvium/injury/scarring modules + fibrosis | A3 |
| A7 | Evidence ingestion + calibration infrastructure | A2 |
| A8 | Intervention framework + discovery/optimization | A4–A7 |
| A9 | Research interface (Hair Biology area) | A8 |
| A10 | Validation hardening, performance, release + final report | All |

A7's evidence-context completion and calibration tooling are done before A4 (A4–A6 need sourced, calibrated parameters); its dataset registry may run in parallel with A4–A6. Everything else is sequential.

## 4. Milestone A2 — Healthy follicle cycle + telogen effluvium

Execute the Sprint A2 plan as written. Summary of its non-negotiables:

- **Phase 0 documents first:** `follicle-cycle-spec.md` (0.1 — phases, transitions, distributions, parameter table with sources/assumptions; settles exogen-as-phase vs exogen-as-event) and `validation-targets.md` (0.3 — ≥5 human-scalp targets, calibration/held-out split frozen). `references.md` verified for every source used.
- **Domain:** categorical state variables on `StateVariableSpec` (kind + values, never encoded as concentrations); `accepts_state_unit` extended for UNIT_POPULATION only (declared dimensions: time, length, dimensionless); `Representation.UNIT_POPULATION` routed in `simulation/factory.py`.
- **Persistent per-follicle state is mandatory:** identity, cycle count, and cumulative variables survive transitions; only explicitly declared phase-local state (time-in-phase) resets. Transition mechanisms declare reset/carry-forward behavior explicitly.
- **Mechanisms:** `ExecutionType.STATE_TRANSITION` + `domain/mechanisms/library/hair_cycle.py`; hazards λ(a) = f(a)/S(a) for age-dependent durations, Erlang method-of-stages as the alternative; the spec (0.1) chooses per phase, not convenience.
- **Engine:** competing transitions in a UNIT_POPULATION execution path that shares the agent engine's exact-event core (selected by representation, never by re-routing existing models), via integrated hazards + Exp(1) thresholds + relative-hazard cause selection; fresh threshold after each event; existing cell-population path untouched and bit-identical.
- **Interventions:** parameter targets + `until` on `Intervention`, with overlap/composition semantics defined and tested before use (see §13, decision D3).
- **Models:** `biology/hair/cycle.py` (healthy human scalp), `biology/hair/telogen_effluvium.py` (transient trigger → emergent delayed shedding → recovery; the lag is an output to test, never a hardcoded constant).
- **Tests:** renewal-theory oracle (stationary fractions d_i / Σd_j; shedding rate N / Σd_j; exogen semantics per 0.1), KS distribution tests incl. censored observations, textbook baseline consistency (~91/1/8%, ~83 hairs/day at 100k follicles — consistency check only), persistent-history tests, full bit-identical regression gate.

**Exit gate:** healthy model reproduces the oracle and the textbook consistency check; TE response emerges from transitions and is compared against held-out targets (or, where no held-out human data exist, the gap is recorded as a blocker in `validation-targets.md`, never filled with invented targets); regression suite bit-identical.

## 5. Milestone A3 — Typed tissue state + compartment foundation

- **Typed state variables (general):** extend the domain so a state variable declares a physical dimension and semantic type — continuous scalar, continuous vector (only where justified), discrete count, categorical, boolean, event-driven. Each carries unit/dimension, valid range, non-negativity where appropriate, initial condition, optional uncertainty, evidence references. The compiler validates units and mechanism compatibility before execution. Do not weaken existing dimensional validation to make hair models compile.
- **Compartments:** follicle as a compartment graph (bulge/stem-cell niche, hair germ, bulb, dermal papilla, outer root sheath, inner root sheath, perifollicular tissue, surrounding dermis) with explicit containment and interaction relationships. Compartments hold local environment variables and compartment-level signaling.
- **Cell populations:** the §3.1 ontology as composable population definitions (follicular epithelial, mesenchymal, supporting structures, immune populations) — a follicle includes only the populations a model declares; disease modules may add their own.
- **Tissue mechanisms (built on demand):** each kind below is implemented when the first disease milestone needs it, not ahead of use. Extend mechanism contracts with tissue execution semantics — cell migration, recruitment, differentiation, activation, cell-state transitions, compartment transport, matrix deposition, matrix degradation, tissue injury, tissue repair, localized signaling. Each declares supported representations, parameters, units, assumptions, limitations, validation requirements. The existing SPATIAL category is not evidence spatial execution exists; do not treat it as such.
- **Delayed/event-driven mechanisms:** scheduled transitions, state-dependent events, threshold triggers, delayed effects, stochastic transition probabilities, event cancellation/rescheduling — all checkpoint-safe and deterministic under fixed seed and model.
- **State carried across cycles (the AGA hook):** a per-follicle structural state (follicle diameter, shaft diameter, anagen-duration modifier) that transition rules may update at cycle re-entry. A3 builds the mechanism; A4 uses it for miniaturization.

**Exit gate:** a compartmented follicle with typed state simulates and reproduces A2's population results when compartments are collapsed to the A2 configuration; existing suites bit-identical.

## 6. Milestone A4 — Androgenetic alopecia (`biology/hair/diseases/aga.py`)

- **Mechanisms:** local androgen conversion (testosterone → DHT via 5-alpha-reductase activity), androgen receptor abundance/activation, dermal papilla response, downstream growth/inhibitory signaling, Wnt-related growth regulation, TGF-β/BMP interactions where evidence supports them. Androgen exposure and tissue sensitivity are separate variables — systemic concentration alone never determines follicle behavior.
- **Miniaturization:** progressive, per-follicle, carried across cycles via the A3 structural state: each anagen re-entry applies the modeled diameter/duration change; heterogeneity and regional susceptibility are parameters, not global constants.
- **Observables:** follicle diameter distribution, hair shaft diameter distribution, anagen duration, growth output, functional follicle count.
- **Sensitivity:** local sensitivity + the parameter sweep machinery on the DHT pathway; the expected qualitative result (DHT-pathway parameters among the dominant sensitivity drivers) is a test of the model, not an input. It is only a test if the model also contains competing, independently sourced growth drivers (Wnt, TGF-β/BMP, regional susceptibility); a model whose only driver is DHT makes the result tautological.
- **Model card:** `docs/research/alopecia/models/aga.md` — mechanism graph, assumptions, limitations, parameter provenance, validation status.

**Exit gate:** miniaturization emerges over successive cycles from the mechanism (never scripted per-cycle); direction of anagen shortening under elevated DHT signaling matches the sourced expectation in 0.1/0.3 or the discrepancy is documented with analysis.

## 7. Milestone A5 — Alopecia areata + immune signaling

- **Shared immune signaling library** (`domain/mechanisms/library/immune.py`): IFN-γ, IL-15, JAK/STAT, CXCL9/10/11, CD8+ NKG2D+ activity, immune-cell recruitment, cytokine neutralization targets. Immune suppression and restoration of normal immune regulation are distinct mechanisms.
- **Areata module** (`biology/hair/diseases/areata.py`): follicular immune privilege as an explicit state; privilege collapse, cytotoxic recruitment, follicular stress/dystrophy, premature cycle transitions.
- **Observables:** perifollicular immune-cell abundance, inflammatory signaling level, follicle viability, cycle-phase distribution, recovery after immune activity decreases, relapse under renewed inflammatory conditions (both directions must be simulatable).

**Exit gate:** privilege collapse → attack → shedding and remission → recovery both reproduce against targets frozen in `validation-targets.md` before the milestone starts (each target states its acceptance criterion, or is recorded as blocked for lack of human data); relapse is demonstrable under re-challenge.

## 8. Milestone A6 — Effluvium, injury, scarring + fibrosis

- **Anagen effluvium / injury** (`diseases/injury.py`): injury to proliferating matrix cells; mechanical stress (traction), toxic/chemical injury, proliferative-cell injury, persistent injury → secondary fibrosis. Extensible injury-mechanism interface.
- **Telogen effluvium** is already delivered in A2; A6 hardens it with the A3 compartment state and adds trigger classes (systemic, local) as parameterized interventions.
- **Fibrosis library:** fibroblast activation, TGF-β signaling, ECM production/degradation, niche injury. Temporary inflammatory change and persistent fibrotic remodeling are different states with different reversibility.
- **Scarring module** (`diseases/scarring.py`): inflammatory injury, disease-specific immune populations, stem-cell niche damage, loss of functional structures. Lymphocytic and neutrophilic subtypes are distinct configurations where evidence supports mechanistic differences. Outcomes are reported in the spec's four separate classes: prevent further damage / preserve surviving follicles / restore viable follicles / regenerate destroyed structures — never merged into one score.

**Exit gate:** each module has a model card, mechanism graph, sourced assumptions, and at least one reproduced disease-associated behavior or a documented failure analysis.

## 9. Milestone A7 — Evidence ingestion + calibration

- **Evidence context completion:** align `domain/evidence.py` with the Phase 0 schema (species, tissue, anatomical region, disease subtype, biological population, experimental model, assay, sample size, replicate count, time point, conditions, effect direction/magnitude, uncertainty, limitations) — additive only, omitted when unset, no duplicate schema on top of A1's.
- **Evidence classes stay distinct:** established human / human observational / human experimental / animal model / in-vitro / organoid / computational inference / speculative hypothesis. Repetition across papers never auto-promotes a claim. Conflicting evidence is preserved, never overwritten.
- **Ingestion pipeline** (`evidence/ingestion.py`, `normalization.py`, `claims.py`, `quality.py`): PubMed/Europe PMC metadata and bibliographic verification; dataset registry for GEO expression, single-cell, spatial transcriptomics, proteomics, curated pathway databases, published trial results, researcher-supplied datasets. Every import preserves source identifiers, licence, data hash, original units, transformations, provenance. Raw vs normalized vs derived data are always distinguishable; every dataset has stable ID, QC results, missing-data policy, normalization method, transformation history.
- **Hard rule:** automated extraction may *propose* entities and claims. A proposed claim becomes a trusted executable mechanism only through human review (A1 review records). No exceptions.
- **Calibration tooling:** parameter fitting against the frozen calibration set only, with fitted values written back as parameter sources (method, dataset, date) in provenance; uncertainty carried as ranges/distributions, not point values pretending to be exact.

**Exit gate:** at least one real published dataset flows end-to-end (ingest → normalize → claim proposal → review state visible) with full provenance; calibration of the healthy model uses only calibration-set targets, demonstrated by an audit of parameter sources.

## 10. Milestone A8 — Interventions + discovery

- **Intervention contracts:** target entity/mechanism, mechanism of action, perturbation type, magnitude+units, selectivity assumptions, duration, timing, dose-response where supported, off-target effects, evidence references, validation status. Interventions are model perturbations — the words "treatment", "therapy", and "effective" do not appear in outputs except inside explicit negations ("not a clinical finding").
- **Intervention types:** receptor inhibition/activation, enzyme inhibition, gene-expression perturbation, cytokine neutralization, ligand supplementation, cell-population perturbation, matrix-remodeling perturbation, environmental change. Combinations supported through the existing ExperimentDefinition machinery (baseline control, combinations, timed perturbations, replicates, seeds) — no second experiment system.
- **Discovery extensions** (on top of existing 1-/2-parameter sweeps): global sensitivity analysis, parameter uncertainty propagation, multi-objective optimization, model comparison, robustness analysis, intervention-combination analysis, active experiment selection (propose the cheapest experiment that discriminates between two hypotheses).
- **Candidate ranking rule:** ranking weighs predicted effect, uncertainty, evidence quality, and adverse biological effects together. A large predicted effect from a poorly supported model must not outrank a smaller robust result without an explicit written explanation in the report. No single composite success score as the only output — observables are reported individually.

**Exit gate:** a worked example per disease family: baseline vs intervention vs combination, with uncertainty, evidence quality, and off-target observables in the report; ranking explanation present.

## 11. Milestone A9 — Research interface

Extend the existing desktop workspaces; no new workspace architecture. Review status (incl. speculative-component lists and influence) is visible on every surface, per A1.

- **Follicle Explorer:** compartments, cell populations, signaling relationships, live simulation state, cycle phase, evidence behind the selected structure.
- **Disease Laboratory:** select a disease module, configure mechanisms, set biological context, inspect assumptions, run baseline disease simulations, compare against healthy control side-by-side.
- **Pathway Explorer:** pathway networks with activation/inhibition, mechanism definitions, evidence status, disputed relationships flagged, cross-scale connections.
- **Intervention Laboratory:** define interventions, target mechanisms, strength/duration, compare combinations, inspect off-target effects, run controlled experiments.
- **Population & Tissue Viewer:** follicle populations, phase distribution, compartment state, inflammatory/fibrotic burden, hair production trends. (Spatial rendering only if a spatial model exists — it does not in this campaign; do not fake it.)
- **Evidence Center:** source publications, experimental context, supporting/contradicting claims, confidence and limitations, model components depending on each claim.
- **Discover extensions:** disease observables, intervention comparisons, multi-objective results, sensitivity and uncertainty visualization, candidate hypothesis reports.

**Exit gate:** a researcher can construct, simulate, compare, inspect, and reproduce an experiment end-to-end in the UI, and every result screen shows its review/provenance status.

## 12. Milestone A10 — Validation hardening, performance, release

- **Full validation hierarchy, executed and reported:** (1) mechanism math verification, (2) unit/dimensional validation, (3) healthy baseline, (4) hair-cycle behavior, (5) disease-specific reproduction, (6) independent held-out dataset validation, (7) known-intervention reproduction where data exist, (8) robustness under parameter uncertainty. Step (9) — experimental confirmation by qualified collaborators — is out of scope for software; the report states exactly what evidence it would require.
- **Performance:** profile before optimizing; reuse NumPy/SciPy; GUI execution stays asynchronous; experiment workers and result caching reused; tissue models have explicit computational limits with meaningful failure messages; numerical approximations and coupling-step effects recorded. No silent fidelity reduction to make a run finish.
- **Compatibility:** existing projects open unchanged without the extension; new schema fields backward-compatible or migrated explicitly; full regression suite (golden, SBML, hashes) bit-identical.
- **Docs:** spec docs updated to as-built state; one model card per disease module; `buildout-log.md` completed.
- **Final report** (in the PR description and `docs/research/alopecia/buildout-final-report.md`): what was built per milestone; test counts and results; validation results per target with pass/fail against `validation-targets.md`; every assumption introduced, listed; every blocker encountered; the explicit list of what remains UNREVIEWED and what a human expert must still do; known limitations. No cure claims, no efficacy claims.

## 13. Decisions Claude must make and record (not escalate)

Record each in `docs/research/alopecia/decisions.md` with rationale, and proceed:

- **D1 — Exogen:** phase vs shedding event at end of telogen. Default: event, unless 0.1's sources support a finite-duration phase. (Changes the renewal-oracle denominator — the test must match the choice.)
- **D2 — Duration distributions per phase:** age-dependent hazard vs Erlang stages, per phase, from sources; convenience is not a rationale.
- **D3 — Intervention overlap:** designed in A2 together with `until`, because A8 combinations depend on it. Default — overlapping interventions on the same parameter are rejected at validation unless the model explicitly declares a composition rule; simultaneous start/end ordering is start-before-end at equal timestamps; checkpoint restore reconstructs the active set deterministically.
- **D4 — Environment semantics:** default — declared shared parameters, static or externally time-varying per experiment; no follicle-to-follicle coupling in this campaign.
- **D5 — Statistical tolerances:** simulation-vs-oracle tolerances derived from sampling error (standard errors / KS), stated in the test, never round-number percentages.

## 14. Definition of success for the campaign

1. A defensible healthy follicle model, validated against held-out human-scalp targets.
2. Reproducible disease modules for AGA, areata, telogen effluvium, injury, and scarring — each with mechanism graph, assumptions, limitations, and model card.
3. Traceable assumptions everywhere; no parameter without provenance.
4. Intervention comparisons that are reliable, uncertainty-bearing, and never dressed as clinical findings.
5. Robustness demonstrated under parameter uncertainty.
6. Hypotheses out of the discovery tooling that are testable, mechanistically interpretable, and reproducible.
7. Bit-identical behavior for everything that existed before the campaign.
8. A final report an outside researcher could audit end-to-end.

A computational result is a hypothesis, not a clinical finding. The campaign succeeds by making hypotheses cheap to test and impossible to overclaim — not by simulating the most interventions.

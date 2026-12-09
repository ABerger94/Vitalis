# Alopecia research extension: Phase 0 plan and Phase 1 design

**Status:** Decisions adopted 2026-12-09 and recorded in the
[specification v1.1](specification.md). Review by a domain expert is still required
before any biology is labelled reviewed.  
**Baseline:** `main` at 370db79 (Sprint 8 audit merged).  
**Input:** an external audit and specification ("VITALIS Alopecia Research Extension",
v1.0). This document checks that audit against the code, then turns its Phase 0 into
concrete, repository-specific work.

## 1. What this is for, and what it cannot do

VITALIS can become a tool for **building, testing and comparing mechanistic hypotheses**
about why hair follicles stop working, and for ranking which experiments are most worth
doing. It cannot find a cure by itself. A simulated intervention is a hypothesis until a
laboratory confirms it, and any treatment needs clinical trials. The value of the tool lies
in what simulation is good at:
- making assumptions explicit;
- finding contradictions between published findings;
- showing which parameters an outcome is sensitive to;
- proposing the cheapest experiment that would tell two hypotheses apart.

Two consequences shape everything below:
1. **Validation comes before scope.** One follicle model that reproduces known human
   data is worth more than seven disease modules that do not.
2. **A domain expert must review the biology.** Phase 0's acceptance criterion is a
   *reviewed* scientific specification. That reviewer should be a hair-biology or
   dermatology researcher; this repository cannot supply one.

## 2. The audit, checked against the code

| Audit claim | Verdict | Where |
|---|---|---|
| Executable representations are concentration ODE, count SSA and a well-mixed cell population; there is no tissue or spatial simulation | Correct | `domain/representation.py` (3 members); `simulation/agents/engine.py` |
| State validation accepts only concentration or count units | Correct | `accepts_state_unit` in `domain/representation.py` |
| No categorical simulation state | Correct, with a nuance: entities already have *static* enumerated properties (`allowed_values`), but `StateVariableSpec` has only a unit and `non_negative` | `domain/entities.py:96–124` |
| Bridges are linear or Hill, quasi-steady, without delay | Correct | `domain/bridges.py` |
| `EvidenceRecord` lacks structured experimental context | Correct: it has type, title, authors, year, source ID/URL, claims, limitations and licence, but no species, tissue, model system or effect size | `domain/evidence.py:38` |
| A `SPATIAL` mechanism category exists without spatial execution | Correct | `domain/mechanisms/contract.py:38` |
| The event system is not a hair-cycle engine | Correct, and narrower than stated: the queue supports only `intervention` events, which act on one state variable at one instant (set, add or multiply) | `simulation/events.py:33–66, 182` |
| SBML covers only well-mixed molecular submodels | Correct | `interop/sbml/` |
| Six generic UI workspaces | Correct | `ui/workspaces/` |

Corrections and additions:
- **Most of its §12 already exists.** Run records already preserve model hash, mechanism
  versions, solver configuration, seed, environment, overrides, interventions,
  validation issues and data hashes. Since the Sprint 8 audit they also carry a
  simulation-code fingerprint, and reuse is refused when the code differs. Nothing new
  is needed there except evidence references at run level.
- **It missed the most reusable piece.** The cell-population engine already simulates
  **exact, state-dependent stochastic events with competing causes**. Each cell
  integrates its hazard *H*, and an event fires where *H* reaches an Exp(1) draw, located
  on the dense output; the cause is then chosen in proportion to the competing hazards
  (`agents/engine.py:9–11, 343, 403–418`). A hair-cycle transition (anagen → catagen,
  telogen → anagen, …) is exactly this kind of event, except that it **changes a
  categorical state instead of removing the individual**. Phase 1 can therefore be a
  generalization of an engine that is already validated, reproducible bit for bit, and
  supports checkpoints and operator splitting, rather than a new engine.
- **Interventions cannot yet express a drug.** Today an intervention changes a state
  variable at one instant. "Inhibit 5-alpha-reductase by 60 % from day 30 to day 200"
  needs *parameter* perturbations with a duration. This belongs in Phase 1 because
  telogen effluvium needs it too.

## 3. Where this plan differs from the external specification

1. **Disease order: telogen effluvium before androgenetic alopecia.** Telogen
   effluvium is a disturbance of the cycle itself. It needs only the healthy cycle model
   plus a trigger, and it has a well-known, quantitative signature: shedding begins about
   2–3 months after the trigger, roughly the telogen duration, then recovers. That makes
   it the cheapest complete test of the whole pipeline (model → intervention →
   population observable → comparison with literature). Androgenetic alopecia adds
   miniaturization, a second slow process with poorly constrained parameters, and is
   better tackled once the cycle model is trusted.
2. **Start narrow.** The specification lists 7 disease families, an ingestion pipeline
   (PubMed, GEO, single-cell and spatial transcriptomics), multi-objective optimization
   and a 3-D-ready tissue engine. This plan commits only to the healthy cycle and
   telogen effluvium, with the others as later phases gated on validation.
3. **"Tissue" in two steps.** Phase 1 adds a population of *structured units*
   (follicles) with categorical phase and continuous internal state, coupled through a
   shared environment. That is the existing cell-population design, generalized. Explicit
   compartments inside a follicle (dermal papilla, bulge, matrix) and spatial neighbours
   come later, when a mechanism needs them. Plikus et al. (2011) show that neighbouring
   follicles do influence each other's cycles in mice, so neighbours are a real
   requirement, but not for a first human-scalp baseline.
4. **Curated evidence before automated ingestion.** Phase 1 extends `EvidenceRecord`
   with structured context and curates a few dozen sources by hand. Automated literature
   extraction comes later, and only ever proposes; it never promotes.

## 4. Phase 0: deliverables

| # | Deliverable | Form | Acceptance |
|---|---|---|---|
| 0.1 | Follicle-cycle specification | `docs/research/alopecia/follicle-cycle-spec.md`: states, transitions, what drives each, units, parameter table with sources or marked assumptions | Reviewed by a domain expert; every number has a source or is flagged as an assumption |
| 0.2 | Evidence-context schema | Field list for the `EvidenceRecord` extension (§5.4), with examples from 3 real papers | Represents human scalp, mouse dorsal skin and cultured dermal papilla findings without loss |
| 0.3 | Validation targets | `docs/research/alopecia/validation-targets.md`: each target's value, uncertainty, species, site, method and source; split into calibration and held-out validation | At least 5 human-scalp targets, with calibration and validation sets disjoint |
| 0.4 | Bibliography | `docs/research/alopecia/references.md` with DOI or PMID for every source, checked against the publisher | No unverified citation used in a model |
| 0.5 | Decisions | §6 answered | Recorded in this file |

## 5. Phase 1 design: healthy cycle and telogen effluvium

### 5.1 Model: follicle population

Each follicle is an individual with:
- a categorical **phase**: anagen, catagen, telogen, or exogen (shedding is an event at
  the end of telogen, or a separate phase, decided in 0.1);
- continuous **internal state**, e.g. time in phase and, later, a dermal-papilla
  signalling level;
- **transitions** whose hazards may depend on that state and on a shared environment
  (systemic triggers, drugs).

This is the class of model used for the human scalp by Halloy et al. (2000) (a
"follicular automaton" of independent stochastic follicles, reproducing scalp phase
statistics). It is the natural starting point, and its assumptions are explicit.
Non-exponential phase durations are needed: an exponential anagen is biologically wrong.
They come either from age-dependent hazards (time in phase as a state variable) or from
the method of stages (Erlang). Both stay exact under the existing event-location
machinery.

### 5.2 Code changes, file by file

| Change | Files | Notes |
|---|---|---|
| Categorical state variables | `domain/entities.py` (`StateVariableSpec`: `kind` = continuous, count or categorical; `values` for categorical), `domain/representation.py` | Omitted when default, so existing model hashes are unchanged (same pattern as `sweep` and `coupling_step`). Categorical values are never encoded as concentrations. |
| Non-concentration continuous units | `domain/representation.py` (`accepts_state_unit`) | For the new representation only, accept declared physical dimensions (length, time, dimensionless). Existing representations keep their rules. |
| New representation | `Representation.UNIT_POPULATION` (name to be decided in §6) | Recorded in runs like the others; `factory.py` routes it. |
| Transition mechanisms | `domain/mechanisms/contract.py` (`ExecutionType.STATE_TRANSITION`), `domain/mechanisms/library/hair_cycle.py` (new) | Contract declares source and target phase, hazard function, parameters with units and evidence. Versioned like every mechanism. |
| Engine | `simulation/agents/engine.py`, `simulation/agents/compiler.py` | Generalize "deaths" to "competing transitions": the same integrated-hazard and Exp(1) location, but the effect is a phase change, then a fresh draw. Death stays a transition to "removed". Cell-population runs must stay bit-identical: golden project and Sprint 7 tests. |
| Duration interventions on parameters | `simulation/events.py` (`Intervention`: parameter targets, `until`), `application/experiments.py` | Needed for telogen-effluvium triggers and, later, drugs. Saved hashes unchanged when unused. |
| Evidence context | `domain/evidence.py` (`context: EvidenceContext | None`, omitted when unset) | Fields from 0.2: species, tissue, site, model system, assay, n, time point, effect direction and size, uncertainty. |
| Observables | `discovery/metrics.py` | Phase fractions (`fraction:phase=anagen`), shedding rate (transitions per unit time), time to return to baseline. Units and interpretation documented. |
| Example models | `biology/hair/` (new): `cycle.py` (healthy human scalp), `telogen_effluvium.py` | Parameters only from 0.1 and 0.3. |
| UI | Construct (categorical state), Discover (phase-fraction plots) | No new workspaces until Phase 2. |

### 5.3 Tests that make the model trustworthy

1. **Analytical oracle (renewal theory).** For independent follicles cycling through
   phases with mean durations *d_i*, the stationary fraction in phase *i* is
   *d_i* / Σ *d_j*, **whatever the duration distributions**. The steady-state
   population must match within its sampling error; this checks the engine's transition
   machinery exactly. The stationary shedding rate is *N* / Σ *d_j*.
2. **Distribution test.** Simulated phase durations against the specified distributions
   (Kolmogorov–Smirnov), as Sprint 7 did for division times.
3. **Internal consistency of the human baseline (sanity check on the inputs).** With
   textbook values (anagen about 3 years, catagen about 2 weeks, telogen about 3 months;
   Paus & Cotsarelis 1999):
   - the renewal formula predicts about 91 % anagen, 1 % catagen and 8 % telogen;
   - about 100,000 scalp follicles shed about 83 hairs per day.

   Both are close to the commonly reported 85–90 % anagen and 50–100 hairs per day. The
   held-out targets in 0.3 make this a real test.
4. **Telogen effluvium.** A transient trigger that raises the anagen → catagen hazard
   must produce a shedding peak lagging the trigger by about catagen + telogen duration,
   then recovery. The lag, peak height and recovery time are compared with the
   held-out literature values from 0.3.
5. **Regression.** Golden project, cell-population and SBML suites unchanged; saved
   hashes of existing models and experiments unchanged.
6. **Reproducibility.** Bitwise resume from checkpoints, `reproduce`, and run reuse for
   the new representation.

### 5.4 Phase 1 acceptance

- A healthy human-scalp follicle population can be built, validated, run, reproduced and
  compared in the UI.
- Its steady state matches the renewal oracle, and it meets the held-out targets within
  their stated uncertainty, or the mismatch is documented and explained.
- A telogen-effluvium experiment reproduces the published lag and recovery.
- Every parameter has units and either a verified source or an explicit assumption.
- Existing models and runs are unchanged.

## 6. Decisions (adopted; see [specification v1.1](specification.md) §2–3, §6)

1. **Domain reviewer.** Who reviews 0.1 and 0.3? Without one, results stay labelled
   "unreviewed".
2. **Species focus.** Human scalp as the primary target, with mouse data as clearly
   labelled supporting evidence (recommended)? Most mechanistic data are from mice; most
   disease relevance is human.
3. **Representation name.** `UNIT_POPULATION` (general: follicles, crypts, glands),
   `FOLLICLE_POPULATION`, or the specification's `TISSUE` (which promises more than
   Phase 1 delivers)? Recommended: a general name.
4. **Disease order after Phase 1.** Androgenetic alopecia or alopecia areata next?
   Alopecia areata has a sharper mechanistic anchor (IFN-γ/IL-15, JAK/STAT, CD8⁺ NKG2D⁺
   T cells; Xing et al. 2014), with a clinically validated intervention class (JAK
   inhibitors) to reproduce. Androgenetic alopecia has more patients and a slower, less
   constrained process.
5. **Literature access.** Verifying 0.4 needs access to PubMed, Europe PMC and
   publishers from this environment, or citations verified by you.

Outcomes:
1. Independent expert review is required, with three review states and review status
   propagating to runs.
2. Human scalp is the reference context, with species-transfer annotations for other
   evidence.
3. The new simulation type is named `UNIT_POPULATION`.
4. Disease sequence: healthy cycle; androgenetic foundations alongside; telogen
   effluvium; alopecia areata.
5. The owner verifies references against PubMed and Europe PMC
   ([references.md](references.md)).

## 7. Starting references (to be verified in 0.4; status in [references.md](references.md))

These are the anchor sources this plan relies on. DOIs and PMIDs will be added only after
they are checked against the publisher. Any not yet checked are marked unverified in the
bibliography, and nothing unverified enters a model.

- Paus R, Cotsarelis G. *The biology of hair follicles.* N Engl J Med 1999.
  Phase durations, structure.
- Halloy J, Bernard BA, Loussouarn G, Goldbeter A. *Modeling the dynamics of human hair
  cycles by a follicular automaton.* PNAS 2000. Stochastic follicle-population model of
  the human scalp.
- Al-Nuaimi Y, Goodfellow M, Paus R, Baier G. *A prototypic mathematical model of the
  human hair cycle.* J Theor Biol 2012. Mechanistic (ODE) cycle model.
- Plikus MV et al. *Cyclic dermal BMP signalling regulates stem cell activation during
  hair regeneration.* Nature 2008.
- Plikus MV et al. *Self-organizing and stochastic behaviors during the regeneration of
  hair stem cells.* Science 2011. Neighbour coupling between follicles in mice.
- Müller-Röver S et al. *A comprehensive guide for the accurate classification of murine
  hair follicles in distinct hair cycle stages.* J Invest Dermatol 2001.
- Headington JT. *Telogen effluvium: new concepts and review.* Arch Dermatol 1993.
- Gilhar A, Etzioni A, Paus R. *Alopecia areata.* N Engl J Med 2012.
- Xing L et al. *Alopecia areata is driven by cytotoxic T lymphocytes and is reversed by
  JAK inhibition.* Nat Med 2014.
- Garza LA et al. *Prostaglandin D2 inhibits hair growth and is elevated in bald scalp of
  men with androgenetic alopecia.* Sci Transl Med 2012.
- Harries MJ, Paus R. *The pathogenesis of primary cicatricial alopecias.* Am J Pathol
  2010.

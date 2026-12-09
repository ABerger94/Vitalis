# VITALIS Alopecia Research Extension: Specification v1.1

**Status:** Adopted (decisions of 2026-12-09).  
**Supersedes:** v1.0 (external proposal, reviewed in [phase-0-plan.md](phase-0-plan.md)).  
**Changes from v1.0:**
- binding decisions (§2);
- the scientific governance rules (§3), which the code enforces;
- the disease sequence (§6);
- the simulation type `UNIT_POPULATION` (§5);
- the roadmap (§9).

## 1. Purpose and limits

VITALIS gets an alopecia research extension: a computational environment for building,
testing and comparing mechanistic hypotheses about hair follicle biology and hair loss.
It identifies influential mechanisms and prioritizes experiments.

It does **not** diagnose, recommend treatment, predict individual outcomes, or claim that
a simulated intervention works. A computational result is a hypothesis, not a clinical
finding. A prediction becomes interesting when it is robust, mechanistically
interpretable and experimentally testable.

The extension is a domain inside the existing VITALIS modular monolith. It reuses:
- the Living Systems Graph and mechanism contracts;
- the simulation engines;
- evidence and provenance, scale bridges and experiments;
- discovery and persistence.

It must not create a parallel simulation engine or experiment-management system.
Existing projects open, run and reproduce unchanged without it.

Research objectives, kept as distinct outcomes:
1. **Preservation:** slow or stop the processes that damage follicles.
2. **Restoration:** restore function to follicles that remain structurally viable.
3. **Regeneration:** rebuild follicles after irreversible loss. This is a separate,
   far more ambitious problem.

## 2. Binding decisions

| Decision | Adopted |
|---|---|
| Biological approval | Requires an independent, qualified human expert. Unreviewed biology stays visibly unreviewed. |
| AI assistance | Literature search, mechanism analysis, dimensional and consistency checks, comparison with published findings. **Never biological approval.** |
| Primary reference context | Human scalp |
| Other species | Mouse and other evidence are allowed, explicitly labelled, and never silently calibrate the human model (§3.4). |
| Simulation type | `UNIT_POPULATION`: a population of repeating biological units (here, follicles) with internal state, a shared environment and interactions. The name must not imply independence or full tissue simulation. |
| First foundation | Healthy follicle and hair cycle |
| Disease sequence | §6 |
| Reference verification | PubMed or Europe PMC verification before a reference enters the trusted registry; evidence assessment for each claim a reference supports ([references.md](references.md)). |

## 3. Scientific governance (enforced by the code)

### 3.1 Review states

Every reviewable model component (mechanism binding, scale bridge, transition rule,
parameter set, intervention definition) has a review state:

| State | Meaning | Who may set it |
|---|---|---|
| `UNREVIEWED` | Proposed or imported, not independently assessed. The default. | — |
| `TECHNICALLY_REVIEWED` | Implementation, units, assumptions and source traceability checked. | Any reviewer, AI-assisted checks included, recorded as such |
| `BIOLOGICALLY_REVIEWED` | Assessed and approved by a qualified subject-matter expert. | A named human reviewer only |

Review state is **separate from evidence status**. Evidence status (`supported`,
`contradicted`, …) describes what the literature says. Review state describes who checked
the model's use of it.

### 3.2 Review records

A review is a record with:
- reviewer name, credentials and affiliation;
- review date and level;
- **scope**: the specific components reviewed;
- findings and conditions.

Each reviewed component is pinned by its **content hash**. If the component changes, the
review no longer applies; a new model version keeps it only for components whose content
is unchanged. Approving one pathway approves nothing else, and approving all components
of a disease model does not approve the model's composition unless the review's scope
says so explicitly.

### 3.3 Propagation to simulations

A run inherits the review state of what it uses:
- **Run review level** = the minimum review state over every mechanism, bridge,
  transition rule, intervention and parameter source that affected the run.
- Components resting on **speculative or artificial evidence** (evidence types
  `speculative_hypothesis` and `artificial_life_rule`; status `experimental` or
  `artificial`) are listed by name on the run, and in every report and plot of its
  results.
- Their **influence on the result** is reported where it can be measured: the local
  sensitivity of each declared observable to each speculative component (existing
  sensitivity machinery).
- The run record stores the review snapshot it was computed with. Reports also show the
  current review state, so a later review or revocation is visible.
- A model **release** may be labelled *scientifically reviewed* only if every component
  is `BIOLOGICALLY_REVIEWED` and the composition is within a review's scope. The software
  refuses that label otherwise.

### 3.4 Species and context

- Evidence records carry a structured **context**: species, anatomical site, disease
  context, experimental system (in vivo, ex vivo organ culture, cell culture, organoid,
  clinical), cell or tissue type, measurement method, sample size, time point, effect
  direction and size, and uncertainty.
- A model declares its **reference context** (initially: human, scalp).
- When evidence from another species or context informs a component, a
  **species-transfer annotation** is required. It states the biological assumption that
  makes the transfer plausible, its uncertainty, and how it is reflected in the model
  (e.g. a widened parameter range). Without one the component fails validation for
  `BIOLOGICALLY_REVIEWED`, and its runs show the mismatch.
- **Calibration and validation data are separated.** A dataset used to fit a parameter
  cannot validate it. Data from another species may calibrate only through an explicit
  transfer annotation.

### 3.5 Evidence lifecycle

- Conflicting evidence is preserved, never overwritten.
- Evidence status is never promoted automatically, e.g. because several papers repeat a
  claim.
- Automated extraction may *propose* entities and claims; a human must accept them
  before they become executable mechanisms.

## 4. Domain model (unchanged in substance from v1.0)

- **Ontology:**
  - follicular epithelial populations: stem cells and bulge, outer and inner root sheath,
    matrix, transit-amplifying cells;
  - mesenchymal populations: dermal papilla and dermal sheath cells, perifollicular
    fibroblasts;
  - supporting structures: sebaceous gland, vasculature, nerves, extracellular matrix,
    basement membrane;
  - immune populations: CD4⁺, CD8⁺ and regulatory T cells, dendritic cells, macrophages,
    mast cells, neutrophils.

  No follicle has to contain every entity.
- **Compartments:** bulge niche, hair germ, bulb, dermal papilla, outer and inner root
  sheath, perifollicular tissue, dermis. They start as a compartment graph, not geometry.
- **Hair-cycle state machine:** anagen, catagen, telogen, exogen. Each transition has
  explicit triggers, required mechanisms, duration assumptions, optional stochasticity,
  evidence and review state. There is no universal fixed timer. Cycling is parameterized
  by context, and asynchronous populations are supported.
- **State variables:** typed (continuous, count, categorical, boolean, event-driven, and
  later spatial), each with a unit or dimension, valid range, initial condition, optional
  uncertainty and evidence. Categorical states are never encoded as concentrations.
- **Signaling** families:
  - shared regulation: Wnt/β-catenin, Shh, BMP, Notch, TGF-β, FGF, IGF, VEGF;
  - androgen: testosterone, DHT, 5-alpha-reductase, androgen receptor; exposure is
    distinguished from tissue sensitivity;
  - immune: IFN-γ, IL-15, JAK/STAT, CXCL9/10/11, CD8⁺ NKG2D⁺ T cells, immune privilege;
    suppression is distinguished from restored regulation;
  - fibrosis: fibroblast activation, ECM production and degradation, niche injury;
    transient inflammation is distinguished from persistent remodelling.

## 5. Architecture extensions

- **Typed state:** `StateVariableSpec` gains a kind and, for categorical variables,
  allowed values. Omitted when default, so existing hashes are unchanged. Existing
  dimensional validation is never weakened.
- **`Representation.UNIT_POPULATION`:**
  - individuals (follicles) carry categorical phase and continuous internal state, and
    share an environment;
  - transitions are exact competing-hazard events, a generalization of the
    cell-population engine's death events;
  - compartments inside a unit, and neighbour coupling, come later, when a mechanism
    needs them.
  - Existing representations are unchanged.
- **Transition mechanisms:** a new execution type for state transitions; contracts
  declare source and target, hazard, parameters, units, assumptions and evidence.
- **Interventions:** parameter perturbations with start and end times, in addition to
  today's instantaneous state changes. These are model perturbations, never
  prescriptions.
- **Evidence and reviews:** see §3. New schema fields are additive and omitted when unset;
  migrations are explicit.

Persistence follows [data ownership](../../architecture/data-ownership.md):
- model documents own model content, evidence included;
- review records are project documents, pinned to content hashes;
- run records snapshot review state.

## 6. Disease sequence

1. **Healthy follicle and hair cycle**: the foundation for everything else.
2. **Androgenetic alopecia, foundational parts**: androgen signalling and miniaturization
   mechanisms are developed alongside, as comparative tests of the shared follicle model.
   They are not a complete disease module at this stage.
3. **Telogen effluvium**: the first complete disease validation target (cycle disturbance
   with a known shedding lag and recovery).
4. **Alopecia areata**: the next complete disease validation target. JAK inhibition is
   the known-mechanism benchmark: reproduce the published biological observations (Xing
   et al. 2014, R9). Note that its human treatment evidence is three patients, so the
   benchmark does not imply that every patient or subtype responds alike.
5. **Scarring alopecias**: distinct subtypes where mechanisms differ. Outcomes separate
   preventing damage, preserving survivors, restoring viable follicles and regenerating
   lost ones.
6. **Injury-related and subtype-specific extensions.**

The architecture permits further disorders without claiming coverage of every alopecia
diagnosis.

## 7. Validation

The hierarchy:
1. mathematical verification;
2. units;
3. healthy baseline;
4. cycle behaviour;
5. disease reproduction;
6. independent datasets;
7. known-intervention reproduction;
8. robustness under parameter uncertainty;
9. experimental confirmation by qualified collaborators.

Every validation report states species, tissue, model system, disease subtype and
measurement context. Reproducing calibration data is not evidence of predictive power.

## 8. Non-goals

- Diagnosis, treatment recommendation and individual prognosis.
- Whole-body simulation and molecular dynamics.
- 3-D skin before a validated compartment model.
- Treating mouse, culture or organoid findings as human efficacy.
- Promoting speculative relationships automatically.

## 9. Roadmap

Every phase ends with tests, documentation and unchanged regression suites.

| Phase | Content |
|---|---|
| Sprint A1 | Scientific governance foundation: review records, propagation, evidence context, species transfer, reference registry ([sprint plan](sprint-a1-plan.md)) |
| Sprint A2 | Typed state and `UNIT_POPULATION` engine (competing transitions) with renewal-theory oracle |
| Sprint A3 | Healthy human-scalp cycle model; parameter interventions with duration; phase observables |
| Sprint A4 | Telogen effluvium validation |
| Later | Androgenetic alopecia foundations; alopecia areata; scarring; ingestion pipeline; multi-objective discovery; research UI |

Governance comes first so that no biology enters the code before the rules that label it.

## 10. Definition of success

- A defensible healthy follicle model.
- Reproducible disease models.
- Traceable assumptions and independent validation.
- Reliable intervention comparisons that are robust to parameter uncertainty.
- Testable hypotheses.
- Reproducibility across versions and environments.

Not the number of simulated interventions.

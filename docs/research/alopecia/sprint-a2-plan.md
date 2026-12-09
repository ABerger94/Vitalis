# Sprint A2: Phase 1 — Healthy follicle cycle and telogen effluvium

**Status:** Proposed — ready for implementation after Phase 0 scientific prerequisites are complete.
**Specification:** Alopecia Research Extension v1.1.
**Design input:** Phase 0 plan and Phase 1 design.
**Predecessor:** Sprint A1 — Scientific governance foundation.
**Primary reference context:** Human scalp.
**New simulation representation:** `Representation.UNIT_POPULATION`.

_Drafted with ChatGPT, 2026-12-09; reviewed by Milk against specification v1.1 and the Phase 0/Phase 1 design before delivery._

## 1. Purpose and scope

Sprint A2 establishes the simulation architecture required to represent a population of individual hair follicles undergoing asynchronous hair cycles.

The objective is to move VITALIS beyond molecular concentrations, discrete molecular counts and cell-population dynamics, allowing it to simulate biological units with:

- An individual identity.
- A categorical biological state.
- Continuous internal state.
- Persistent history across state transitions.
- State-dependent stochastic transition hazards.
- A shared environment that can influence individual transitions.
- Reproducible population-level observations.

The first application is the healthy human scalp follicle cycle, followed by a transient telogen-effluvium disturbance and recovery.

This is an extension of the existing simulation platform, not a separate hair simulation engine.

### 1.1 Why this sprint matters

The hair follicle is a repeating biological unit whose behavior cannot be represented adequately by a single concentration variable or a conventional cell-population birth/death process.

Each follicle cycles through anagen, catagen, telogen and exogen. Its transitions are stochastic, but its phase durations are not necessarily exponentially distributed. In particular, treating anagen as an exponential waiting time would produce an unrealistic distribution of growth durations.

The existing VITALIS agent engine already provides the essential mathematical machinery: integrated hazards, exponential random thresholds, exact event localization and competing stochastic events. Sprint A2 generalizes that machinery so an event can change an individual's biological state rather than simply remove an individual from the population.

### 1.2 Scientific boundaries

The implementation must respect the following principles:

- Human scalp is the reference biological context.
- Mouse and other-species findings remain explicitly identified and cannot silently calibrate the human model.
- Every model parameter must originate from the Phase 0 specification or be explicitly flagged as an assumption.
- Calibration and held-out validation datasets must remain disjoint.
- Simulation outputs are computational hypotheses, not clinical findings.
- Biological review can only be granted through the existing named human-expert review process.
- Validation takes priority over expanding biological scope.

### 1.3 Scope

Included:

- Typed categorical state variables.
- UNIT_POPULATION representation.
- Individual follicle state and persistent history.
- State-transition mechanism contracts.
- Competing stochastic transitions.
- Non-exponential phase-duration distributions.
- Parameter interventions with start and end times.
- Structured biological evidence context.
- Hair-cycle population observables.
- Healthy follicle and telogen-effluvium example models.
- Construct and Discover UI support.
- Mathematical, statistical, biological-consistency and regression tests.

Excluded:

- Androgenetic alopecia as a complete disease model.
- Alopecia areata.
- Scarring alopecias.
- Three-dimensional skin geometry.
- Intrafollicular spatial compartments.
- Neighbour-to-neighbour follicle signalling.
- Automated literature ingestion.
- Clinical prediction or treatment recommendations.

## 2. Implementation sequence and dependencies

The sprint is divided into six implementation stages. The sequence deliberately separates scientific parameter definition from software implementation.

| Stage | Work | Dependency |
|---|---|---|
| A2.0 | Complete Phase 0 scientific documents | None |
| A2.1 | Typed states and UNIT_POPULATION domain architecture | Existing engine |
| A2.2 | State-transition mechanism contracts | A2.1 |
| A2.3 | Competing-transition simulation engine | A2.2 |
| A2.4 | Parameter interventions, evidence and observables | A2.1–A2.3 |
| A2.5 | Healthy follicle and TE models | A2.0 and A2.1–A2.4 |
| A2.6 | UI, validation, regression and release | A2.1–A2.5 |

Critical dependency: A2.5 cannot be considered complete without Phase 0 deliverables 0.1 and 0.3.

The generic simulation infrastructure may be implemented before those documents are complete. However, biological parameters, distributions, model calibration and validation thresholds must not be invented to unblock development.

## 3. Deliverables

### 3.1 Phase 0 prerequisites

Files:

- `docs/research/alopecia/follicle-cycle-spec.md`
- `docs/research/alopecia/validation-targets.md`
- `docs/research/alopecia/references.md`

These are the scientific inputs to the sprint.

#### 3.1.1 Follicle-cycle specification — deliverable 0.1

The follicle-cycle specification must establish:

- Biological definition of each follicle phase.
- Permitted phase transitions.
- Whether exogen is represented as a separate phase or as a shedding event.
- Definition of phase entry and exit.
- Duration distributions for each phase.
- Hazard functions corresponding to those distributions.
- Parameters and their physical units.
- Sources supporting each parameter.
- Explicitly identified assumptions where evidence is unavailable.
- Applicability to human scalp.
- Supporting evidence from other species, separately identified.
- Relevant uncertainty and biological variability.

Every numerical parameter must have a source or an explicit assumption designation.

The document must be reviewed scientifically before its contents can be considered biologically reviewed.

#### 3.1.2 Validation targets — deliverable 0.3

The validation-target document must establish at least five independent human-scalp validation targets.

Each target must include:

- Measured quantity.
- Reference value.
- Uncertainty or reported range.
- Species.
- Anatomical site.
- Biological system.
- Measurement method.
- Sample size where available.
- Time point where applicable.
- Source reference.
- Whether it is used for calibration or held-out validation.

Calibration and validation datasets must be disjoint. A measurement used to fit a parameter cannot subsequently be presented as independent validation of that parameter.

The targets should cover multiple aspects of follicle-cycle behavior, rather than relying exclusively on the familiar overall anagen/telogen percentages.

Potential target categories include:

- Phase fractions.
- Phase-duration distributions.
- Follicular shedding rates.
- Population-level cycle synchronization or asynchrony.
- Timing of shedding following a transient disturbance.
- Recovery following the disturbance.

These are target categories, not permission to invent numerical values. The actual targets and their numerical acceptance ranges must come from deliverable 0.3.

#### 3.1.3 Bibliographic verification

`docs/research/alopecia/references.md` remains the authoritative reference registry.

Every published source used to parameterize or validate a model must have bibliographic verification through PubMed or Europe PMC.

A bibliographically verified publication must also receive an evidence assessment describing the specific claim it supports. Verification of a publication's existence does not establish that its findings support a particular model parameter.

Acceptance gate: The healthy follicle model cannot be finalized until deliverables 0.1 and 0.3 exist, their parameters and targets are traceable, and unresolved assumptions are explicitly recorded.

### 3.2 Typed state variables

Files:

- `domain/entities.py`
- `domain/representation.py`

Extend `StateVariableSpec` with a state-kind declaration. Supported kinds: continuous, count, categorical. The default must preserve existing behavior.

Categorical variables declare an explicit set of permitted values:

```python
StateVariableSpec(
    name="phase",
    kind="categorical",
    values=("anagen", "catagen", "telogen", "exogen"),
)
```

The actual declaration must follow the project's existing constructor conventions.

Validation must enforce:

- Categorical variables have a nonempty set of unique permitted values.
- Their initial value belongs to the declared set.
- Runtime transitions can only assign permitted values.
- Categorical variables cannot be assigned concentration units.
- Categorical variables cannot participate in concentration-based arithmetic.

Continuous and count variables retain their existing validation rules.

The serialization layer must omit default values when possible.

Hash compatibility: Existing model documents must serialize identically when the new fields are unused.

Representation-specific unit validation: extend `accepts_state_unit` to support the new representation. For UNIT_POPULATION, continuous internal state may use declared physical dimensions: length, time, dimensionless quantities. The initial hair-cycle model primarily requires time-valued internal state. The implementation must use the existing unit system and dimensional-analysis machinery; it must not introduce a parallel unit system. Existing representations retain their current acceptance rules. This change must not allow previously invalid units in concentration, count or cell-population models.

Underspecified decision: The adopted design identifies physical dimensions but does not define the complete supported unit vocabulary or whether arbitrary compound units are permitted. The implementation must follow the existing unit registry and document the accepted dimensions and conversions. Any expansion beyond those dimensions requires a separate decision.

### 3.3 UNIT_POPULATION representation

Files:

- `domain/representation.py`
- `simulation/factory.py`
- Relevant representation validation and compilation modules.

Add `Representation.UNIT_POPULATION`. This represents a population of individual, structured biological units. For Phase 1, the biological unit is a hair follicle.

The representation must support:

- A population containing individual units.
- Individual categorical state.
- Individual continuous internal state.
- Persistent individual identity.
- Persistent per-individual history.
- Shared environmental conditions.
- Stochastic transitions between categorical states.
- Population-level observables.
- Reproducible stochastic execution.

The representation must be recorded in the compiled model and run metadata, just like existing representations. `simulation/factory.py` must route the representation to the appropriate simulation engine. It must not silently route UNIT_POPULATION through the existing cell-population implementation without the required semantics.

#### 3.3.1 Individual state and lifecycle

Each follicle must have a persistent identity. Its state must distinguish:

- Phase state: current phase; time elapsed in the current phase.
- Persistent internal state: cycle count; other cumulative or historical variables declared by the model; future biological state variables that may influence subsequent cycles.
- Optional future state: dermal-papilla signalling level; other internal biological variables.

The model must support additional state without requiring changes to the engine's core lifecycle.

#### 3.3.2 Persistent history across transitions

This is a mandatory architectural requirement. A phase transition must not recreate a follicle or initialize all its state from scratch.

For example:

```
Follicle 1042
Cycle 1: anagen -> catagen -> telogen -> exogen
Cycle 2: anagen -> catagen -> telogen -> exogen
Cycle 3: anagen -> ...
```

The follicle retains: its identity; its cumulative cycle count; its historical state; any persistent biological variables; any state variables that later disease mechanisms modify progressively.

Only explicitly phase-local variables, such as time elapsed in the current phase, should reset on phase entry. A transition must not implicitly clear unrelated state.

This requirement is necessary for subsequent androgenetic alopecia modeling, where progressive changes across successive cycles may need to accumulate.

Design rule: Separate persistent individual state from phase-local transition state. Transition mechanisms must explicitly declare any reset, initialization or carry-forward behavior. The engine must not assume that all internal state resets when a transition occurs.

### 3.4 State-transition mechanism contracts

Files:

- `domain/mechanisms/contract.py`
- `domain/mechanisms/library/hair_cycle.py`

Add `ExecutionType.STATE_TRANSITION`. This execution type represents a stochastic transition between permitted categorical states.

A transition mechanism must declare: unique mechanism key; mechanism version; source phase; target phase; hazard function; parameter definitions; parameter units; parameter constraints; required state variables; evidence references; biological assumptions; applicable representation.

The contract must be immutable and versioned according to the existing mechanism-versioning conventions.

Hazard semantics: the transition hazard is a nonnegative instantaneous event rate. For transition j: λ_j(t | x(t), E(t), θ) ≥ 0, where x(t) is the individual's internal state, E(t) is the shared environment, θ is the declared parameter set. The integrated hazard is H_j(t_0, t_1) = ∫ λ_j(s) ds over [t_0, t_1]. Hazards must have units of inverse time. The mechanism must reject invalid parameter dimensions and invalid hazard outputs. Negative, non-finite or otherwise invalid hazard values must not silently enter the simulation.

Non-exponential durations: the mechanism library must support the two approaches adopted in the Phase 1 design.

- Approach A: Age-dependent hazards. The hazard depends on elapsed time in the current phase. For a specified duration distribution with CDF F(a) and survival function S(a): λ(a) = f(a) / S(a).
- Approach B: Method of stages. A non-exponential duration distribution may be represented through multiple sequential internal stages. For an Erlang distribution with shape k and rate r, the mean duration is E[T] = k / r. The internal stages must be represented without losing the follicle's persistent identity or history.

Both approaches must integrate with the existing event-location machinery. The specification document determines which approach is used for each biological phase. The engine must not choose distributions based on convenience.

Transition library: `hair_cycle.py` provides the initial reusable hair-cycle mechanisms. It must not hardcode all biological behavior into the engine. Transition definitions must be model-driven, parameterized, evidence-linked and independently versioned.

Underspecified decision: The adopted design does not yet define the exact phase-transition graph or whether every phase has one outgoing transition or multiple competing causes. Deliverable 0.1 must settle this before the healthy model is finalized.

### 3.5 Competing-transition engine

Files:

- `simulation/agents/engine.py`
- `simulation/agents/compiler.py`

Generalize the existing cell-population death-event machinery to support state-changing transitions. This is the central engine deliverable.

Existing behavior: the cell-population engine already integrates individual hazard functions, draws an exponential random threshold E ~ Exp(1), locates the event when integrated hazard reaches that threshold, resolves competing event causes, and executes the event. The new implementation must preserve this mathematical structure.

New behavior: for a follicle with competing transition hazards Σ_j λ_j(t), the total integrated hazard is ∫ λ_total(s) ds from t_0 to t. Draw E ~ Exp(1). The next event occurs at the first time H_total(t) = E. At the event time, select the transition using the relative instantaneous hazards: P(j | t) = λ_j(t) / λ_total(t). The selected transition changes the individual's categorical state.

The engine must then:

- Record the transition.
- Update phase-local state.
- Preserve persistent individual history.
- Apply explicitly declared transition-state initialization rules.
- Recalculate applicable hazards.
- Draw a fresh independent exponential threshold for the next waiting interval.

The new waiting interval must not reuse the previous event's residual threshold.

Exact event location: the engine must continue to locate stochastic events using integrated hazards, not fixed time-step approximations. Age-dependent hazards must be evaluated using the actual internal state along the integration interval. Events must be localized accurately when a hazard changes because of: a phase transition; a parameter intervention; a discontinuity in the shared environment; another scheduled simulation event.

Competing causes: the engine must distinguish between different target phases; different mechanisms producing the same target phase; events that change state; events that remove an individual, where supported by the general representation. The selected event must preserve its mechanism identity for provenance and observability.

Underspecified decision: The existing cell engine's competing-cause selection and numerical integration semantics must be inspected before generalization. The implementation must preserve those semantics for the existing representation rather than assuming that a shared abstraction is automatically behaviorally equivalent.

Hard regression constraint: existing cell-population simulation results must remain bit-identical. This includes golden project runs; Sprint 7 operator-splitting tests; existing stochastic population tests; checkpoint and resume behavior; existing seeded event sequences.

The safest implementation is to preserve the existing cell-population execution path and introduce a separate, representation-specific transition path sharing only the verified mathematical primitives. No change in random-number consumption, event ordering or floating-point operation order is permitted for existing cell-population runs.

### 3.6 Duration-based parameter interventions

Files:

- `simulation/events.py`
- `application/experiments.py`

Extend `Intervention` to support parameter targets and an optional end time. Existing state-variable interventions remain supported.

New intervention semantics: target a declared mechanism parameter; specify the operation; specify the value; specify the intervention start time; specify an optional until time. The intended behavior is a parameter perturbation over a defined interval. For example, a transient systemic trigger could alter a declared transition parameter for a limited duration. The actual parameter and perturbation magnitude must originate from the Phase 0 scientific documents.

Requirements:

- Validate parameter target existence.
- Validate units and dimensions.
- Validate operation compatibility.
- Validate start and end times.
- Record intervention application and termination.
- Include intervention definitions in experiment provenance.
- Include their effects in run metadata.
- Support deterministic event scheduling.
- Preserve existing intervention behavior.

An omitted until must retain the documented existing or default semantics; it must not silently become a permanent perturbation if the model expects a temporary one.

Hash compatibility: new fields must be omitted when unused. Existing experiment and intervention hashes must remain unchanged.

Overlap and ordering: the adopted design does not specify how overlapping interventions on the same parameter are resolved. Before implementation, define: whether overlapping interventions are permitted; how simultaneous starts and ends are ordered; how multiple multiplicative or additive perturbations compose; whether an intervention restores the original parameter or the value established by another active intervention; how checkpoint restoration reconstructs active interventions. These semantics must be explicit and tested.

### 3.7 Biological evidence context

File: `domain/evidence.py`

Extend the existing EvidenceRecord context schema additively. Sprint A1 established the evidence-context foundation. This deliverable completes or aligns the schema with the Phase 0 requirements rather than introducing a duplicate context structure.

Required contextual information: species; tissue; anatomical site; biological system; assay or measurement method; sample size; time point; effect direction; effect size; units; uncertainty.

The schema must represent: human scalp findings; mouse dorsal skin findings; cultured dermal-papilla findings. Context must distinguish species from anatomical site and experimental system. A human scalp clinical observation must not be treated as equivalent to a mouse dorsal-skin experiment.

Evidence validation: references must be bibliographically verified before use as trusted published sources. Each parameter source must identify the claim it supports. Species or context mismatches must be explicitly annotated. Mouse findings cannot silently determine human parameter values. Conflicting evidence must be preserved. Uncertainty must remain visible in model documentation.

New fields must be omitted when unset to preserve existing model hashes.

### 3.8 Population observables

File: `discovery/metrics.py`

Introduce observables for the new representation.

Phase fractions — required observable names:

- `fraction:phase=anagen`
- `fraction:phase=catagen`
- `fraction:phase=telogen`
- `fraction:phase=exogen`

For a population of N follicles: f_i(t) = N_i(t) / N(t), where N_i(t) is the number of follicles currently in phase i. The sum of phase fractions should equal one when all follicles are assigned to exactly one of the modeled phases. Any representation of removed or inactive follicles must have explicitly documented denominator semantics.

Shedding rate: define shedding rate as the number of shedding transitions per unit time: R_shed = ΔN_shed / Δt. Its unit is inverse time multiplied by follicle count. The implementation must distinguish: instantaneous or event-based shedding observations; interval-averaged shedding rates; cumulative shedding counts. These are not interchangeable.

Time to return to baseline: add an observable for recovery following a transient disturbance. It must report the time required for a declared population observable to return to its baseline acceptance band. The baseline, acceptance band, evaluation window and persistence requirement must be explicitly defined. A transient crossing of the baseline must not automatically count as recovery. The precise threshold and persistence interval must come from the validation specification or a documented modeling decision.

Documentation: every observable must document its mathematical definition; units; sampling semantics; interpretation; limitations; whether it is directly measurable or a derived simulation quantity.

### 3.9 Healthy human-scalp follicle model

Files:

- `biology/hair/__init__.py`
- `biology/hair/cycle.py`

Create a healthy scalp follicle population model. This model is the foundational biological application of UNIT_POPULATION.

Required model characteristics: reference context human scalp; individual follicles with persistent identity; four declared categorical phase values; continuous phase-age state; persistent cycle history; non-exponential phase durations where specified; asynchronous population behavior; explicit initial population conditions; evidence-linked parameters; traceable assumptions; reproducible simulation.

The model must implement the phase-transition structure defined in `follicle-cycle-spec.md`. It must not invent additional mechanisms or transition pathways.

Initial conditions: the initial population must be defined using the Phase 0 specification and validation targets. If the model starts at stationary phase proportions, this must be clearly distinguished from a model that simulates follicles from an initial synchronized condition until a stationary distribution emerges. These are different experiments and should not be conflated.

Parameter provenance: every parameter must have a declared unit; a source or explicit assumption; a corresponding evidence assessment where applicable; a biologically meaningful interpretation; a documented uncertainty or range where available. No undocumented numerical defaults are permitted.

### 3.10 Telogen-effluvium model

File: `biology/hair/telogen_effluvium.py`

Create a transient perturbation experiment using the healthy follicle model. The model represents a population-level disturbance followed by delayed shedding and eventual recovery.

Required behavior:

- Begin from a validated healthy baseline.
- Apply a temporary trigger through a duration-based parameter intervention.
- Allow individual follicle transitions to respond to the changed hazard.
- Preserve the normal phase-transition machinery.
- Record the timing and magnitude of the perturbation.
- Observe the delayed shedding response.
- Continue simulation through recovery.
- Compare the results with independent human-scalp validation targets.

The model must not directly force a population-wide shedding event at the time of the trigger. The delayed response must emerge from the modeled follicle transitions.

Scientific interpretation: the expected biological signature is delayed shedding following a disturbance that affects the follicle cycle. The delay should be consistent with the phase progression and durations defined by the scientific specification. The implementation must not hardcode a universal two-to-three-month lag; that value is a biological expectation to be tested against the actual model parameters and independent validation data.

Recovery: recovery must be evaluated against a declared healthy baseline and the acceptance criteria in deliverable 0.3. The model must distinguish recovery of population phase proportions from recovery of shedding rate. A model that returns to baseline in one observable but not another must report that distinction.

Provenance: the experiment must record the trigger definition; start and end times; parameter targets; perturbation values; random seed; model hash; mechanism versions; simulation-code fingerprint; evidence and review status.

### 3.11 Construct and Discover UI

Files: existing Construct workspace implementation; existing Discover workspace implementation; associated UI models, widgets and tests.

No new workspaces are created.

Construct — support categorical state construction and editing. Users must be able to: declare categorical state variables; define allowed values; select initial values; inspect state-transition mechanisms; inspect transition source and target phases; view parameter units and evidence; inspect persistent and phase-local state definitions. Validation errors must explain invalid categorical assignments and incompatible units.

Discover — add phase-fraction visualization. Users must be able to plot: anagen fraction over time; catagen fraction over time; telogen fraction over time; exogen fraction over time; shedding rate over time; time to return to baseline. Plots must retain existing provenance and review-status indicators. The UI must distinguish an unreviewed computational hypothesis from a biologically reviewed model. The implementation must use existing workspace patterns rather than creating a parallel interface architecture.

## 4. Mathematical and scientific validation

Validation is a release requirement, not an optional follow-up.

### 4.1 Renewal-theory analytical oracle

For independent follicles cycling through phases with mean durations d_i, the stationary fraction in phase i is f_i = d_i / Σ_j d_j. This result holds for arbitrary phase-duration distributions under the assumed independent renewal-cycle structure, provided the cycle is regenerative and the stated mean durations are finite.

The stationary population shedding rate is R_shed = N / Σ_j d_j. Here, one complete cycle produces one shedding event.

Important modeling qualification: the oracle assumes a complete, recurring cycle and a consistent definition of the phase durations. If exogen is an event rather than a finite-duration phase, the denominator must reflect the actual modeled cycle duration. If individuals can be removed, pause indefinitely or take alternative transition pathways, the simple formula requires modification.

Tests must compare simulated results against the appropriate analytical prediction. Acceptance must use statistically justified sampling tolerances, not arbitrary percentage thresholds.

### 4.2 Phase-duration distribution tests

Use statistical tests to compare simulated durations against their specified distributions. Required approach:

- Generate simulated follicle trajectories.
- Extract observed phase durations.
- Compare each phase against its declared theoretical distribution.
- Apply Kolmogorov–Smirnov tests where their assumptions are satisfied.
- Use appropriate treatment of censored observations.
- Report sample size and test statistics.
- Check that the event-location mechanism does not distort the distribution.

Tests must cover both age-dependent hazards and method-of-stages implementations if both are supported by the engine. For method-of-stages models, test the resulting aggregate duration distribution, not merely the individual exponential stage transitions.

### 4.3 Healthy human baseline consistency

Use the textbook baseline values identified in the Phase 0 design: anagen approximately three years; catagen approximately two weeks; telogen approximately three months; reference Paus and Cotsarelis (1999).

The expected renewal-theory proportions are approximately: anagen 91%; catagen 1%; telogen 8%.

The expected stationary shedding rate for approximately 100,000 follicles is around 83 hairs per day, assuming the simplified three-phase calculation and one shedding event per complete cycle.

These are internal-consistency checks, not substitutes for independent validation targets. The model must explain any differences arising from its actual phase definitions or duration distributions.

### 4.4 Telogen-effluvium validation

The transient perturbation must produce a delayed shedding response. Validation must compare: delay from trigger to increased shedding; peak shedding magnitude; duration of elevated shedding; recovery time; return of phase fractions toward baseline.

Numerical acceptance ranges must be taken from the held-out targets in deliverable 0.3. The model must not be calibrated against those same targets.

### 4.5 Statistical uncertainty

Population-level stochastic variability must be quantified. Where repeated runs are needed: use declared random seeds; use the existing replicate infrastructure; report uncertainty intervals; distinguish individual-level variation from between-run variation; preserve complete run provenance. A single favorable simulation is not sufficient validation.

## 5. Regression, compatibility and reproducibility tests

### 5.1 Bit-identical regression

This is a hard release gate. Run: golden project regression; full existing unit-test suite; full integration-test suite; Sprint 7 division-time distribution tests; existing cell-population event tests; existing operator-splitting tests; existing checkpoint and resume tests; SBML import/export regression tests; existing model and experiment hash comparisons.

Existing cell-population runs must remain bit-identical. The implementation must not alter: random-number draw order; event scheduling order; existing hazard integration behavior; floating-point evaluation order; checkpoint serialization; existing representation routing.

If any golden output changes, the sprint does not pass acceptance.

### 5.2 Serialization and hash stability

Verify: existing StateVariableSpec documents retain identical serialization; existing model hashes remain unchanged; existing experiment hashes remain unchanged; existing intervention hashes remain unchanged when new fields are unused; existing run records remain readable; new representation values serialize consistently; new fields are omitted when unset.

### 5.3 New representation reproducibility

Verify: same model, seed, configuration and software fingerprint produce identical runs; checkpoint/resume reproduces uninterrupted execution; run reuse identifies identical inputs correctly; a change in model parameters or mechanism version prevents inappropriate reuse; transition histories survive serialization and checkpoint restoration.

### 5.4 Persistent-history tests

Explicitly test that:

- A follicle retains its ID after every phase transition.
- Its cycle count increments only under the declared cycle-completion rule.
- Its cumulative variables survive phase changes.
- Phase-local elapsed time resets appropriately.
- Unrelated internal state does not reset.
- Checkpoint restoration preserves all persistent history.
- A model with an accumulating internal variable produces the same result with and without checkpoint interruption.

These tests establish the architectural foundation for progressive changes across successive follicle cycles.

## 6. Scientific governance and review requirements

All new biological components inherit the Sprint A1 review system. The following remain distinct: evidence quality; bibliographic verification; technical review; biological review.

Every mechanism, transition rule, intervention and parameter source must have traceable provenance.

Technical review checks: compilation; dimensional consistency; mechanism contracts; parameter provenance; bibliographic verification; evidence assessments; model assumptions.

Biological review requires a named human expert with credentials. AI assistants must never create human_expert review records. No automated process may promote a model to biologically reviewed.

Run-level status: every run must preserve the review snapshot applicable at execution time. Unreviewed results must remain visibly unreviewed in Discover and other reports. The project must not describe a simulated telogen-effluvium intervention as clinically effective.

## 7. Risks and mitigations

| Risk | Consequence | Mitigation |
|---|---|---|
| Incorrect phase-duration distributions | Unrealistic cycle dynamics | Require Phase 0 distributions and statistical tests |
| Exponential anagen approximation | Biologically implausible duration variability | Require age-dependent hazards or Erlang stages |
| Loss of individual history | Prevents progressive disease modeling | Separate persistent state from phase-local state |
| Event-location errors | Biased phase-duration distributions | Retain integrated-hazard event localization and test against analytical distributions |
| Changes to existing RNG behavior | Breaks reproducibility | Preserve existing cell engine execution path and golden tests |
| Incorrect competing-event selection | Biased transition probabilities | Test relative-hazard selection analytically and statistically |
| Intervention overlap ambiguity | Incorrect parameter behavior | Define composition and event ordering before implementation |
| Species-transfer errors | Mouse findings misapplied to human scalp | Enforce context and species-transfer annotations |
| Calibration leakage | Misleading validation results | Freeze disjoint calibration and held-out datasets |
| Overfitting to textbook averages | False confidence in biological validity | Use independent validation targets |
| Insufficient human evidence | Uncertain parameter estimates | Preserve uncertainty and explicitly label assumptions |
| Excessive scope | Delayed validation | Exclude spatial and disease-specific expansions |
| Inadequate biological review | Unsupported scientific claims | Keep results unreviewed until expert approval |

## 8. Explicit decisions still required

The adopted architecture establishes the direction, but several details must be resolved before their implementation.

### 8.1 Phase topology and exogen semantics

Deliverable 0.1 must determine whether exogen is: a separate finite-duration phase; a shedding event associated with the end of telogen; or a separate state with a distinct biological duration and transition. This decision affects the renewal-theory oracle, observable definitions and shedding-rate calculation.

### 8.2 Duration-distribution choices

The specification permits age-dependent hazards and Erlang stages. Deliverable 0.1 must identify the appropriate distribution for each phase, including its parameters and sources. The implementation must not choose an Erlang approximation solely because it is computationally convenient.

### 8.3 Persistent-state schema

The engine must support arbitrary declared persistent state and explicitly phase-local state. The exact serialization representation, cycle-count semantics and transition reset declarations must be settled during the domain-design stage. The requirement to preserve individual history is not optional.

### 8.4 Shared-environment semantics

The adopted design permits transition hazards to depend on shared environmental conditions. The precise environment-update model is not yet specified. The initial implementation should support reading declared shared environmental parameters without introducing unapproved follicle-to-follicle interactions. Whether the environment is static, externally time-varying or dynamically updated must be specified for each experiment.

### 8.5 Competing-transition numerical semantics

The engine design must establish how competing hazards are integrated, evaluated and selected when they share a source phase. It must also define behavior at simultaneous intervention boundaries and other scheduled discontinuities.

### 8.6 Parameter intervention composition

Overlapping interventions, parameter restoration, simultaneous event ordering and checkpoint behavior need explicit semantics.

### 8.7 Statistical acceptance thresholds

The Phase 0 validation targets must supply the actual biological acceptance ranges. The engineering team must define statistically justified simulation tolerances for the mathematical tests. These are separate requirements.

### 8.8 Evidence-context migration

Sprint A1 already established structured evidence context. The implementation must inspect the merged schema and extend it only where required. Duplicate fields or unnecessary migrations are unacceptable.

## 9. Acceptance criteria

Sprint A2 is complete only when all of the following conditions are met.

Architecture:

- UNIT_POPULATION is a supported representation.
- Categorical state variables compile and validate correctly.
- Physical units work for the new representation without weakening existing rules.
- Transition mechanisms are versioned and evidence-linked.
- Competing stochastic transitions work through integrated hazards.
- Non-exponential phase durations are supported.
- Individual identity and persistent history survive phase transitions.
- Parameter interventions support explicit durations.

Biological models:

- The healthy human-scalp follicle model is implemented using deliverable 0.1.
- The model's parameters are traceable to deliverables 0.1 and 0.3 or explicitly flagged as assumptions.
- The telogen-effluvium experiment uses a transient parameter intervention.
- Delayed shedding emerges from the model rather than being artificially scheduled.
- The model is compared with independent held-out validation targets.

Scientific validation:

- Renewal-theory predictions are reproduced within justified sampling error.
- Phase-duration distributions pass their declared statistical tests.
- The textbook human baseline consistency checks pass or have documented explanations for discrepancies.
- Telogen-effluvium lag and recovery are evaluated against held-out data.
- Every result retains uncertainty and provenance.

Governance:

- Review states propagate to models and runs.
- No AI-created human-expert review records exist.
- Unreviewed results remain visibly labelled.
- Species and evidence-context mismatches are explicit.

Regression:

- Golden project remains bit-identical.
- Existing cell-population runs remain bit-identical.
- Sprint 7 tests remain unchanged.
- Existing model and experiment hashes remain unchanged.
- Full test suite, lint and strict type checks pass.

Interface:

- Construct supports categorical state.
- Discover plots phase fractions and shedding.
- Existing workspace architecture is preserved.
- No new workspaces are introduced.

## 10. Explicit non-goals

The following must not be added to this sprint:

- Complete androgenetic alopecia simulation.
- Follicular miniaturization mechanisms.
- Alopecia areata.
- Scarring alopecia.
- JAK/STAT disease modeling.
- Clinical treatment-response prediction.
- Individual patient prognosis.
- Three-dimensional scalp geometry.
- Spatial follicle neighborhoods.
- Neighbour-to-neighbour signalling.
- Intrafollicular compartment models.
- Automated PubMed ingestion.
- Automated biological review.
- New simulation engines outside the existing VITALIS architecture.
- New UI workspaces.
- Unvalidated biological parameters introduced for demonstration purposes.

The architecture should permit later extensions without implementing them prematurely.

## 11. Recommended implementation order

The following is the authoritative execution sequence for the sprint.

- Stage 1 — Scientific inputs: complete follicle-cycle-spec.md; complete validation-targets.md; verify the relevant bibliography; freeze calibration and held-out validation assignments; record unresolved assumptions.
- Stage 2 — Domain architecture: extend StateVariableSpec; add categorical state validation; extend representation-specific unit validation; add UNIT_POPULATION; define persistent and phase-local individual state.
- Stage 3 — Mechanism architecture: add STATE_TRANSITION; implement the hair-cycle mechanism library; add mechanism and transition validation; test non-exponential hazard functions independently.
- Stage 4 — Simulation engine: extend the compiler; implement competing state transitions; preserve existing cell-population behavior; add persistent individual history; test exact event localization; test checkpoint and resume.
- Stage 5 — Experiment infrastructure: extend parameter interventions; implement duration and overlap semantics; complete evidence-context alignment; implement phase fractions and shedding observables; implement recovery-time metrics.
- Stage 6 — Biological applications: implement biology/hair/cycle.py; validate the healthy baseline; implement biology/hair/telogen_effluvium.py; compare against held-out targets; document discrepancies and uncertainty.
- Stage 7 — UI and release: add categorical state support to Construct; add phase-fraction plots to Discover; verify scientific review indicators; run all regression and reproducibility tests; run lint and strict type checks; produce the Sprint A2 validation report; merge only after all acceptance criteria are satisfied.

## 12. Final definition of success

Sprint A2 succeeds when VITALIS can represent and simulate a population of individual human-scalp hair follicles undergoing biologically meaningful, asynchronous and non-exponential phase transitions.

The engine must preserve each follicle's history across successive cycles, reproduce the mathematical predictions of renewal theory, and retain bit-identical behavior for all existing cell-population models.

The healthy cycle model must establish a defensible baseline. The telogen-effluvium model must demonstrate that a transient perturbation can produce a delayed population-level shedding response and subsequent recovery consistent with independent human evidence.

Most importantly, the result must be scientifically interpretable. A successful simulation is not simply one that runs. It is one whose parameters, assumptions, evidence, uncertainty, execution and validation can all be independently examined.

The priority is a trustworthy follicle-cycle foundation, not the number of diseases or interventions simulated.

## Implementation observations (from the drafting review)

Three things deserve particular attention before beginning coding:

1. Phase 0 is currently a real dependency. The repository's Phase 0 plan identifies follicle-cycle-spec.md and validation-targets.md as deliverables 0.1 and 0.3. The plan above does not assume they already contain finalized parameter tables or numerical targets.
2. The renewal-theory oracle needs careful treatment of exogen. Whether exogen is a finite-duration phase or an instantaneous shedding event changes the mathematical denominator and the interpretation of shedding rate. This must be settled in 0.1.
3. Persistent history is an architectural requirement, not a future convenience. If the engine only retains the current phase and elapsed phase time, it will need a disruptive redesign when androgenetic alopecia introduces progressive changes across successive cycles.

Recommendation: begin with Stage 1 — finish and freeze the two Phase 0 scientific documents, then implement the generic engine infrastructure in parallel with the scientific review where practical.

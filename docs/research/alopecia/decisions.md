# Alopecia platform: modelling decisions

Decisions the buildout plan (§13) asks the implementer to make and record. Each states
what was decided, the evidence it rests on, and what would change it. Sources are cited
by registry number ([references.md](references.md)) or, for sources outside the
registry, by PMID; "abstract only" means the full text was not readable from this
environment and nothing beyond the abstract was used.

## D1 — Exogen and the empty-follicle interval (decided 2026-12-09)

**Decision.** Shedding (exogen) is an **event** at the end of telogen, not a phase. The
interval between shedding and the emergence of the next anagen hair is a separate,
finite-duration phase, **latency** (also called kenogen), whose duration may be zero.

Cycle: anagen → catagen → telogen → (shedding event) → latency → anagen.

**Evidence.**

- R2 (Halloy et al. 2000, full text): the human scalp cycle "successively goes
  through the anagen, catagen, telogen, and latency phases", latency being the
  "absence before a new anagen phase is initiated"; the authors' automaton uses
  anagen, telogen and latency states, fitted to 14 years of phototrichogram data from
  10 men.
- Courtois et al. 1994 (PMID 8003330) and 1995 (PMID 7756156), abstracts only, same
  cohort: male pattern alopecia and ageing both bring "longer latency periods between
  the fall of a hair and the onset of regrowth".
- Redmond et al. 2023 (PMID 37237288, open access): miniaturisation is characterised by
  shorter anagen and "a prolongation of the dormant phase (kenogen)".

**Consequences.**

- The renewal-theory oracle's cycle length is d_anagen + d_catagen + d_telogen +
  d_latency. Phase fractions are fractions of follicles; the fraction of follicles
  *with a visible hair* excludes latency. Tests and observables must say which they use.
- Shedding rate = N / (mean cycle length) in the stationary state, one shed hair per
  cycle.
- The textbook "91 / 1 / 8 %" and "about 83 hairs a day" figures assume zero latency;
  they remain a consistency check for that special case only.
- Latency is the state that AGA and ageing lengthen (A4 uses it), so it is modelled
  explicitly from the start.

**Would change if:** an expert reviewer or a primary source shows that exogen has a
measurable, mechanistically distinct duration in human scalp that matters for an
observable we report.

## D2 — Phase-duration distributions (decided 2026-12-09)

**Decision.** Each phase's duration is log-normal, moment-matched to the measured mean
and standard deviation (in months), and executed as an age-dependent hazard
λ(a) = f(a) / S(a) on the phase age a. Erlang stages are not used for these phases.

**Evidence.** R2 (full text) fitted exactly this family to the Courtois data per phase
and per subject, and it reproduces the measured histograms and the fluctuating phase
fractions. The data show a mode at 1–2 months and a long tail for anagen and latency;
an Erlang distribution with CV ≈ 1 or above degenerates to the exponential (k = 1),
which cannot have that mode, so Erlang stages cannot represent these spreads.

**Known shortfall.** R2 reports that the log-normal under-weights 1–2 month durations.
The A2 distribution tests therefore compare simulated and measured histograms at
monthly resolution and report the discrepancy instead of hiding it.

**Would change if:** the full Courtois data (or another cohort) show a family that fits
the short durations better, or an expert reviewer objects to the moment-matching
interpretation of R2's μ and σ (see follicle-cycle-spec §3.1).

## D3 — Overlapping interventions (decided 2026-12-09, default adopted)

Interventions on the same parameter whose active intervals overlap are rejected at
validation unless the model declares a composition rule for that parameter
(multiplicative or additive, applied in a stated order). At equal timestamps, starts are
applied before ends. A checkpoint restore rebuilds the active set from the intervention
list and the restore time, so a resumed run matches an uninterrupted one bit for bit.
Designed and tested in A2, together with `until`, because A8's combinations depend on it.

Implementation (A2): intervals are half-open `[time, until)`, so windows that abut do
not overlap. The value in force is the parameter's base value with the one active
sustained intervention applied; it is recomputed once every event due at an instant has
been applied, so the start-before-end order cannot change it. Instantaneous
interventions (no `until`) change the base value, including while a window is active.
No composition rules exist yet, so any overlap of sustained interventions on the same
parameter is rejected (`intervention.overlap`). `until` is accepted for unit-population
parameter targets only; the molecular and cell-population engines reject it.

## D4 — Environment semantics (decided 2026-12-09, default adopted)

Shared environment variables are declared parameters, static or externally
time-varying per experiment. There is no follicle-to-follicle coupling in this campaign.
R5 (mouse) shows coupled, self-organising regeneration waves in mouse skin; human scalp
cycling is treated as independent per follicle, as in R2. This is an assumption and is
recorded with species-transfer reasoning wherever mouse coupling evidence is cited.

## D5 — Statistical tolerances (decided 2026-12-09, default adopted)

Simulation-versus-oracle tolerances come from sampling error: a stated multiple (3, for
a false-failure rate below about 0.3 % per check) of the standard error of the simulated
estimate, or a Kolmogorov–Smirnov test at a stated significance level for distributions.
Every tolerance is derived in the test that uses it. No round-number percentages.

## D6 — Unit state and compartments (decided 2026-12-09, implementer default for A3)

Recorded by the implementer under the plan's rules (built on demand, no parallel
architecture); the owner may revise it.

**Compartments are containment, not separate simulations.** A follicle's compartments
(bulge, hair germ, bulb with matrix and dermal papilla, root sheaths, hair shaft, dermal
sheath, sebaceous gland, perifollicular tissue) and cell populations are entities the
follicle `contains`, directly or through another compartment. Every numeric variable
declared on the follicle or on any entity in its containment tree is a *unit variable*:
each follicle carries its own value. A compartment without variables adds structure
only, so a fully compartmented follicle without variables runs exactly like A2 (the exit
gate). The surrounding dermis is not a per-follicle compartment: what follicles share
is the environment (D4).

**Typed variables.** A variable is continuous, count, boolean or categorical; numeric
ones may declare a valid range, an uncertainty statement and evidence. Counts and
booleans have no unit. Each unit variable needs one initial value, which every unit
starts from; per-follicle heterogeneity at the start is A4's (regional susceptibility).
Vector variables are not built: no mechanism needs one yet.

**Change happens at transitions.** A unit's variables change only when it takes a
transition, by the transition's declared updates (set, add, multiply), clipped to the
valid range and to zero when non-negative; clips are counted in the solver statistics.
There is no within-phase dynamics, so hazards stay piecewise constant and sampling stays
exact. Continuous compartment dynamics and local signalling are deferred to the first
module that needs them (A4/A5), as the plan's built-on-demand rule requires.

**Coupling to timing is by scale bridges**, the existing mechanism: a bridge maps a
unit variable (`per_individual`) or an environment variable (`shared`) to a transition
parameter. Only parameters a contract declares bridgeable can be bridged, so version
1.1.0 of the log-normal and constant-hazard contracts mark them bridgeable; 1.0.0 is
unchanged and stays registered. Interventions may not target a bridged parameter; they
change the bridge's source instead. Environment variables take interventions, including
sustained ones under D3.

**Event-driven transitions.** A fixed-duration transition fires exactly its duration
after entry (a scheduled transition; it must be the only exit of its state). A threshold
transition fires as soon as the unit is in its source state and a watched unit variable
is below / above the threshold; it takes precedence over hazard exits. Because unit
variables only change at transitions, the condition is checked on entry and whenever an
intervention changes the threshold. Changing a duration or threshold by intervention
reschedules units already in the state. Explicit branch probabilities and delayed
effects are deferred to first need; competing hazards already give stochastic branching.

**Would change if:** a module needs within-phase dynamics (then an integrator per unit
variable, with event location, replaces the piecewise-constant assumption), or
follicle-to-follicle coupling (D4 would change first).

## D7 — Transition rules and per-unit starting spreads (decided 2026-12-09, implementer default for A4)

Recorded by the implementer under the plan's rules; the owner may revise it.

**Transition rules.** A mechanism with execution type `transition_rule` computes new
values of unit variables when a unit takes the transition named by its binding. It
reads unit or environment variables and writes continuous unit variables. All of its
variables are dimensionless (relative quantities). This keeps D6's rule that variables
change only at transitions, so sampling stays exact. It also lets a module express
*why* a value changes as a mechanism with its own contract, evidence and parameters,
instead of as a scripted factor. Rules run after the transition's declared updates, in
dependency order per transition (a topological sort). A cycle between rules, or two
rules writing one variable on the same transition, is a compile error. Outputs are
clipped to the variable's valid range, and clips are counted
(`clipped_rule_values`). A non-finite output stops the run.

**Starting spreads.** An initial condition may carry `distribution: {kind: lognormal,
cv}`. Each unit then draws its own starting value: a log-normal with the declared value
as its mean. Spreads are drawn after every other initial draw, so models without one are
unchanged. They apply to positive continuous unit variables only. They are rejected for
environment variables and for every non-unit-population compiler. They are also
rejected under a stationary start when the variable feeds a bridge or a threshold,
because that start assumes identical units. An initial override changes the mean and
keeps the spread.

**Sensitivity on initial values.** `local_sensitivity` takes `<entity>:<variable>`
targets, so exposure and sensitivity values rank alongside mechanism parameters.

**Would change if:** a module needs within-phase signalling (D6's would-change
applies), or rules with units other than 1 (unit conversion at the ports would be
needed).

## D8 — Environment rules and empty states at a stationary start (decided 2026-12-09, implementer default for A5)

Recorded by the implementer under the plan's rules; the owner may revise it.

**Environment rules.** A mechanism with execution type `environment_rule` computes
derived environment variables from other environment variables. It reads through
`modifier` ports and writes through `produced` ports, all dimensionless. The engine
evaluates every rule, in dependency order, at the start of a run, after every
environment intervention (including the end of a sustained window) and on resume. A
rule's output follows its inputs at once: it is quasi-steady, with no kinetics. Between
those moments nothing changes, so the hazards that read derived variables through
shared bridges stay piecewise constant, and sampling stays exact (D6).

The following are compile errors: two rules writing one variable, a cycle between
rules, a port bound outside the environment, or a non-dimensionless variable. An
intervention on a derived variable is rejected (`intervention.derived_target`): the
change has to go through an input. This keeps D4 intact. The environment stays shared
and externally driven, and the rules only compute what follows from the inputs.

**Stationary start with exits that cannot fire.** A hazard exit whose rate is zero at
time zero is ignored by the stationary start. That is checked after shared bridges are
evaluated on the starting environment, environment rules included. If the remaining
exits form one cycle from the first state, the cycle starts at its equilibrium. States
reachable only through ignored exits start empty. A competing exit with zero hazard
does not change the others' equilibrium, so this start is exact. Models without such
exits are unchanged (same weights, same draws).

**Would change if:** immune kinetics matter (T-cell accumulation or decay over weeks).
Environment variables would then need their own dynamics, which D4 excludes today. A
module needing that should revisit D4 and D8 together.

## D9 — Fibrosis reversibility lives in follicle state, not in environment dynamics (decided 2026-12-09, implementer default for A6)

Recorded by the implementer under the plan's rules; the owner may revise it.

The A6 modules must represent the key clinical fact that transient inflammatory or
injury change is reversible while fibrotic/scarring loss is permanent. The environment
in this engine is externally driven and shared, and its derived variables are
quasi-steady (D4, D8): it has no dynamics of its own, so an accumulating ECM mass with
hysteresis cannot live there.

**Decision.** Reversibility is a property of the **follicle state machine**, not of the
signals. A reversible change is a follicle state with a path back to the cycle
(`inflamed`, `niche_damaged`, `injured_matrix`); a permanent change is an **absorbing**
follicle state with no exit (`scarred`, `lost`). The fibrosis library (quasi-steady, like
the immune library) supplies the *instantaneous* drives — net ECM accumulation, niche
injury — that set the rate into the absorbing state; it carries no memory. The engine
already treats a state with no exit as absorbing (`transition.absorbing_state`), and the
stationary start leaves it empty when the disease is off, so no engine change is needed
and existing models stay bit-identical.

**Consequences.**
- "Regeneration of destroyed follicles" is **structurally zero** in these models: there
  is no transition out of the absorbing state. This is reported as a hard zero, never
  blended into the other outcomes.
- Persistence depends on the follicle having crossed into the absorbing state, not on any
  environment variable staying high. Suppressing an input stops *new* entry but cannot
  undo what has scarred.

**Would change if:** the project needs ECM mass with genuine hysteresis (a variable that
stays high after its driver falls). That needs environment dynamics, which D4/D8 exclude
today; a module needing it should revisit D4, D8 and D9 together.

## D10 — Ingestion proposes; humans accept; calibration is audited against a frozen set (decided 2026-12-10, implementer default for A7)

Recorded by the implementer under the plan's rules; the owner may revise it.

A7 brings outside data into the engine. The risk is that automated ingestion quietly
manufactures trusted biology — by asserting what a paper "shows", by letting repetition
stand in for evidence, or by fitting a parameter to a target and then citing that target
as validation.

**Decision.** Three rules, enforced in code, not just prose.

- **Ingestion only proposes.** Every automated claim is born at status `PROPOSED` and can
  only become trusted through an A1 human review record. No code path in
  `evidence/claims.py` yields `ACCEPTED`. Automated bibliographic verification asserts
  identifier identity only (`verified_by = "automated ingestion (bibliographic identity
  only)"`); it never touches `supported_claims`. `classify()` requires a context and never
  returns `ESTABLISHED_HUMAN` — "established in humans" is a human judgment. A record with
  no context is left *unclassified*, not guessed.
- **Repetition never promotes; conflict is preserved.** The dataset registry is idempotent
  for an identical record but raises `DatasetConflict` on a different record under the same
  id, and keeps versions side by side. Proposing the same claim twice yields two proposals,
  never a stronger status.
- **Calibration is fit against the frozen calibration set only, and audited.** Fitted
  values are written back as parameter sources carrying `CalibrationProvenance` (method,
  dataset, date) with uncertainty as a **range**, never a fake-exact point.
  `audit_parameter_sources` flags any evidence-backed or calibrated parameter that cites an
  id outside the calibration set. This is the mechanical form of the findings-note lesson:
  do not tune to a target and then cite it as validation; held-out targets stay held out.

**Consequences.**
- The exit-gate demo (GSE66664, `evidence-demo`) can show a real dataset flowing
  ingest → normalize → proposal → visible PROPOSED state with full provenance, and a CLEAN
  audit of the healthy cycle, without any of it becoming trusted biology.
- Schema growth is additive: the new `EvidenceContext` fields and the `calibration` field
  on `ParameterSource` are omitted when unset, so existing content hashes stay
  bit-identical and no parallel schema is introduced.

**Would change if:** the project adds a reviewed ingestion mode where a trusted curator's
action (still an A1 review record) is captured at ingest time, or needs derived
quantities computed from raw matrices — both extend this pipeline rather than bypass it.
## D11 — AGA setpoint semantics: absolute vs relative (ADOPTED 2026-12-10, owner decision)

**Status: ADOPTED — option A (absolute), by the owner (Alek, 2026-12-10).** The setpoint
is a follicle property, fixed at build. Timed interventions run under the absolute reading
by construction; the relative reading is an artifact of static overrides recomputing the
anchor. The proposal and reasoning below stand as the record; the owner's ruling and its
conditions are at the end of this entry.

**The question (findings-2026-12-09.md §4).** The AGA miniaturization setpoint is the
growth signal of the threshold follicle, computed in `build_aga` from `reference_growth`
under the model's parameters. Two routes to the *same* nominal perturbation (reduce the
DHT signal 70% from month 0) disagree qualitatively:

- **Timed intervention** (systemic exposure set to 0.3 at a start time): the setpoint is
  **fixed at build** — an *absolute* reading. Exposure is not an input to
  `reference_growth`, so the anchor does not move. Result: ~100% functional at 20 y.
- **Static override** (`androgen_conversion.k = 0.3` baked in at build): the setpoint is
  **recomputed** under the changed parameter — a *relative* reading. Because the
  conversion constant also enters `reference_growth`, the anchor moves with the signal and
  the protective effect is mostly cancelled (growth saturates in DHT). Result: ~57.7%
  functional, barely above untreated (42.8%).

The model implements **both**, chosen implicitly by the route taken. A8's intervention
framework must not keep choosing silently.

**Proposed default: the *absolute* reading** — the setpoint is an intrinsic per-follicle
susceptibility threshold, fixed at build; interventions act on signals, not on the
threshold. Reasoning:

1. **Biology.** The miniaturization threshold is most naturally a property of the
   follicle's own machinery (the signaling level at which the shrink program engages), not
   a rank recomputed against the current population. An androgen-lowering perturbation
   changes the follicle's *signal*, not its intrinsic threshold.
2. **Interpretability + timing.** Only the absolute reading admits a start time; the
   relative reading (a static override) has no timing, so dose-response and timed-delay
   questions are only askable under the absolute reading.
3. **Direction of the known clinical fact** (stated as direction only, not as a model
   claim): lowering androgen signaling is *preventive* in AGA. The absolute reading
   reproduces that direction; the relative reading nearly cancels it, which the finding
   attributes to the anchor-moving artifact of computing the setpoint from the very
   parameter being overridden.
4. **The relative behavior is partly an artifact.** It appears only when the overridden
   parameter also feeds `reference_growth`; exposure (the clean lever) shows no such
   artifact. That argues the relative reading is a side effect of the build recipe, not a
   modeled biological choice.

**Consequence to decide alongside (not decided here).** Under the absolute reading, diameter
and anagen updates at re-entry multiply by min(1, g/setpoint) ≤ 1, so **a shrunk follicle
never regrows** — the perturbation is purely preventive, and the entire cost of delay is
the follicles that crossed before the start. Whether reversal belongs in the model (a
growth term > 1 for follicles whose signal recovers) is a **separate open design
question**, flagged here, not settled by D11.

**Options for Alek.**
- **(A) Adopt absolute as the default** (recommended). Static overrides that move the
  anchor are either forbidden for AGA or must carry the `relative` label explicitly.
- **(B) Adopt relative.** Then the setpoint is a population rank; timed interventions need
  a different anchor definition, and the "preventive" direction weakens — a larger
  modeling change.
- **(C) Keep both as first-class**, always labeled, decide per question. Heavier on the
  reporting surface but commits to nothing.

**Owner ruling (Alek, 2026-12-10): ADOPT A (absolute), with conditions.**
Adopting A settles the *definition* of the setpoint, not its *value*.

- **(a) Band-reporting stays mandatory.** AGA intervention results report across the
  setpoint band ×0.85–1.15 (relative to the built value) until the value is empirically
  anchored. The definition is now fixed; the value is not, so the band remains.
- **(b) Static overrides remain available, always labeled `relative`.** They are never
  mixed with absolute-reading results — reports keep them in separate labeled blocks.
- **(c) A4 model-card relabel.** The A4 model card marks its override-based sensitivity
  results as **relative-reading** (a relabel note, not a re-run).

**Rules now in force (enforced by A8).**
- Every AGA intervention/override result carries a mandatory `setpoint_reading` label,
  `absolute` or `relative`, plus the ×0.85–1.15 band per (a).
- Results from the two readings are **never averaged** and **never quoted side by side
  unlabeled**; reports group by reading and print the label on every row.
- Worked examples run under the reading their perturbation `kind` dictates (timed →
  absolute; static rule-parameter override → relative) and state it.

**Would reopen if:** the owner revisits A, or the reversal question (a growth term > 1 for
follicles whose signal recovers) is answered — that remains a separate open design item,
not settled by D11.

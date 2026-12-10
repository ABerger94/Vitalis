# Sprint A8 — Interventions + discovery (plan, docs-first)

Status: **docs-first draft for Alek's review.** No A8 code is written until the
setpoint-semantics decision (D11) is settled and this plan is accepted. This document
records the design; the carried items (D11 setpoint semantics, AA chronicity, TE recovery
adoption) are tracked in their own documents and summarized in §6.

A8 adds a way to *describe* a model perturbation with full provenance, maps the eight
required perturbation types onto the perturbation primitives that already exist, extends
the discovery toolkit on top of the existing sweeps, and ranks candidates by several
criteria at once. It introduces **no second experiment system**: every intervention and
combination runs through `ExperimentDefinition` / `ExperimentCondition` (control,
treatments, timed `Intervention`s, replicates, common-random-number seeds).

## 0. Language rule (non-negotiable, enforced by a test)

Interventions are **model perturbations**, not clinical acts. The words *treatment*,
*therapy*, and *effective* do not appear in any A8 output (report text, model cards,
observable names, CLI output, serialized contract fields) **except inside an explicit
negation** — e.g. "this is not a treatment recommendation", "not a clinical finding".
A8 ships a test (`tests/scientific/test_intervention_language.py`) that renders each
worked-example report and asserts the three words appear only on lines that also carry an
explicit negation marker. The neutral vocabulary is: *perturbation*, *intervention*
(as a model action), *predicted effect*, *response*, *candidate*.

## 1. Intervention contract

A contract is a **provenance-bearing description** of a perturbation. It carries the
required fields and *compiles down* to the existing primitives; it is not a new execution
path.

Proposed domain model `InterventionContract` (`src/vitalis/domain/intervention.py`,
Pydantic, frozen, `extra="forbid"`, omit-when-unset serializers so existing hashes are
untouched):

| Field | Meaning |
|---|---|
| `id`, `name` | identity |
| `target` | the entity / binding / environment variable acted on (the model handle) |
| `mechanism_of_action` | prose: how the perturbation is believed to act |
| `perturbation_type` | one of the eight types (§2), an enum |
| `kind` | `timed` (an `Intervention` event) or `static` (a build-time `parameter_overrides` / `initial_overrides`) — see §3 and D11 |
| `magnitude` | a `Quantity` (value + unit); for a `multiply` a dimensionless factor |
| `operation` | `set` / `add` / `multiply` (for timed) or the override semantics (for static) |
| `selectivity` | prose + optional structured off-target list; records the "acts only on X" assumption |
| `duration` | `Quantity` time, or "sustained"; maps to `Intervention.until` or a static override |
| `timing` | start time (`Intervention.time`); absent for a static override |
| `dose_response` | optional: a tuple of (magnitude, predicted-observable) points when the model supports a graded response; otherwise `None` with a stated reason |
| `off_target_effects` | the observables that must be reported alongside the intended one (adverse / collateral), named explicitly |
| `evidence_refs` | `ParameterSource`-style references for every quantitative choice; an unsupported magnitude is flagged `assumption` |
| `validation_status` | `unvalidated` \| `calibration-set` \| `held-out-compared` — never "validated" without a target |
| `setpoint_reading` | **mandatory** for any AGA contract until D11 is decided: `absolute` or `relative` (see D11 and §3) |

`contract.compile(model) -> (ValidationReport, list[Intervention] | overrides)` turns a
`timed` contract into `Intervention`s and a `static` contract into
`parameter_overrides` / `initial_overrides`, reusing `compile_interventions`' existing
target resolution and unit checks. Nothing bypasses that validation.

A contract carries provenance but **asserts nothing about efficacy**: `validation_status`
starts at `unvalidated`, and a contract never sets a claim to trusted (A1 review and the
A7 rule still hold).

## 2. The eight perturbation types → model handles

Each type is expressed through an existing primitive. The third column notes whether it is
naturally `timed` (an event on a transition binding or environment variable) or `static`
(a build-time rule-parameter override), which matters because **timed interventions
cannot target rule parameters today** (`intervention.unknown_target`) — only transition
bindings and environment variables. This constraint is the mechanical root of the D11
setpoint question and is recorded per-type here.

| Type | Model handle | timed / static |
|---|---|---|
| receptor inhibition / activation | environment exposure variable (e.g. systemic androgen exposure) via multiply/set; or `receptor_activation` rule gain | exposure = timed; rule gain = static |
| enzyme inhibition | `androgen_conversion` enzyme input or its rate constant | enzyme input = timed (env); constant = static |
| gene-expression perturbation | a rule gain or an initial expression variable | static (gain) / initial override |
| cytokine neutralization | immune/environment signal variable reduced (multiply < 1) | timed (environment variable) |
| ligand supplementation | environment ligand variable increased (add / set) | timed |
| cell-population perturbation | `initial_overrides` of a unit-population count, or a state-transition hazard | initial = static; hazard = timed |
| matrix-remodeling perturbation | fibrosis env-rule drive (TGF-β / ECM) | timed (environment variable) where the drive is an env variable; static where it is a rule gain |
| environmental change | any environment variable | timed |

Where a type can only be expressed as a `static` override (a rule parameter), the contract
must set `kind = static` and carry the `setpoint_reading` label, because a static override
on the AGA model moves the miniaturization setpoint (findings §4). Where it is `timed`, it
runs under the `absolute` setpoint by construction. The contract makes this explicit
rather than letting the route silently decide (D11, interim rule).

Combinations are simply multiple contracts compiled into one `ExperimentCondition`
(several `Intervention`s and/or overrides together), with a baseline control condition and
the usual replicates/seeds. No new combination machinery.

## 3. Setpoint reading (interim rule, pending D11)

Until Alek decides D11:

- Every AGA intervention/override result **carries a `setpoint_reading` label**
  (`absolute` = setpoint fixed at build, timed interventions; `relative` = setpoint
  recomputed under changed parameters, static overrides).
- Results produced under different readings are **never averaged and never quoted side by
  side unlabeled**. The report groups by reading and prints the label in every row.
- The worked AGA example (§5) runs the perturbation under the reading its `kind` dictates
  and states which one; if both readings are shown, they appear in separate labeled
  blocks with the D11 caveat printed.

D11 (separate document) proposes a default and the reasoning for Alek.

## 4. Discovery extensions (on top of the existing sweeps)

All extend `src/vitalis/discovery/` and consume `ExperimentDefinition` results; none
replace sweeps.

- **Global sensitivity analysis** — variance-based (Sobol-style) indices over several
  parameters at once, sampled with a fixed seed; reported with replicate SE. Distinguishes
  main effects from interactions, unlike the existing 1-/2-parameter local sweeps.
- **Parameter uncertainty propagation** — sample parameters from the ranges/distributions
  that A7 calibration records (`CalibrationProvenance` value_low/value_high) and propagate
  to observable distributions. Uncertainty stays a range/distribution, never a point.
- **Multi-objective optimization** — Pareto front over several observables (e.g. predicted
  loss reduction vs an off-target observable). Reports the front, not one winner.
- **Model comparison** — run the same intervention across model versions / disease
  variants and report observable differences with provenance (reuses the run cache).
- **Robustness analysis** — how stable a candidate's predicted effect is under parameter
  uncertainty and seed; a fragile large effect is flagged.
- **Intervention-combination analysis** — enumerate combinations of contracts, run through
  `ExperimentDefinition`, report additivity / synergy / antagonism per observable.
- **Active experiment selection** — given two hypotheses (e.g. two parameter settings),
  propose the cheapest condition (fewest replicates / shortest horizon) whose predicted
  observable gap exceeds the replicate SE — i.e. the experiment that best discriminates.

## 5. Candidate ranking rule

Ranking weighs, **together and reported individually**: predicted effect (per observable),
uncertainty (range / SE / robustness), evidence quality (from the contract's
`evidence_refs` and the A7 evidence classes), and adverse / off-target observables.

- **No single composite success score as the only output.** Observables are reported
  individually in a table; any composite is optional and never stands alone.
- A large predicted effect from a **poorly supported** model (assumption-heavy sources,
  wide uncertainty, or fragile under robustness) **must not outrank** a smaller robust
  result **without an explicit written explanation** in the report. The ranker emits that
  explanation automatically when the ordering would violate the rule, naming the evidence
  and uncertainty gap.
- The ranking is Pareto-aware: dominated candidates are marked; non-dominated candidates
  are listed with their trade-offs.

## 6. Carried items (handled in their own documents)

1. **Setpoint semantics** → **decision D11** (`decisions.md`), a proposed default with
   reasoning for Alek. Interim mandatory label rule in §3 holds until he decides.
2. **AA chronicity** → design proposal in `aa-chronicity-design.md` with **draft
   validation targets frozen before any code**. This is a *proposal*; if adopted it
   **expands A8 scope** and that is recorded in the buildout log. The chronicity variable
   is **not** built silently inside A8.
3. **TE recovery targets** → adoption draft appended to `validation-targets.md` as
   **candidate held-out** endpoint definitions (JAAD 2021, Damevska 2024). **Not** added to
   the trusted registry; **no** simulation is compared against them. Adoption is Alek's
   decision.

## 7. Exit gate (what A8 code must deliver)

One worked example per disease family — AGA, alopecia areata, and a scarring/effluvium
case — each showing **baseline vs intervention vs combination**, with **uncertainty**,
**evidence quality**, and **off-target observables** in the report, and the ranking
explanation present. AGA carries its setpoint-reading label. Full suite green, A2–A5
digests bit-identical, model cards and buildout log updated, PR opened for Alek — no merge
without him.

## 8. Files (planned)

- `src/vitalis/domain/intervention.py` — `InterventionContract` and the perturbation-type
  enum.
- `src/vitalis/discovery/` — new modules: `global_sensitivity.py`, `uncertainty.py`,
  `multi_objective.py`, `comparison.py`, `robustness.py`, `combinations.py`,
  `active_selection.py`, `ranking.py` (names provisional).
- `src/vitalis/biology/hair/interventions/` — the worked-example contract catalogues per
  disease family (perturbations as model handles, every magnitude sourced or flagged
  assumption).
- CLI `intervention-demo` (or extend `discover`), model-card updates, tests under
  `tests/scientific/` and `tests/unit/`.

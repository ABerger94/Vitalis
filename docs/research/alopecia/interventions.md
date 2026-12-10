# Interventions and discovery (milestone A8)

This document describes what A8 built: a provenance-bearing way to *describe* a model
perturbation, the eight perturbation types mapped onto the primitives that already exist,
the discovery extensions layered on top of the sweeps, the multi-criteria candidate
ranking, and the one worked example per disease family. It is the implemented counterpart
of `sprint-a8-plan.md` (signed off 2026-12-10) and records the few places the code departs
from that plan.

A8 introduces **no second experiment system.** Every intervention and combination runs
through the existing `ExperimentDefinition` / `ExperimentCondition` machinery (control,
treatments, timed `Intervention`s, replicates, common-random-number seeds).

> **Language rule (plan §0, enforced by a test).** Interventions are *model
> perturbations*, not clinical acts. The words *treatment*, *therapy* and *effective* do
> not appear in any A8 output except inside an explicit negation (e.g. "no result is a
> treatment recommendation"). `forbidden_language()` in `domain/intervention.py` checks
> this line by line; `tests/scientific/test_intervention_examples.py` renders every
> worked-example report and asserts the rule holds. The contract validator applies the same
> check to a contract's own prose, so a contract that reads as a clinical claim is rejected
> at construction.

## 1. Intervention contract

`InterventionContract` (`src/vitalis/domain/intervention.py`, Pydantic, frozen,
`extra="forbid"`, omit-when-unset serializers so existing content hashes are untouched) is
a description of a perturbation that carries full provenance and *compiles down* to the
existing primitives. It asserts nothing about efficacy: `validation_status` starts at
`unvalidated` and is never `validated` — only `calibration-set` or `held-out-compared`.

Key fields: `target` (the model handle acted on), `mechanism_of_action`, `perturbation_type`
(the eight-way enum), `kind` (`timed` or `static`), `selectivity`, `setpoint_reading`
(D11), `primary_observable`, `dose_response`, `off_target_effects`, `evidence_refs`
(`ParameterSource` per quantitative choice), and the concrete perturbation itself —
`interventions` (timed `Intervention` events) **xor** `parameter_overrides` /
`initial_overrides` (static). A validator enforces the timed-xor-static rule and the
language rule.

`combine(name, *contracts)` assembles several contracts into one condition's pieces (merged
timed interventions, merged static overrides). It raises on a conflicting override of the
same handle, and — per D11 — on **mixing setpoint readings** (an absolute and a relative
result are never silently merged).

## 2. The eight perturbation types

`PerturbationType` is the eight-way enum the plan requires; each maps to a model handle and
a timed/static nature. `receptor_modulation` covers both inhibition and activation (the
direction lives in the operation and magnitude).

| Type | Model handle it acts on | Used in |
|---|---|---|
| `receptor_modulation` | an environment variable or receptor binding | AGA androgen exposure; AA JAK signal |
| `enzyme_inhibition` | a conversion-rate parameter | (available; not in a worked example) |
| `gene_expression` | an expression-level environment variable | (available) |
| `cytokine_neutralization` | a cytokine environment variable | (available) |
| `ligand_supplementation` | a growth-signal environment variable | (available) |
| `cell_population` | a unit-population count | (available) |
| `matrix_remodeling` | a matrix-recovery transition parameter | effluvium matrix recovery |
| `environmental_change` | a cycle-timing transition parameter | AGA re-entry; AA regulation; effluvium regrowth |

The three worked examples exercise four of the eight types directly; the remaining four are
constructable from existing handles and are covered by the contract/compile tests rather
than a full worked example.

## 3. Timed vs static, and D11 setpoint reading

A **timed** contract is an `Intervention` event on a transition-binding parameter
(`<binding>.<param>`) or an environment variable (`<entity>:<variable>`); a **static**
contract is a build-time `parameter_overrides` / `initial_overrides`. The compiler's
existing target resolution applies, so the same restrictions hold: a **bridged** transition
parameter and a **derived** environment variable are rejected as timed targets (intervene
on the bridge's source or the rule's input instead).

Per **D11 (adopted: absolute)**, an AGA result's `setpoint_reading` records how it must be
read: a **timed** intervention runs under the **absolute** setpoint (fixed at build), a
**static** rule-parameter override under the **relative** setpoint. The two readings are
never averaged or quoted side by side; `combine()` refuses to mix them. Because the
setpoint *value* is not yet empirically anchored, the AGA worked example additionally
reports a mandatory ×0.85–1.15 **band** around the setpoint.

## 4. Discovery extensions

Each is a **pure function of a `predict` callable** (`Mapping[str,float] ->
Mapping[str,float]`), so it tests against a cheap analytic surrogate and reuses unchanged on
the real model via `discovery/evaluator.py::ModelEvaluator` (which compiles, runs, and
averages over seeds). `tests/unit/test_discovery_algorithms.py` checks each against a
closed-form surrogate.

- **Global sensitivity** (`global_sensitivity.py`): Saltelli/Jansen first-order (S1) and
  total (ST) Sobol indices with bootstrap standard errors.
- **Uncertainty propagation** (`uncertainty.py`): Monte-Carlo over
  `ParameterDistribution`s, summarizing each observable as a distribution (mean, sd,
  p05/p50/p95, min/max) — never a bare point.
- **Multi-objective** (`multi_objective.py`): Pareto dominance over several objectives,
  returning the non-dominated front.
- **Model comparison** (`comparison.py`): tabulates observables across named model
  evaluations with the spread.
- **Robustness** (`robustness.py`): classifies an effect from paired baseline/perturbed
  samples; **fragile** when the sign is unstable or the coefficient of variation is large.
- **Combination analysis** (`combinations.py`): classifies a combination against the
  additive expectation as additive / synergy / sub-additive / antagonism.
- **Active experiment selection** (`active_selection.py`, *protected* per the owner
  ruling): picks the cheapest experiment whose predicted gap discriminates at `k` standard
  errors, or reports that none does.

## 5. Candidate ranking

`ranking.py::rank_candidates` ranks by predicted effect but weighs effect, uncertainty,
evidence quality and robustness **together**, and reports them individually — there is **no
single composite success score** as the only output. The governing rule (plan §5): a large
predicted effect from a poorly supported or fragile model **must not outrank** a smaller,
better-supported, robust one **without a written explanation**. When the raw effect order
would do that, the ranker repairs the inversion and records a mandatory explanation naming
the evidence and robustness gap.

A candidate is demoted below a smaller-effect one only when the smaller one is genuinely
better supported: the larger effect is fragile and the smaller is not, or the larger has a
strictly weaker evidence tier, or the two effects are **not cleanly separated** (their gap
is within `k` combined standard errors, errors added in quadrature) and the smaller is less
uncertain at equal evidence. A clearly larger effect from an equally- or better-supported,
non-fragile candidate keeps its rank. Every report also carries an always-present
`order_rationale` line stating whether any demotion was needed, so the ordering is never
left to inference.

## 6. Worked examples (exit gate)

One per disease family, each running baseline vs each single intervention vs the
combination through the experiment machinery, reported with predicted effects, uncertainty
(replicate spread under common random numbers, plus a parameter-uncertainty propagation
where configured), evidence quality, off-target observables, the combination interaction,
and the ranking with its rationale. Run them with
`vitalis intervention-demo <aga|areata|effluvium>`.

| Family | Primary observable (desired) | Single levers | Combination interaction (typical) |
|---|---|---|---|
| AGA | terminal/functional fraction (increase) | androgen exposure ×0.3 (timed, absolute, receptor); latency-exit mean ×2.0, slowing re-entry so fewer miniaturizing cycles (timed, absolute, environmental) | sub-additive (exposure lever saturates the fraction) |
| Areata | hair loss (decrease) | perifollicular JAK signal reduced (timed, receptor); regulation raised (environmental) | additive |
| Effluvium / injury | hair loss (decrease) | matrix-recovery rate ×2.0 (timed, matrix remodeling); latency-exit mean ×0.5, faster regrowth (timed, environmental) | synergy |

Every magnitude is an **assumption** of the research model. The AGA example carries the
D11 absolute `setpoint_reading` and the mandatory band; the areata example states the
**no-memory limitation** (intervention timing changes nothing until the chronicity
milestone adds per-follicle memory — see `aa-chronicity-design.md`); the effluvium example
reports the model's TE-recovery observable but does **not** score it against TD1/TD2, which
stay held out for a later milestone (`validation-targets.md`).

### Representative report (areata)

The areata example exercises the mandatory ranking explanation: the combination has a
marginally larger predicted effect than the single JAK lever but weaker evidence, so it is
demoted with a written explanation rather than silently ranked first.

```
2. CANDIDATE RANKING (criteria reported individually; no single composite)
   #1 jak_reduction: effect +0.5040 (SE 0.0194, evidence moderate)
       off-target: inflammatory_signal=1.0000, catagen_telogen=0.0600
   #2 jak+regulation: effect +0.5417 (SE 0.0572, evidence weak)
       off-target: inflammatory_signal=1.0000, catagen_telogen=0.0467
   #3 regulation_raised: effect +0.0591 (SE 0.0332, evidence weak)
       off-target: inflammatory_signal=1.0000, catagen_telogen=0.1733
   order rationale: recommended order departs from pure predicted-effect order; 1
     demotion(s) recorded below, each because a smaller-effect candidate is better
     supported or more robust (plan §5).
   ranking explanations (mandatory):
     - 'jak_reduction' is ranked above 'jak+regulation' despite a smaller predicted
       effect (+0.503958 vs +0.541736): 'jak+regulation' is less robust / weaker-supported
       (evidence weak, uncertainty 0.0571534) while 'jak_reduction' is not fragile,
       evidence moderate, uncertainty 0.0193756. A large effect from a poorly supported
       model does not outrank a smaller robust one (plan §5).
```

## 7. Where the code departs from the plan

- The plan named the language test `tests/scientific/test_intervention_language.py`; it is
  implemented as a parametrized test inside
  `tests/scientific/test_intervention_examples.py` (same assertion, over every rendered
  report).
- The AGA second lever in the plan sketch was "anagen prolongation" via `anagen_exit.mean`.
  That parameter is supplied by a scale bridge and so is rejected as a timed target; the
  implemented lever is `latency_exit.mean ×2.0` (slowing re-entry lowers the number of
  miniaturizing cycles), which is a non-bridged transition parameter with the same
  "generic cycle-timing, androgen-independent" framing.
- The effluvium matrix-recovery lever acts on `matrix_recovery.rate ×2.0` (the recovery
  transition is rate-parameterized), not a `.mean`.

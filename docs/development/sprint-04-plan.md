# Sprint 4: Gene regulation, environmental stress, stochastic sensitivity, evidence

Sprint 3 met all 15 MVP acceptance criteria (spec §19.3). The MVP *objective* in §19 asks
for more than the acceptance list: a small signalling network, simplified gene regulation,
a cellular signalling response, environmental stress, and sensitivity analysis in the
experimental layer. Sprint 4 closes those gaps and adds evidence editing, so model
components can move from `unvalidated` towards `supported`.

## 1. Scope delivered

| MVP objective (spec §19) | Delivered | Verified by |
|---|---|---|
| Simplified gene regulation | `vitalis.regulation.hill_activation` / `hill_repression`: Hill-regulated synthesis in ODE, SSA and cell models | Analytic ODE relaxation (6 cases); SSA copy number is Poisson; vectorised fluxes equal scalar fluxes |
| Signalling response | `vitalis.cellular.passive_transport`: a signal or toxin enters cells down its gradient; intracellular toxin induces the protective gene | Exact two-compartment equilibration and amount conservation |
| Environmental stress, population response | Stress-response reference model; toxin pulse as a timed intervention; toxicity and starvation compete as death causes | `test_gene_regulation_protects_population_from_toxin`, competing-hazard statistics |
| Sensitivity analysis (experimental layer) | Replicate sensitivity with common random numbers and standard errors; stochastic default step of 5% | Birth–death mean: d ln⟨n⟩/d ln k = 1 and d ln⟨n⟩/d ln γ = −1, both within the reported error |
| Evidence and provenance (spec §11) | `ModelDefinition.cite_evidence`; Evidence tab and dialog in Construct; new validation rules | 5 unit tests and 1 UI test |

Also delivered:
- Per-cause death series.
- A snapshot stride (`snapshot_every`).
- Vectorised non-mass-action fluxes in cells.
- A fix for snapshots of extinct populations (§3.6).

## 2. Files added or changed

**Mechanisms**
- `domain/mechanisms/library/regulation.py` (new): `HillActivation` and `HillRepression`.
  The product's stoichiometry is the burst size, and dimensions are checked: basal and
  vmax in product units per time, K in regulator units.
- `domain/mechanisms/library/cellular.py`: new `PassiveTransport` (Fick's law per unit cell
  volume, `rate` is bridgeable).
- `domain/mechanisms/base.py`: new `Mechanism.flux_batch(X)`, with vectorised overrides
  for Michaelis–Menten and Hill. The agent engine uses it instead of a Python loop over
  cells. The vectorised version performs the same IEEE operations, so its values are
  identical (tested).

**Engine and results**
- `simulation/agents/engine.py`:
  - With more than one death mechanism, outputs include `Cells.deaths (<cause>)`. The
    counts are stored in checkpoints.
  - Snapshots follow `snapshot_every`.
  - Snapshot times are recorded explicitly.
- `simulation/solvers/base.py`: `SolverConfiguration.snapshot_every` (omitted when unset).
- `simulation/results.py`: `AgentData.snapshot_times` and `nearest_snapshot_time`;
  `cells_at` returns no rows for an extinct population.
- `data/results_store.py`: stores snapshot times. Results saved by Sprint 3 still load.

**Discovery**
- `discovery/sensitivity.py`:
  - `seeds=` for replicates; `normalized_se` on entries.
  - `seeds` and `notes` on the report.
  - The step defaults by representation.
  - `sensitivity_for_experiment` uses every replicate seed of a stochastic experiment and
    accepts a parameter subset.
- CLI: `vitalis sensitivity … -p <parameter>` (repeatable) and `-r <replicates>`;
  `--step` defaults by representation; ± SE is printed. Sensitivity is taken around the
  experiment's *control* condition, so the stress experiment's toxin parameters show zero
  sensitivity there: the control has no toxin.

**Evidence**
- `domain/model.py`: `cite_evidence(target, record, status)` for entities, bindings and
  bridges, and `evidence_citations(id)`.
- `domain/evidence.py`: `EVIDENCE_BACKED_STATUSES`.
- Validation:
  - `evidence.missing` now also covers bridges.
  - New warning `evidence.status_without_evidence` for any component marked supported,
    partially supported or contradicted without a cited record.

**Models and demo**
- `biology/cellular/examples.py`: `build_stress_response_population()` and a
  `hill_synthesis()` helper.
- `vitalis demo`: a fourth experiment, "Toxin stress response", with conditions control,
  toxin at 6 h, toxin with induction off (basal expression kept), and toxin with the gene
  knocked out (basal and induced expression both zero).

**UI**
- Construct: Evidence tab and `EvidenceDialog`. You can cite a new or existing record and
  optionally set the new status.
- Discover:
  - The sensitivity table shows ± SE, and its notes give the method.
  - The Cells view snaps to stored snapshot times.

**Tests:** 21 new.
- `tests/scientific/test_regulation_transport.py`: 10 tests.
- Population benchmarks: 4 tests.
- Stochastic sensitivity: 1 test.
- `tests/unit/test_evidence_editing.py`: 5 tests.
- UI: 1 test.

## 3. Design decisions

### 3.1 Gene regulation as Hill-regulated synthesis

v = basal + vmax · xⁿ/(Kⁿ + xⁿ) for activation, or vmax · Kⁿ/(Kⁿ + xⁿ) for repression. The
contract records what this simplification assumes:
- promoter binding is fast relative to synthesis;
- transcription and translation are lumped into one step;
- the regulator is not consumed.

It also states its limitations: no delay, no mRNA intermediate, and a phenomenological
Hill coefficient. A model that needs those adds explicit mass-action steps.

In the count representation, v is the propensity of a synthesis event. A constant
regulator then gives an exact Poisson copy number, which the SSA benchmark checks.

### 3.2 Passive transport

J = rate · (S_out − S_in) per unit cell volume. The medium loses Σ J·V_cell / V_medium.
With n identical cells, the gradient decays as exp(−rate·(1 + nV/V_medium)·t). The test
checks that exactly, and checks that total amount is conserved to 1e-9.

Charged species (membrane potential) and carriers (saturation, which uptake already
covers) are out of scope.

### 3.3 Stress-response reference model

Built on the resource-limited population:

```
medium Toxin ─passive transport→ Toxin_in ─(Hill activation)→ Detox protein
Toxin_in + Detox + ATP → Detox            (detoxification spends energy)
Toxin_in ─bridge (Hill)→ "toxicity" death hazard   (competes with)
ATP      ─bridge (Hill repression)→ "starvation" death hazard
```

Demo results (36 h, toxin 2 mM added at 6 h, seed 13):

| Condition | Peak cells | Toxicity deaths | Starvation deaths |
|---|---|---|---|
| control | 632 | 0 | 644 |
| toxin at 6 h | 362 | 220 | 264 |
| toxin, induction off (basal kept) | 122 | 273 | 1 |
| toxin, gene knocked out | 122 | 264 | 2 |

The run shows three things the model was not tuned to produce:
- Resistance competes with growth for energy: ATP drops from about 3.6 to 1.6 mM after
  induction.
- Once glucose runs out, ATP-dependent detoxification fails and the toxin kills again.
- Cells clear toxin from the shared medium, so they protect each other.

Parameters remain illustrative, and the bridges are marked `artificial`.

### 3.4 Sensitivity for stochastic models

A single seed with tiny steps gives misleading numbers for discrete-event models. A 0.1%
change in a rate can reorder two events, and the finite difference then measures that
reordering rather than the derivative. The estimator now works as follows:
- It runs R replicates. Each replicate uses the same seed for its baseline, +h and −h runs
  (common random numbers), so shared noise cancels.
- It forms a derivative for each replicate and averages them. The normalized coefficient
  S = p·mean(d)/mean(Y) is a ratio of two noisy, correlated replicate means, so its
  standard error is the delta-method estimate from the paired per-seed values,
  z_r = (p/mean(Y))·(d_r − (S/p)·Y_r), SE = sd(z)/√R (see §3.8).
- For counts and cell populations it uses h = 5% by default, which costs O(h²) bias.

The deterministic default stays at 0.1%. The method is recorded in the report's notes and
shown in the UI.

### 3.5 Evidence

Status describes the support for a component, not absolute truth (spec §11).
`cite_evidence` adds the record to the graph if it is new, attaches it to the target, and
optionally sets a new status. Statuses that assert support or contradiction without any
evidence raise a warning, not an error, so a model can still be saved mid-edit.

Edits become part of the next saved model version. They appear in its diff (sections
`evidence` and `bridge` or `binding`) and are recorded by the project audit log's
`model.saved` entry.

### 3.6 Bug fixed: snapshots of extinct populations

An observation with no living cells contributes no snapshot rows. `cells_at(t)` used to
pick the nearest time that *had* rows, so after extinction the Cells view showed the last
surviving cells. Snapshot times are now recorded explicitly (`AgentData.snapshot_times`,
covered by the data hash and stored with the result), and an extinct population shows no
cells. Results saved by Sprint 3 lack the field; they load and fall back to the old
behaviour.

### 3.7 Compatibility

- New fields are omitted when unset: `snapshot_every`, `deaths_by_cause` in checkpoints
  (read with a default), and the per-cause outputs, which only appear with two or more
  death mechanisms.
- Models and molecular runs from earlier sprints keep their hashes.
- New agent-based runs include snapshot times in their data hash, so they differ from
  Sprint 3 hashes. Reproducing a Sprint 3 cell run reports that difference.

### 3.8 Post-review corrections

An external review found two problems, both fixed:

1. **The "knockout" was not a knockout.** Hill synthesis is v = basal + vmax·f(x), and the
   demo set only vmax to 0, so basal expression remained. The demo now has two
   conditions:
   - *Induction off:* vmax = 0, basal kept.
   - *Gene knocked out:* basal = 0 and vmax = 0.

   The benchmark checks that the knockout makes no Detox at all. It also checks that
   induction off settles at the basal steady state, basal/turnover = 0.033 mM.

   The results are almost the same: peak 122 cells in both conditions, and 273 versus
   264 toxicity deaths, which is within seed noise. In this model basal expression is
   negligible next to the toxin load, and the protection comes from induction.

2. **The sensitivity standard error ignored baseline noise.** It used sd(d)/√R·|p/mean(Y)|,
   treating the mean baseline as exact. Depending on the covariance between d and Y,
   that can understate or overstate the uncertainty. It is replaced by the paired
   delta-method estimate in `ratio_sensitivity()`. `tests/scientific/test_sensitivity_uncertainty.py`
   checks it against the observed spread across repeated independent batches:
   - **Synthetic data, 4000 batches of 20, baseline CV 30%:** the reported SE matches
     within 10%. With an independent derivative, the old formula understated the spread
     by more than half; with a derivative that tracks the baseline, it overstated it by
     more than 2×.
   - **Birth–death SSA, `final:mRNA`, 30 independent batches of 8 seeds:** the reported
     SE is 0.49 against an observed spread of 0.56, and the mean estimate is 1.09 against
     the exact value 1. In this model derivative noise dominates, so the old formula gave
     almost the same value (0.48).

## 4. Acceptance

- `pytest` passes 197 tests (offscreen, including UI). `ruff check`,
  `ruff format --check` and `mypy --strict src` are clean.
- `vitalis demo` runs all four experiments, including the stress-response experiment, and
  reproduces a stochastic run and an agent-based run bit for bit.

## 5. Sprint 5 backlog (proposed)

Order follows the review: harden correctness before adding breadth. Spatial biology comes
after these, once the engine can handle larger populations.

0. **Validation hardening:** more reference benchmarks for gene regulation and transport,
   plus extreme-parameter and numerical-stability tests.
1. **SBML import/export** (Phase 7 exit criterion): the Level 3 core subset (compartments,
   species, parameters, reactions). Kinetic laws are recognised as mass action,
   Michaelis–Menten or Hill; anything else gets an explicit "unsupported law" report.
2. **Agent engine scaling:** operator splitting with a declared coupling step and a
   convergence test, so cells integrate independently between medium updates.
3. **Sweep UI and result caching:** two-parameter heat maps in Discover.
4. **Hybrid fidelity:** switch between agent-based and ODE population representations,
   with the switch and its approximation error recorded.
5. **Packaging:** a signed desktop bundle.

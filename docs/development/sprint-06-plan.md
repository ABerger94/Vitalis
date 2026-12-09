# Sprint 6: SBML import and export

**Branch:** `claude/vitalis-tech-spec-9v0fnm`  
**Status:** Complete  
**Primary objective:** Exchange molecular models with the wider systems-biology toolchain
through SBML, with the same guarantee as the rest of VITALIS: a model is either imported
exactly or refused with reasons. It is never approximated without notice.

## Sprint principles

1. **Exact or refused.** An imported model must have the same ODE right-hand side as the
   SBML document. Anything we cannot represent is an error. Constructs that do not change
   the dynamics, such as constraints, produce a warning.
2. **No silent unit guessing.** Values are read in the model's own units and converted to
   SI once. Undeclared units follow the SBML defaults, and an `info` issue says so.
3. **Recognise mechanisms, don't embed math.** Rate laws are reduced to exact rational
   functions of the species and matched against VITALIS mechanism contracts. As a result,
   imported models keep evidence, sensitivity, diffing and stochastic execution.
4. **Validate against an external oracle.** The SBML Test Suite and independent
   hand-written ODEs are the oracles, not our own simulator.

## Deliverables

### Import (`vitalis.interop.sbml.import_sbml`)
- [x] SBML Levels 2 and 3 core via python-libsbml. libsbml is an optional dependency:
  `pip install -e ".[sbml]"`.
- [x] Function definitions and initial assignments are expanded by libsbml converters.
- [x] Exact rational-function algebra (`algebra.py`) reduces each kinetic law to
  numerator and denominator polynomials in the dynamic species.
- [x] Recognised laws:
  - mass action, irreversible or reversible (split into two bindings), including
    catalysts that appear in the law without being consumed;
  - Michaelis–Menten with an explicit enzyme (`kcat·E·S/(Km+S)`);
  - Michaelis–Menten with a lumped maximal rate (`Vmax·S/(Km+S)`), which uses the new
    `vitalis.kinetics.michaelis_menten_vmax` mechanism;
  - Hill-regulated synthesis, activation or repression, with an optional basal rate.
- [x] Boundary and constant species are folded into rate constants and reported.
  `hasOnlySubstanceUnits` species are scaled by the compartment volume.
- [x] The following are reported as errors: rules, events, delays, piecewise, `time`,
  fast reactions, `stoichiometryMath`, non-integer stoichiometry, multiple compartments,
  non-3-D compartments, packages, and unrecognised rate laws.
- [x] The result is checked with `validate_model` before it is returned.

### Export (`vitalis.interop.sbml.export_sbml`)
- [x] SBML Level 3 Version 2 core: one compartment (default 1 L), units of mol, L and s,
  a unit definition for every parameter, and one reaction per binding whose kinetic law
  is the mechanism's own rate law × compartment size.
- [x] Exports mass action, both Michaelis–Menten forms, and Hill activation and
  repression.
- [x] The following are refused with reasons: scale bridges, cellular mechanisms,
  count-based state, and non-concentration variables.
- [x] Every document passes libsbml `checkConsistency` before it is returned.

### CLI
- [x] `vitalis import-sbml FILE [PROJECT] [--name NAME]` prints issues and saves only
  on success.
- [x] `vitalis export-sbml PROJECT MODEL OUTPUT [--version N] [--volume L]`.

### Validation
- [x] `tests/integration/test_sbml.py` (22 tests):
  - Every recognised law, imported from hand-written SBML and compared with an
    independent SciPy ODE written directly from the SBML math (rtol 1e-6). The check
    detects a 1 % parameter change.
  - Volume scaling, boundary-species folding and `hasOnlySubstanceUnits`.
  - Unsupported constructs give errors and raise `SBMLImportError`.
  - Export → import round trips simulate identically (rtol 1e-7) at 1 L and at a
    cell-sized volume of 2.5 fL.
  - libsbml consistency, refused exports, and the CLI.
- [x] SBML Test Suite conformance: `scripts/sbml_test_suite.py fetch|score` and
  `tests/integration/test_sbml_conformance.py`. The pytest runs only when a local cache
  exists.

## SBML Test Suite result (semantic cases 1–1821, 1,823 directories)

| Outcome | Cases |
|---|---|
| pass (within the case's absolute/relative tolerances at every time point) | 228 |
| rejected with reasons | 1,571 |
| skipped (asks for non-species output or a non-zero start time) | 24 |
| **fail (imported but disagrees)** | **0** |

The main rejection reasons, often several per case, are rules (1,580), events (1,137),
species changed by rules (846), models without species (384), unrecognised rate laws
(357), packages (159), non-3-D compartments (149) and fast reactions (87). Each would
need a new kind of model element, such as algebraic or assignment rules or discrete
events, rather than more pattern matching. That is the scope boundary for this sprint.

## Licensing and data access

- The SBML Test Suite is LGPL 2.1 and is **not vendored**. The script downloads cases
  into `$VITALIS_SBML_SUITE` (default `~/.cache/vitalis/sbml-test-suite`).
- python-libsbml is LGPL and an **optional** extra. VITALIS imports it only when SBML is
  used.
- BioModels (ebi.ac.uk) could not be reached from the development environment, so
  curated BioModels files were not scored this sprint.

## Follow-up candidates

- Assignment and rate rules, and events mapped onto VITALIS interventions.
- Multiple compartments with transport mechanisms.
- A BioModels sweep once network access allows it.
- SBML import in the Construct workspace of the desktop application.

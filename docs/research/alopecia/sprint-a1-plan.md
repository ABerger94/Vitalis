# Sprint A1: Scientific governance foundation

**Status:** Implemented (see §5).  
**Branch:** `claude/vitalis-tech-spec-9v0fnm`.  
**Implements:** [specification](specification.md) §3 (review states, review records,
propagation, species context, evidence lifecycle) and the reference registry.  
**Why first:** no alopecia biology enters the code before the rules that label it.
Nothing in this sprint is hair-specific; the rules apply to every VITALIS model.

## 1. Deliverables

### 1.1 Review records (`domain/review.py`, new)

- `ReviewLevel`: `UNREVIEWED` < `TECHNICALLY_REVIEWED` < `BIOLOGICALLY_REVIEWED`.
  Ordered, so "minimum over components" is well defined.
- `Reviewer`:
  - name, credentials, affiliation;
  - `kind`: `human_expert`, `human_technical` or `ai_assisted`.
- `ReviewedComponent`: model id, component kind (binding, bridge, transition rule,
  intervention, parameter source) and component id, plus the component's **content
  hash** at review time.
- `ReviewRecord`:
  - id, reviewer, level, date;
  - scope: a list of `ReviewedComponent`, plus an optional `composition` flag that
    approves the components' combination in that model version;
  - findings and conditions;
  - `revokes`: an optional id of an earlier review.

  Records are immutable: a correction is a new record that revokes the old one.
- Validation:
  - `BIOLOGICALLY_REVIEWED` requires a `human_expert` reviewer with non-empty
    credentials;
  - an `ai_assisted` reviewer can record at most `TECHNICALLY_REVIEWED`.

  **Limit, stated plainly:** software cannot prove a reviewer is human. This rule stops
  accidental or automated promotion, not deliberate misrepresentation; the reviewer's
  identity and credentials are recorded so that misrepresentation is attributable. AI
  assistants working on this repository must never create `human_expert` records.

### 1.2 Component content hashes (`domain/model.py`)

`ModelDefinition.component_hash(kind, id)` is the canonical-JSON SHA-256 of the
component. For a binding, that covers:
- mechanism key and version, ports, parameters;
- parameter provenance (§1.5);
- species-transfer annotations;
- the full content of the evidence records it cites, so a change to a cited source also
  voids the review.

A review applies to a component exactly when the hashes match, so an edited component is
unreviewed again, and a new model version keeps reviews only for unchanged components.

### 1.3 Persistence

- Review records are JSON documents under `reviews/<id>.json`, written atomically and
  immutable, like experiment definitions.
- Project database **schema v4** adds `reviews(review_id, level, revoked_by)` and
  `review_scope(review_id, component_kind, component_id, content_hash)`, indexed by
  content hash. Both are an index; the documents are authoritative. Add an entry to
  [data ownership](../../architecture/data-ownership.md).
- `Project.add_review(record)` checks the record against the model version it names. Each
  scoped component must exist with that content hash, and the level's preconditions must
  hold (§1.6). Records that fail are refused, with reasons.
- `Project.review_status(model) → ReviewStatus`:
  - per-component level: the highest non-revoked level whose hash matches;
  - model level: the minimum over components;
  - whether the composition is approved;
  - the list of speculative components.

### 1.4 Propagation to runs

- `RunRecord.review` (omitted when unset, so existing records are unchanged): a snapshot
  of the model level, per-component levels and speculative components at recording time.
  It is written in `Project.record_outcome`, including for reused runs (snapshot at reuse
  time).
- **Speculative component:** a component citing evidence of type `speculative_hypothesis`
  or `artificial_life_rule`, or with status `experimental` or `artificial`.
- Reports show both the snapshot and the current status: the CLI `show`, the inspector and
  Discover's plot headers (*"Unreviewed: speculative components: X, Y"*).
- `vitalis review-influence PROJECT EXPERIMENT -o OBSERVABLE` reports the local
  sensitivity of each observable to each speculative component's parameters, using the
  existing replicate-aware sensitivity code.
- `Project.release_label(model)` returns *scientifically reviewed* only when every
  component is `BIOLOGICALLY_REVIEWED` and a review approves the composition. Otherwise it
  returns the actual level, with the reasons.

### 1.5 Evidence context and parameter provenance (`domain/evidence.py`, `domain/model.py`)

All new fields are additive and **omitted when unset**, so every existing model and its
content hash is unchanged (the golden project proves it).

- `EvidenceContext`:
  - species, anatomical site, disease context;
  - experimental system: in vivo, ex vivo organ culture, cell culture, organoid,
    clinical observational, clinical trial or computational;
  - cell or tissue type, measurement method;
  - sample size, biological replicates, time point;
  - effect direction, effect size with units, uncertainty.
- `EvidenceRecord`:
  - `context`;
  - `publication_kind`: primary, review or clinical study;
  - `verification`: DOI, PMID, PMCID, database (PubMed or Europe PMC), verified by and
    when.

  A published-research record without verification counts as **unverified** (§1.6).
- `ModelDefinition.reference_context`: species and anatomical site (here, human and
  scalp).
- `MechanismBinding` additions:
  - `parameter_sources`: for each parameter, evidence IDs **or** an explicit assumption
    text;
  - `evidence_assessments`: for each cited evidence ID, the claim it is cited for,
    whether it supports it (yes, partially, no) and notes. This is the per-use check that
    a bibliographically valid paper actually supports the mechanism.
  - `species_transfers`: for each cited evidence whose species or site differs from the
    model's reference context: the biological assumption, its uncertainty, and how the
    model reflects it.

### 1.6 Preconditions, checked by `Project.add_review`

| Level | Preconditions for each scoped component |
|---|---|
| `TECHNICALLY_REVIEWED` | The model compiles with no unit errors; every parameter has a source or an explicit assumption; every cited published-research record is bibliographically verified; every cited record has an assessment. |
| `BIOLOGICALLY_REVIEWED` | All of the above; every context mismatch has a species-transfer annotation; the reviewer is a `human_expert` with credentials. |

Exploratory runs need none of this: anything can run, and its level is shown.

### 1.7 Interfaces

- **CLI:**
  - `vitalis review status PROJECT MODEL`;
  - `vitalis review add PROJECT FILE.json`: reviews are authored as files, so a human
    reviewer can sign off on an exact document;
  - `vitalis review revoke PROJECT REVIEW --reason`;
  - `vitalis review-influence …`.
- **Inspector:** review level, review records and speculative flags for bindings, bridges
  and runs; evidence context and verification for evidence records.
- **Construct:** edit parameter sources, evidence assessments and species transfers
  (forms like the existing evidence editor).

### 1.8 Reference registry

- [references.md](references.md) holds the 11 starting references. R9 (Xing et al.
  2014) is verified; the rest are awaiting verification by the project owner.
- When verified, each becomes an `EvidenceRecord` with `verification` filled, in a small
  curated library project (`examples/alopecia_evidence/`), with no model yet.

## 2. Tests

1. **Hash stability:** existing models, experiments and the golden project keep their
   content hashes; the golden project reproduces bit for bit.
2. **Review pinning:** a review applies; editing the component (a parameter, a cited
   evidence record, a species transfer) voids it; a new model version keeps it for
   unchanged components only.
3. **Levels:** the minimum over components; revocation lowers the level; the highest
   valid review wins; approving components without composition does not earn the release
   label.
4. **Preconditions:**
   - every rule in §1.6 refuses with a reason;
   - an `ai_assisted` reviewer cannot record biological review;
   - a `human_expert` without credentials is refused.
5. **Propagation:** the run snapshot equals the status at recording time; it stays fixed
   after a later review, while reports show the current state; reused runs get their own
   snapshot.
6. **Speculative listing and influence:** a model with one speculative binding lists it;
   the influence report's sensitivities match a finite-difference check.
7. **Migration:** v3 → v4 opens existing projects (copy of the golden project); reviews
   survive reopening; a corrupt or tampered review document is detected.
8. **UI:** the inspector shows levels; the Discover header shows unreviewed and
   speculative components.

## 3. Out of scope

- Typed state and `UNIT_POPULATION` (Sprint A2).
- Hair-cycle biology (Sprint A3).
- Automated literature ingestion.
- A web of trust or cryptographic signatures for reviewers. These can be added later
  if reviews are exchanged between projects.

## 4. Acceptance

- Every rule in specification §3 that software can enforce is enforced and tested.
- The rule it cannot enforce (that a reviewer is human) is documented.
- Existing behaviour and hashes are unchanged.
- Full test suite, lint and strict type checks pass.

## 5. Implementation notes

- Domain: `domain/review.py`, `domain/component_provenance.py`, evidence context and
  verification in `domain/evidence.py`, component hashes in `domain/model.py`.
- Rules: `application/reviews.py` (preconditions, status, speculative parameters,
  templates); storage in `Project.add_review`, `revoke_review`, `load_review`,
  `review_status` (schema v4: `reviews`, `review_scope`).
- Interfaces: `vitalis review status|template|add|revoke`, `vitalis review-influence`,
  review lines in `vitalis show`; inspector rows for bindings, bridges, evidence and
  runs; the Discover review banner; Construct "Provenance…" and "Context and
  verification…" editors (structured JSON, validated on OK).
- Tests: `tests/integration/test_reviews.py` (items 1–7 of §2) and the review test in
  `tests/ui/test_desktop_shell.py` (item 8).
- Not enforceable in software, and documented here and in the specification: that the
  person named as a `human_expert` is a human with the stated credentials. The software
  refuses biological review from `ai_assisted` and credential-less reviewers; AI
  assistants working on this repository never create `human_expert` records.
- Not yet done: the curated `examples/alopecia_evidence/` library (§1.8). It waits on the
  project owner verifying R1–R8, R10 and R11.

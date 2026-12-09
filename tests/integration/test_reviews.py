"""Sprint A1: scientific review records, provenance, propagation to runs, schema v4."""

from __future__ import annotations

import shutil
import sqlite3
from datetime import UTC, datetime
from pathlib import Path

import pytest

from vitalis.app.main import main
from vitalis.application.experiments import ExperimentDefinition
from vitalis.application.projects import Project, ProjectError, ReviewRefusedError
from vitalis.application.reviews import (
    component_problems,
    review_template,
    speculative_parameters,
    status_of,
)
from vitalis.biology.molecular.examples import build_enzyme_kinetics_model
from vitalis.data.database import SCHEMA_VERSION
from vitalis.discovery.sensitivity import sensitivity_for_experiment
from vitalis.discovery.sweeps import make_sweep
from vitalis.domain.component_provenance import (
    EvidenceAssessment,
    ParameterSource,
    ReferenceContext,
    SpeciesTransfer,
)
from vitalis.domain.evidence import (
    BibliographicVerification,
    EvidenceContext,
    EvidenceRecord,
    EvidenceStatus,
    EvidenceType,
)
from vitalis.domain.model import ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.review import (
    ComponentKind,
    ReviewedComponent,
    Reviewer,
    ReviewerKind,
    ReviewLevel,
    ReviewRecord,
    RunReview,
)
from vitalis.domain.units import Q
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

GOLDEN = Path(__file__).resolve().parents[1] / "data" / "golden_project"

EXPERT = Reviewer(
    name="Test Expert",
    kind=ReviewerKind.HUMAN_EXPERT,
    credentials="MD PhD, dermatology (fixture)",
    affiliation="Test fixture",
)
TECHNICAL = Reviewer(name="Test Engineer", kind=ReviewerKind.HUMAN_TECHNICAL)
AI = Reviewer(name="assistant", kind=ReviewerKind.AI_ASSISTED, credentials="none")


def reviewable_model() -> ModelDefinition:
    """The enzyme model with complete provenance: every parameter sourced, every cited
    record assessed and in context, and a human-scalp reference context."""
    model = build_enzyme_kinetics_model()
    model.reference_context = ReferenceContext(species="human", anatomical_site="scalp")
    (scheme,) = model.graph.evidence
    model.graph.replace_evidence(
        scheme.model_copy(
            update={"context": EvidenceContext(species="human", anatomical_site="scalp")}
        )
    )
    for b in model.bindings.values():
        b.parameter_sources = {k: ParameterSource(assumption="illustrative") for k in b.parameters}
        b.evidence_assessments = {
            scheme.id: EvidenceAssessment(claim="reaction scheme", supports="yes")
        }
    return model


def _scope(model: ModelDefinition, refs: list[str] | None = None) -> tuple[ReviewedComponent, ...]:
    return tuple(
        ReviewedComponent(kind=k, component_id=c, content_hash=model.component_hash(k, c))
        for k, c, ref in model.components()
        if refs is None or ref in refs
    )


def _review(model: ModelDefinition, level: ReviewLevel, refs: list[str] | None = None, **kw):  # type: ignore[no-untyped-def]
    return ReviewRecord(
        model_id=model.id,
        model_version=model.version,
        reviewer=kw.pop(
            "reviewer", EXPERT if level is ReviewLevel.BIOLOGICALLY_REVIEWED else TECHNICAL
        ),
        level=level,
        scope=_scope(model, refs),
        model_hash=model.content_hash(),
        **kw,
    )


def _experiment(model: ModelDefinition) -> ExperimentDefinition:
    return ExperimentDefinition.for_model(
        model,
        name="base",
        representation=Representation.CONCENTRATION,
        solver=SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=0.5),
        base_seed=3,
    )


# 1. hash stability ----------
def test_unset_provenance_keeps_content_hashes() -> None:
    plain = build_enzyme_kinetics_model()
    doc = plain.to_document()
    assert "reference_context" not in doc
    for b in doc["bindings"]:
        for f in ("parameter_sources", "evidence_assessments", "species_transfers"):
            assert f not in b
    for e in doc["graph"]["evidence"] if "graph" in doc else []:
        assert "context" not in e and "verification" not in e
    again = ModelDefinition.from_document(doc)
    assert again.content_hash() == plain.content_hash()
    reviewed = reviewable_model()
    assert ModelDefinition.from_document(reviewed.to_document()).content_hash() == (
        reviewed.content_hash()
    )


def test_golden_project_hashes_survive_a1(tmp_path: Path) -> None:
    root = tmp_path / "golden"
    shutil.copytree(GOLDEN, root)  # never open the original in place
    with Project.open(root) as project:
        for row in project.db.query("SELECT id, version, content_hash FROM models"):
            model = project.load_model(row["id"], row["version"])
            assert model.content_hash() == row["content_hash"]
            status = project.review_status(model)
            assert status.level is ReviewLevel.UNREVIEWED
            assert status.release_label == "unreviewed"


# 2. pinning ----------
def test_review_pins_component_and_its_evidence() -> None:
    model = reviewable_model()
    record = _review(model, ReviewLevel.TECHNICALLY_REVIEWED)
    assert status_of(model, [record]).level is ReviewLevel.TECHNICALLY_REVIEWED

    # editing a parameter voids the review of that component only
    edited = model.copy()
    edited.find_binding("catalysis").parameters["k"] = Q(20.0, "1/s")
    levels = {c.ref: c.level for c in status_of(edited, [record]).components}
    assert levels["catalysis"] is ReviewLevel.UNREVIEWED
    assert levels["binding"] is ReviewLevel.TECHNICALLY_REVIEWED
    assert status_of(edited, [record]).level is ReviewLevel.UNREVIEWED

    # editing the evidence a component cites voids the review of every citing component
    ev = model.copy()
    (scheme,) = ev.graph.evidence
    ev.graph.replace_evidence(scheme.model_copy(update={"limitations": ["changed"]}))
    assert {c.level for c in status_of(ev, [record]).components} == {ReviewLevel.UNREVIEWED}

    # an unchanged component keeps its review in the next model version
    nxt = model.next_version()
    assert status_of(nxt, [record]).level is ReviewLevel.TECHNICALLY_REVIEWED


# 3. levels, revocation, composition ----------
def test_levels_min_over_components_max_over_reviews(tmp_path: Path) -> None:
    model = reviewable_model()
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(model)
        project.add_review(_review(model, ReviewLevel.TECHNICALLY_REVIEWED))
        bio = _review(model, ReviewLevel.BIOLOGICALLY_REVIEWED, ["catalysis"])
        project.add_review(bio)
        status = project.review_status(model)
        levels = {c.ref: c.level for c in status.components}
        assert levels["catalysis"] is ReviewLevel.BIOLOGICALLY_REVIEWED
        assert levels["binding"] is ReviewLevel.TECHNICALLY_REVIEWED
        assert status.level is ReviewLevel.TECHNICALLY_REVIEWED
        assert not status.composition_approved
        assert any("binding" in r for r in status.reasons_not_reviewed())

        # composition needs every component in the same biological record
        with pytest.raises(ReviewRefusedError, match="every component"):
            project.add_review(
                _review(model, ReviewLevel.BIOLOGICALLY_REVIEWED, ["binding"], composition=True)
            )
        full = _review(model, ReviewLevel.BIOLOGICALLY_REVIEWED, composition=True)
        project.add_review(full)
        status = project.review_status(model)
        assert status.level is ReviewLevel.BIOLOGICALLY_REVIEWED
        assert status.release_label == "scientifically reviewed"
        assert status.reasons_not_reviewed() == []

        # revocation removes a review; the record stays, and cannot be revoked twice
        project.revoke_review(full.id, "error found in the scheme", EXPERT)
        status = project.review_status(model)
        assert status.release_label != "scientifically reviewed"
        assert {c.ref: c.level for c in status.components}["catalysis"] is (
            ReviewLevel.BIOLOGICALLY_REVIEWED
        )
        assert len(project.list_reviews()) == 4
        with pytest.raises(ReviewRefusedError, match="already revoked"):
            project.revoke_review(full.id, "again", EXPERT)


def test_speculative_components_block_the_release_label(tmp_path: Path) -> None:
    model = reviewable_model()
    model.find_binding("catalysis").evidence_status = EvidenceStatus.EXPERIMENTAL
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(model)
        project.add_review(_review(model, ReviewLevel.BIOLOGICALLY_REVIEWED, composition=True))
        status = project.review_status(model)
        assert status.level is ReviewLevel.BIOLOGICALLY_REVIEWED
        assert status.speculative == ("binding 'catalysis'",)
        assert not status.composition_approved
        assert status.release_label == "biologically reviewed"
        assert any("speculative" in r for r in status.reasons_not_reviewed())


# 4. preconditions ----------
def test_only_credentialed_human_experts_record_biological_review() -> None:
    model = reviewable_model()
    for reviewer in (AI, TECHNICAL, EXPERT.model_copy(update={"credentials": " "})):
        with pytest.raises(ValueError, match="biological review requires"):
            _review(model, ReviewLevel.BIOLOGICALLY_REVIEWED, reviewer=reviewer)
    # AI assistance can be recorded for technical checks
    assert _review(model, ReviewLevel.TECHNICALLY_REVIEWED, reviewer=AI).level is (
        ReviewLevel.TECHNICALLY_REVIEWED
    )
    with pytest.raises(ValueError):
        _review(model, ReviewLevel.UNREVIEWED)
    with pytest.raises(ValueError):
        ReviewRecord(
            model_id=model.id, model_version=1, reviewer=TECHNICAL,
            level=ReviewLevel.TECHNICALLY_REVIEWED,
        )  # fmt: skip


def test_technical_preconditions() -> None:
    model = build_enzyme_kinetics_model()  # no provenance at all
    b = model.find_binding("catalysis")
    problems = component_problems(
        model, ComponentKind.BINDING, b.id, ReviewLevel.TECHNICALLY_REVIEWED
    )
    assert any("parameter 'k' has no source" in p for p in problems)
    assert any("no assessment" in p for p in problems)

    paper = EvidenceRecord(
        evidence_type=EvidenceType.PUBLISHED_RESEARCH, title="A paper", source_identifier="x"
    )
    model.cite_evidence(b.id, paper, EvidenceStatus.PARTIALLY_SUPPORTED)
    problems = component_problems(
        model, ComponentKind.BINDING, b.id, ReviewLevel.TECHNICALLY_REVIEWED
    )
    assert any("not verified" in p for p in problems)
    verified = paper.model_copy(
        update={
            "verification": BibliographicVerification(
                database="pubmed", verified_by="tester", verified_at=datetime.now(UTC), pmid="1"
            )
        }
    )
    model.graph.replace_evidence(verified)
    problems = component_problems(
        model, ComponentKind.BINDING, b.id, ReviewLevel.TECHNICALLY_REVIEWED
    )
    assert not any("not verified" in p for p in problems)
    with pytest.raises(ValueError, match="DOI, PMID or PMCID"):
        BibliographicVerification(database="pubmed", verified_by="x", verified_at=datetime.now(UTC))
    with pytest.raises(ValueError, match="exactly one"):
        ParameterSource()


def test_biological_preconditions_context_and_species_transfer() -> None:
    model = reviewable_model()
    b = model.find_binding("catalysis")
    bio = ReviewLevel.BIOLOGICALLY_REVIEWED
    assert component_problems(model, ComponentKind.BINDING, b.id, bio) == []
    mouse = EvidenceRecord(
        evidence_type=EvidenceType.EXPERIMENTAL_OBSERVATION,
        title="Mouse dorsal skin",
        context=EvidenceContext(species="mouse", anatomical_site="dorsal skin"),
    )
    model.cite_evidence(b.id, mouse, EvidenceStatus.PARTIALLY_SUPPORTED)
    b.evidence_assessments[mouse.id] = EvidenceAssessment(claim="rate", supports="partially")
    problems = component_problems(model, ComponentKind.BINDING, b.id, bio)
    assert any("species-transfer" in p for p in problems)
    # the technical level does not ask for species transfer
    assert (
        component_problems(model, ComponentKind.BINDING, b.id, ReviewLevel.TECHNICALLY_REVIEWED)
        == []
    )
    b.species_transfers[mouse.id] = SpeciesTransfer(
        assumption="conserved pathway", uncertainty="rate may differ", model_treatment="3x range"
    )
    assert component_problems(model, ComponentKind.BINDING, b.id, bio) == []
    model.reference_context = None
    assert any(
        "reference context" in p
        for p in component_problems(model, ComponentKind.BINDING, b.id, bio)
    )


def test_project_refuses_stale_or_mismatched_reviews(tmp_path: Path) -> None:
    model = reviewable_model()
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(model)
        stale = model.copy()
        stale.find_binding("catalysis").parameters["k"] = Q(1.0, "1/s")
        with pytest.raises(ReviewRefusedError, match="has changed"):
            project.add_review(_review(stale, ReviewLevel.TECHNICALLY_REVIEWED, ["catalysis"]))
        record = _review(model, ReviewLevel.TECHNICALLY_REVIEWED)
        project.add_review(record)
        with pytest.raises(Exception, match="already exists"):
            project.add_review(record)


# 5. propagation to runs ----------
def test_runs_snapshot_review_state_at_recording_time(tmp_path: Path) -> None:
    model = reviewable_model()
    base = _experiment(model)
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(model)
        project.save_experiment(base)
        (first,) = project.run_experiment(base.id)
        assert first.record.review == RunReview(
            level=ReviewLevel.UNREVIEWED,
            release_label="unreviewed",
            components={ref: ReviewLevel.UNREVIEWED for _, _, ref in model.components()},
        )
        project.add_review(_review(model, ReviewLevel.TECHNICALLY_REVIEWED))
        # the recorded run keeps its snapshot; the current status reflects the review
        assert project.get_run(first.record.id).review.level is ReviewLevel.UNREVIEWED  # type: ignore[union-attr]
        assert project.review_status(model).level is ReviewLevel.TECHNICALLY_REVIEWED
        again = base.branch("again")
        project.save_experiment(again)
        (second,) = project.run_experiment(again.id)
        assert second.record.reused_from == first.record.id  # reused ...
        assert second.record.review is not None  # ... but snapshotted now
        assert second.record.review.level is ReviewLevel.TECHNICALLY_REVIEWED
        assert second.record.result_hash == first.record.result_hash


# 6. speculative influence ----------
def test_speculative_influence_matches_finite_differences(tmp_path: Path) -> None:
    model = reviewable_model()
    model.find_binding("catalysis").evidence_status = EvidenceStatus.EXPERIMENTAL
    assert speculative_parameters(model) == ["catalysis.k"]
    base = _experiment(model)
    root = tmp_path / "p"
    h = 1e-3
    with Project.create(root, "p") as project:
        project.save_model(model)
        project.save_experiment(base)
        sweep = make_sweep(
            base, "fd", {"catalysis.k": [Q(10 * (1 - h), "1/s"), Q(10 * (1 + h), "1/s")]}
        )
        project.save_experiment(sweep)
        outs = project.run_experiment(sweep.id)
    k_of = {t.name: t.parameter_overrides["catalysis.k"].value for t in sweep.treatments}
    y = {
        k_of[o.record.condition]: float(o.result.series("ES")[-1])
        for o in outs
        if o.record.condition in k_of
    }
    (lo, y_lo), (hi, y_hi) = sorted(y.items())
    y0 = (y_lo + y_hi) / 2
    fd = (y_hi - y_lo) / y0 / ((hi - lo) / 10)
    report = sensitivity_for_experiment(
        str(root), str(base.id), ["final:ES"], parameters=speculative_parameters(model)
    )
    (entry,) = report.ranked("final:ES")
    assert entry.parameter == "catalysis.k"
    assert entry.normalized == pytest.approx(fd, rel=1e-2, abs=1e-6)


# 7. migration and tamper detection ----------
def test_v3_projects_migrate_to_v4(tmp_path: Path) -> None:
    root = tmp_path / "golden"
    shutil.copytree(GOLDEN, root)
    with Project.open(root) as project:
        assert project.list_reviews() == []
        for record in project.list_runs(project.list_experiments()[0]["id"]):
            assert record.review is None  # recorded before review tracking: not invented
    with sqlite3.connect(root / "project.db") as conn:
        assert conn.execute("PRAGMA user_version").fetchone()[0] == SCHEMA_VERSION == 4
        tables = {r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    conn.close()
    assert {"reviews", "review_scope"} <= tables


def test_tampered_review_documents_are_detected(tmp_path: Path) -> None:
    model = reviewable_model()
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(model)
        record = _review(model, ReviewLevel.TECHNICALLY_REVIEWED)
        path = project.add_review(record)
        assert (
            project.root / "reviews" / f"{record.id}.json" == path
            or path.name == f"{record.id}.json"
        )
        doc = project.root / "reviews" / f"{record.id}.json"
        doc.write_text(doc.read_text().replace("technically_reviewed", "biologically_reviewed"))
        with pytest.raises(ProjectError, match="does not match"):
            project.load_review(record.id)


# CLI ----------
def test_cli_review_status_template_add_revoke(tmp_path: Path, capsys) -> None:  # type: ignore[no-untyped-def]
    import json

    model = reviewable_model()
    root = tmp_path / "p"
    with Project.create(root, "p") as project:
        project.save_model(model)
    assert main(["review", "status", str(root), str(model.id)]) == 0
    assert "unreviewed" in capsys.readouterr().out
    out = tmp_path / "review.json"
    assert (
        main(
            [
                "review",
                "template",
                str(root),
                str(model.id),
                str(out),
                "--level",
                "technically_reviewed",
            ]
        )
        == 0
    )
    doc = json.loads(out.read_text())
    assert len(doc["scope"]) == 3
    doc["reviewer"] = {"name": "Engineer", "kind": "human_technical"}
    out.write_text(json.dumps(doc))
    assert main(["review", "add", str(root), str(out)]) == 0
    assert "recorded review" in capsys.readouterr().out
    assert main(["review", "status", str(root), str(model.id)]) == 0
    assert "technically reviewed" in capsys.readouterr().out.replace("_", " ")
    # an AI-assisted biological review is refused at validation time
    doc["level"] = "biologically_reviewed"
    doc["reviewer"] = {"name": "assistant", "kind": "ai_assisted", "credentials": "none"}
    out.write_text(json.dumps(doc))
    assert main(["review", "add", str(root), str(out)]) == 2
    assert review_template(model, ReviewLevel.TECHNICALLY_REVIEWED, ["catalysis"])["scope"]

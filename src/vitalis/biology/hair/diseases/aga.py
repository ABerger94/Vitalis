"""Androgenetic alopecia (milestone A4): androgen signalling and miniaturization.

Mechanism graph (one chain per follicle, evaluated each time it re-enters anagen)::

    testosterone (shared, systemic)        5-alpha-reductase (outer root sheath, per follicle)
                 \\                          /
                  androgen_conversion -> DHT (dermal papilla)
                                          |   androgen receptor (dermal papilla, per follicle)
                                          |  /
                  receptor_activation -> activated AR
                                          |
     Wnt drive, inhibitory tone (BMP, PGD2) -> papilla_response -> growth signal
                                          |       (DKK1 lowers Wnt; TGF-beta1 adds inhibition)
                  miniaturization -> diameter, shaft diameter, anagen-duration modifier
                                          |
                  anagen_mean / anagen_sd bridges -> the follicle's next anagen duration

Exposure and sensitivity are separate: testosterone is shared by every follicle, while
5-alpha-reductase activity and receptor abundance are per-follicle values with a spread
(regional susceptibility is a profile of those, not a global constant). Nothing is
scripted per cycle: a follicle shrinks at a re-entry only if its own growth signal is
below the setpoint, and shorter anagen brings the next re-entry sooner.

What is sourced and what is assumed (details in docs/research/alopecia/models/aga.md):
the *directions* of effect come from the cited studies (abstracts read; bibliographic
identity verified); every functional form and parameter value is an ASSUMPTION. No
claim review has been done, so every binding is ``unvalidated``.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from datetime import UTC, datetime
from typing import Any

import numpy as np

from vitalis.biology.hair.cycle import build_hair_cycle
from vitalis.biology.hair.ontology import add_anatomy, add_structural_state
from vitalis.discovery.sensitivity import SensitivityReport
from vitalis.domain.component_provenance import ParameterSource, SpeciesTransfer
from vitalis.domain.entities import BiologicalEntity, EntityType, StateVariableSpec
from vitalis.domain.evidence import (
    BibliographicVerification,
    EvidenceContext,
    EvidenceRecord,
    EvidenceStatus,
    EvidenceType,
    ExperimentalSystem,
    PublicationKind,
)
from vitalis.domain.identifiers import stable_id
from vitalis.domain.mechanisms.library.transition_rule import (
    AndrogenConversion,
    PapillaResponse,
    ReceptorActivation,
)
from vitalis.domain.model import (
    InitialDistribution,
    MechanismBinding,
    ModelDefinition,
    PortBinding,
    StateTransition,
)
from vitalis.domain.units import Q
from vitalis.simulation.results import SimulationResult

SYSTEMIC = "Systemic circulation"
REENTRY = StateTransition(source="latency", target="anagen")
_VERIFIED = datetime(2026, 12, 9, tzinfo=UTC)


# -- evidence ------------------------------------------------------------------------------------
def _record(
    key: str,
    title: str,
    authors: list[str],
    year: int,
    doi: str,
    pmid: str,
    claim: str,
    context: EvidenceContext,
    limitations: list[str],
    pmcid: str | None = None,
) -> EvidenceRecord:
    return EvidenceRecord(
        id=stable_id(f"evidence:{key}"),
        evidence_type=EvidenceType.PUBLISHED_RESEARCH,
        title=title,
        authors=authors,
        publication_year=year,
        source_identifier=f"doi:{doi}",
        source_url=f"https://doi.org/{doi}",
        supported_claims=[claim],
        limitations=["Abstract read only; full text not assessed", *limitations],
        imported_at=_VERIFIED,
        context=context,
        publication_kind=PublicationKind.PRIMARY,
        verification=BibliographicVerification(
            database="europe_pmc",
            verified_by="AI assistant (bibliographic identity only)",
            verified_at=_VERIFIED,
            doi=doi,
            pmid=pmid,
            pmcid=pmcid,
        ),
    )


def _cells(
    cell: str, method: str, direction: Any = None, size: str | None = None
) -> EvidenceContext:
    return EvidenceContext(
        species="Homo sapiens",
        anatomical_site="scalp",
        disease_context="androgenetic alopecia",
        experimental_system=ExperimentalSystem.CELL_CULTURE,
        cell_or_tissue_type=cell,
        measurement_method=method,
        effect_direction=direction,
        effect_size=size,
    )


def evidence() -> dict[str, EvidenceRecord]:
    """The A4 evidence records (registry R4, R10, R15-R19)."""
    return {
        "hibberts1998": _record(
            "hibberts1998",
            "Balding hair follicle dermal papilla cells contain higher levels of androgen "
            "receptors than those from non-balding scalp",
            ["N. A. Hibberts", "A. E. Howell", "V. A. Randall"],
            1998,
            "10.1677/joe.0.1560059",
            "9496234",
            "Cultured dermal papilla cells from balding scalp have more androgen receptors "
            "(Bmax 0.06 +/- 0.01 vs 0.04 +/- 0.001 fmol/1e4 cells, mean +/- SEM) than "
            "those from non-balding scalp; androgens act via the dermal papilla",
            _cells(
                "dermal papilla cells (primary culture)",
                "[3H]mibolerone saturation binding",
                "increase",
                "about 1.5-fold (0.06 vs 0.04 fmol/1e4 cells)",
            ),
            ["Cultured cells, not follicles in vivo; sample size not in the abstract"],
        ),
        "sawaya1997": _record(
            "sawaya1997",
            "Different levels of 5alpha-reductase type I and II, aromatase, and androgen "
            "receptor in hair follicles of women and men with androgenetic alopecia",
            ["M. E. Sawaya", "V. H. Price"],
            1997,
            "10.1111/1523-1747.ep12335779",
            "9284093",
            "Frontal follicles have more androgen receptor and 5-alpha-reductase than "
            "occipital ones in women and men with AGA; female frontal follicles have about "
            "40 % less receptor and 3-3.5 times less 5-alpha-reductase than male frontal "
            "ones; the enzymes are mainly in the outer root sheath",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp (frontal and occipital)",
                disease_context="androgenetic alopecia",
                experimental_system=ExperimentalSystem.EX_VIVO_ORGAN_CULTURE,
                cell_or_tissue_type="hair follicles from scalp biopsies",
                measurement_method="receptor and enzyme assays in plucked/biopsied follicles",
                sample_size=24,
            ),
            [
                "12 women and 12 men aged 18-33; frontal-occipital ratios not given in the "
                "abstract",
                "Experimental system recorded as tissue from biopsies (no closer category)",
            ],
        ),
        "inui2002": _record(
            "inui2002",
            "Androgen-inducible TGF-beta1 from balding dermal papilla cells inhibits "
            "epithelial cell growth: a clue to understand paradoxical effects of androgen "
            "on human hair growth",
            ["S. Inui", "Y. Fukuzato", "T. Nakajima", "K. Yoshikawa", "S. Itami"],
            2002,
            "10.1096/fj.02-0043fje",
            "12397096",
            "In co-culture, androgen acting through androgen receptor in AGA dermal papilla "
            "cells raises TGF-beta1 secretion and suppresses keratinocyte growth by about "
            "50 %; anti-TGF-beta1 antibody reverses it",
            _cells(
                "dermal papilla cells (AR-transfected) with keratinocytes",
                "co-culture growth, mRNA, ELISA",
                "decrease",
                "keratinocyte growth about -50 %",
            ),
            ["Receptor over-expressed by transfection; co-culture, not follicles"],
        ),
        "kwack2008": _record(
            "kwack2008",
            "Dihydrotestosterone-inducible dickkopf 1 from balding dermal papilla cells "
            "causes apoptosis in follicular keratinocytes",
            [
                "M. H. Kwack",
                "Y. K. Sung",
                "E. J. Chung",
                "S. U. Im",
                "J. S. Ahn",
                "M. K. Kim",
                "J. C. Kim",
            ],
            2008,
            "10.1038/sj.jid.5700999",
            "17657240",
            "DHT induces DKK-1 (a Wnt inhibitor) in balding dermal papilla cells; DKK-1 "
            "inhibits outer-root-sheath keratinocyte growth; DKK-1 is higher in bald than "
            "haired scalp of AGA patients",
            _cells(
                "dermal papilla cells, outer root sheath keratinocytes, cultured follicles",
                "co-culture, ELISA, neutralizing antibody, immunoblotting",
                "decrease",
            ),
            ["Mostly in vitro; DHT 50-100 nM"],
        ),
        "kishimoto2000": _record(
            "kishimoto2000",
            "Wnt signaling maintains the hair-inducing activity of the dermal papilla",
            ["J. Kishimoto", "R. E. Burgeson", "B. A. Morgan"],
            2000,
            "10.1101/gad.14.10.1181",
            "10817753",
            "Specific Wnts maintain anagen-phase gene expression and hair-inducing activity "
            "of dermal papilla cells",
            EvidenceContext(
                species="Mus musculus",
                experimental_system=ExperimentalSystem.CELL_CULTURE,
                cell_or_tissue_type="dermal papilla cells (GFP-sorted), skin reconstitution",
                measurement_method="gene expression in vitro; skin reconstitution assay",
                effect_direction="increase",
            ),
            ["Mouse"],
            pmcid="PMC316619",
        ),
        "garza2012": _record(
            "garza2012",
            "Prostaglandin D2 inhibits hair growth and is elevated in bald scalp of men "
            "with androgenetic alopecia",
            ["L. A. Garza", "Y. Liu", "Z. Yang", "et al."],
            2012,
            "10.1126/scitranslmed.3003122",
            "22440736",
            "PGD2 synthase and PGD2 are elevated in bald versus haired scalp of men with "
            "AGA; PGD2 inhibits hair growth in explanted human follicles (via GPR44)",
            EvidenceContext(
                species="Homo sapiens",
                anatomical_site="scalp (bald vs haired)",
                disease_context="androgenetic alopecia",
                experimental_system=ExperimentalSystem.EX_VIVO_ORGAN_CULTURE,
                measurement_method="mRNA, protein, PGD2 levels; follicle explant growth",
                effect_direction="decrease",
            ),
            ["Mouse experiments in the same paper are not used here"],
            pmcid="PMC3319975",
        ),
        "plikus2008": _record(
            "plikus2008",
            "Cyclic dermal BMP signalling regulates stem cell activation during hair regeneration",
            ["M. V. Plikus", "J. A. Mayer", "D. de la Cruz", "et al."],
            2008,
            "10.1038/nature06457",
            "18202659",
            "Dermal BMP signalling regulates (restrains) hair stem cell activation",
            EvidenceContext(
                species="Mus musculus",
                anatomical_site="dorsal skin",
                experimental_system=ExperimentalSystem.IN_VIVO,
                effect_direction="decrease",
            ),
            ["Mouse; cyclic BMP is not modelled (the tone is constant here)"],
            pmcid="PMC2696201",
        ),
    }


def _mouse_transfer(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what} acts in the same direction in human scalp follicles as in mouse.",
        uncertainty="Direction plausible (conserved pathway); magnitude unknown in human scalp.",
        model_treatment="Used for the direction only; its strength is an assumption parameter "
        "included in the sensitivity analysis.",
    )


def _culture_transfer(what: str) -> SpeciesTransfer:
    return SpeciesTransfer(
        assumption=f"{what}, seen in cultured human cells, also holds in follicles in vivo.",
        uncertainty="Culture changes receptor expression and signalling (R15/R17 note this).",
        model_treatment="Used for the direction only; magnitudes are assumption parameters.",
    )


# -- parameters and profiles -----------------------------------------------------------------
#: Rule parameters (all dimensionless). ASSUMPTION: unit values on the relative scale;
#: they set the shape of the response, not its calibrated size.
DEFAULT_PARAMETERS: dict[str, dict[str, float]] = {
    "androgen_conversion": {"k": 1.0},
    "receptor_activation": {"K": 1.0, "n": 1.0},
    "papilla_response": {"wnt": 1.0, "inhibitory_tone": 1.0, "dkk1_gain": 1.0, "tgfb_gain": 1.0},
    "miniaturization": {"size_gain": 1.0, "anagen_gain": 1.0},
}
PARAMETER_ASSUMPTION = (
    "ASSUMPTION: no human data fix this value on the model's relative scale; 1 makes the "
    "reference follicle's signals comparable. Varied in the sensitivity analysis."
)


@dataclass(frozen=True)
class Profile:
    """Per-follicle susceptibility: mean and CV of receptor and 5-alpha-reductase."""

    name: str
    receptor: float
    enzyme: float
    receptor_cv: float = 0.2
    enzyme_cv: float = 0.2
    notes: tuple[str, ...] = field(default_factory=tuple)


PROFILES: dict[str, Profile] = {
    "occipital": Profile(
        "occipital",
        1.0,
        1.0,
        notes=(
            "Occipital (non-balding) site: the scale's reference, receptor and enzyme 1 "
            "(R15 non-balding papilla cells; R16 occipital < frontal).",
        ),
    ),
    "male_balding": Profile(
        "male_balding",
        1.5,
        1.0,
        notes=(
            "Receptor x1.5: ratio of balding to non-balding dermal papilla receptor "
            "content in culture (R15, 0.06 vs 0.04 fmol/1e4 cells). Enzyme left at 1: "
            "R16 reports frontal > occipital but no ratio in the abstract.",
        ),
    ),
    "female_frontal": Profile(
        "female_frontal",
        0.9,
        1 / 3.25,
        notes=(
            "Relative to the male balding profile: receptor about 40 % lower and "
            "5-alpha-reductase 3-3.5 times lower (R16, midpoint 3.25).",
        ),
    ),
}
#: ASSUMPTION: spread of receptor and enzyme between follicles of one site.
SPREAD_ASSUMPTION = (
    "ASSUMPTION: receptor and 5-alpha-reductase vary between follicles of one site with "
    "a coefficient of variation of 0.2 (log-normal); no follicle-level data."
)


#: ASSUMPTION: a follicle keeps its size while its receptor content (enzyme and
#: testosterone at 1) is below 1.25, the midpoint between the non-balding (1) and
#: balding (1.5) papilla receptor levels of R15. No data place the threshold.
THRESHOLD_RECEPTOR = 1.25


def reference_growth(
    parameters: Mapping[str, Mapping[str, float]] | None = None,
    *,
    receptor: float = THRESHOLD_RECEPTOR,
) -> float:
    """Growth signal of a follicle with the given receptor content and enzyme and
    testosterone at 1; by default the threshold follicle, which sets the setpoint."""
    p = {k: {**v, **(parameters or {}).get(k, {})} for k, v in DEFAULT_PARAMETERS.items()}
    one = np.ones(1)
    # apply() is pure (it reads no instance state), so a bare instance is enough here.
    conv, recv, resp = (
        object.__new__(c) for c in (AndrogenConversion, ReceptorActivation, PapillaResponse)
    )
    dht = conv.apply({"enzyme": one, "substrate": one}, p["androgen_conversion"])
    act = recv.apply(
        {"ligand": dht["product"], "receptor": receptor * one}, p["receptor_activation"]
    )
    g = resp.apply({"activation": act["activation"]}, p["papilla_response"])
    return float(g["growth_signal"][0])


# -- model ---------------------------------------------------------------------------------------
def build_aga(
    *,
    follicles: int = 2000,
    profile: str | Profile = "male_balding",
    testosterone: float = 1.0,
    initial_state: str = "stationary",
    parameters: Mapping[str, Mapping[str, float]] | None = None,
    threshold_receptor: float = THRESHOLD_RECEPTOR,
) -> ModelDefinition:
    """Scalp follicles with androgen-driven miniaturization.

    ``testosterone`` is systemic exposure relative to the reference level (1).
    ``parameters`` overrides rule parameters by binding label, e.g.
    ``{"papilla_response": {"tgfb_gain": 2}}``. The setpoint is the threshold follicle's
    growth signal under the same parameters, at ``threshold_receptor``: follicles more
    sensitive than that shrink at each re-entry, less sensitive ones keep their size."""
    prof = PROFILES[profile] if isinstance(profile, str) else profile
    params = {k: {**v, **(parameters or {}).get(k, {})} for k, v in DEFAULT_PARAMETERS.items()}
    setpoint = reference_growth(parameters, receptor=threshold_receptor)
    model = build_hair_cycle(
        follicles=follicles,
        initial_state=initial_state,
        name=f"Androgenetic alopecia ({prof.name})",
    )
    model.description = (
        "Scalp follicle cycle (R2) with per-follicle androgen signalling: 5-alpha-reductase "
        "conversion, receptor activation, dermal papilla DKK1/TGF-beta1 response against "
        "Wnt and inhibitory tone, and miniaturization at each anagen re-entry."
    )
    model.assumptions = [
        *model.assumptions,
        "Androgen signalling acts only at anagen re-entry (decision D7).",
        "Follicles do not grow beyond their starting (terminal) size: diameter, shaft "
        "diameter and anagen modifier are capped at 1 (ASSUMPTION).",
        SPREAD_ASSUMPTION,
        *prof.notes,
    ]
    refs = evidence()
    for rec in refs.values():
        model.graph.add_evidence(rec)
    add_anatomy(model, compartments=["Dermal papilla", "Outer root sheath", "Hair shaft"])
    add_structural_state(model)
    g = model.graph
    for name, entity_name in (
        ("diameter", "Follicle"),
        ("anagen_modifier", "Follicle"),
        ("shaft_diameter", "Hair shaft"),
    ):
        e = g.resolve_entity(entity_name)
        spec = e.state_schema[name].model_copy(update={"valid_range": (0.0, 1.0)})
        g.update_entity(e.id, state_schema={**e.state_schema, name: spec})

    def variable(entity_name: str, name: str, description: str) -> PortBinding:
        e = g.resolve_entity(entity_name)
        spec = StateVariableSpec(name=name, unit="1", description=description)
        g.update_entity(e.id, state_schema={**e.state_schema, name: spec})
        return PortBinding(entity_id=e.id, variable=name)

    systemic = g.add_entity(
        BiologicalEntity(
            id=stable_id("entity:hair:systemic"),
            entity_type=EntityType.ENVIRONMENT,
            name=SYSTEMIC,
            description="Shared exposure of all follicles",
        )
    )
    t_port = variable(SYSTEMIC, "testosterone", "Systemic testosterone, relative to reference")
    model.set_initial(systemic.id, Q(testosterone, "1"), "testosterone")
    enzyme = variable("Outer root sheath", "srd5a", "5-alpha-reductase activity (relative)")
    receptor = variable("Dermal papilla", "receptor", "Androgen receptor abundance (relative)")
    dht = variable("Dermal papilla", "dht", "Local DHT at the last re-entry (relative)")
    act = variable("Dermal papilla", "ar_activation", "Activated receptor at the last re-entry")
    growth = variable("Dermal papilla", "growth_signal", "Growth signal at the last re-entry")
    for port, mean, cv in (
        (enzyme, prof.enzyme, prof.enzyme_cv),
        (receptor, prof.receptor, prof.receptor_cv),
    ):
        model.set_initial(
            port.entity_id, Q(mean, "1"), port.variable, distribution=InitialDistribution(cv=cv)
        )
    for port in (dht, act, growth):
        model.set_initial(port.entity_id, Q(0, "1"), port.variable)
    follicle = g.resolve_entity("Follicle")
    shaft = g.resolve_entity("Hair shaft")

    def rule(
        label: str,
        key: str,
        ports: dict[str, PortBinding],
        values: dict[str, float],
        cites: list[str],
        transfers: dict[str, SpeciesTransfer],
        extra_sources: dict[str, ParameterSource] | None = None,
    ) -> None:
        model.add_binding(
            MechanismBinding(
                id=stable_id(f"binding:hair:aga:{label}"),
                label=label,
                mechanism_key=key,
                mechanism_version="1.0.0",
                ports={name: [pb] for name, pb in ports.items()},
                parameters={name: Q(v, "1") for name, v in values.items()},
                transition=REENTRY,
                evidence_ids=[refs[c].id for c in cites],
                evidence_status=EvidenceStatus.UNVALIDATED,
                parameter_sources={
                    name: ParameterSource(assumption=PARAMETER_ASSUMPTION) for name in values
                }
                | (extra_sources or {}),
                species_transfers={refs[c].id: t for c, t in transfers.items()},
            )
        )

    rule(
        "androgen_conversion",
        "vitalis.hair.androgen_conversion",
        {"substrate": t_port, "enzyme": enzyme, "product": dht},
        params["androgen_conversion"],
        ["sawaya1997"],
        {},
    )
    rule(
        "receptor_activation",
        "vitalis.hair.receptor_activation",
        {"ligand": dht, "receptor": receptor, "activation": act},
        params["receptor_activation"],
        ["hibberts1998"],
        {"hibberts1998": _culture_transfer("Higher receptor content in balding papilla cells")},
    )
    rule(
        "papilla_response",
        "vitalis.hair.papilla_response",
        {"activation": act, "growth_signal": growth},
        params["papilla_response"],
        ["kwack2008", "inui2002", "kishimoto2000", "plikus2008", "garza2012"],
        {
            "kwack2008": _culture_transfer("DHT-induced DKK1"),
            "inui2002": _culture_transfer("Androgen-induced TGF-beta1"),
            "kishimoto2000": _mouse_transfer("Wnt maintenance of the dermal papilla"),
            "plikus2008": _mouse_transfer("BMP restraint of follicle activation"),
        },
    )
    rule(
        "miniaturization",
        "vitalis.hair.miniaturization",
        {
            "growth_signal": growth,
            "size": PortBinding(entity_id=follicle.id, variable="diameter"),
            "shaft": PortBinding(entity_id=shaft.id, variable="shaft_diameter"),
            "anagen": PortBinding(entity_id=follicle.id, variable="anagen_modifier"),
        },
        {**params["miniaturization"], "setpoint": setpoint},
        ["hibberts1998"],
        {"hibberts1998": _culture_transfer("Androgens transform large follicles into small ones")},
        {
            "setpoint": ParameterSource(
                assumption="ASSUMPTION: the growth signal of the threshold follicle "
                f"(receptor {threshold_receptor}, enzyme and testosterone 1), which keeps "
                "its size; the threshold lies between R15's non-balding and balding "
                "receptor levels."
            )
        },
    )
    return model


# -- observables ---------------------------------------------------------------------------------
@dataclass(frozen=True)
class SnapshotSummary:
    time: float
    mean_diameter: float
    diameter_quantiles: tuple[float, float, float]  # 10 %, 50 %, 90 %
    shaft_quantiles: tuple[float, float, float]
    functional_fraction: float  # shaft diameter >= the vellus threshold
    anagen_fraction: float
    growth_output: float  # mean over follicles of (in anagen) * shaft_diameter^2
    mean_cycles: float


#: ASSUMPTION: a follicle counts as functional (terminal) while its shaft diameter is at
#: least half its starting value. Vellus hairs are much finer than terminal ones; the
#: exact relative cut-off is a definition, not a measurement.
VELLUS_THRESHOLD = 0.5


def summarize(
    result: SimulationResult, *, vellus_threshold: float = VELLUS_THRESHOLD
) -> list[SnapshotSummary]:
    """Diameter and shaft distributions, functional count and growth output per snapshot."""
    snaps = result.agents.snapshots if result.agents is not None else {}
    if not snaps:
        return []
    out = []
    for t in np.unique(snaps["time"]):
        sel = snaps["time"] == t
        d = snaps["Follicle.diameter"][sel]
        shaft = snaps["Hair shaft.shaft_diameter"][sel]
        anagen = snaps["phase"][sel] == "anagen"
        out.append(
            SnapshotSummary(
                time=float(t),
                mean_diameter=float(d.mean()),
                diameter_quantiles=tuple(float(x) for x in np.quantile(d, [0.1, 0.5, 0.9])),  # type: ignore[arg-type]
                shaft_quantiles=tuple(float(x) for x in np.quantile(shaft, [0.1, 0.5, 0.9])),  # type: ignore[arg-type]
                functional_fraction=float((shaft >= vellus_threshold).mean()),
                anagen_fraction=float(anagen.mean()),
                growth_output=float((anagen * shaft**2).mean()),
                mean_cycles=float(snaps["Follicle.cycles"][sel].mean()),
            )
        )
    return out


def anagen_durations(
    result: SimulationResult, windows: list[tuple[float, float]]
) -> list[tuple[float, float, int]]:
    """Mean duration of complete anagen phases that *started* in each window:
    (start, mean duration, count), in the result's time unit. Needs ``record_sojourns``.
    Late windows are biased short (long phases have not finished); compare windows that
    end well before the run does."""
    lin = result.agents.lineage if result.agents is not None else {}
    out = []
    for a, b in windows:
        sel = (
            (lin["state"] == "anagen")
            & (lin["censored"] == 0)
            & (lin["entry_time"] >= a)
            & (lin["entry_time"] < b)
        )
        d = lin["exit_time"][sel] - lin["entry_time"][sel]
        out.append((a, float(d.mean()) if d.size else float("nan"), int(sel.sum())))
    return out


# -- sensitivity ---------------------------------------------------------------------------------
#: The DHT pathway: exposure, conversion and receptor (initial values and rule parameters).
DHT_PATHWAY: tuple[str, ...] = (
    f"{SYSTEMIC}:testosterone",
    "Outer root sheath:srd5a",
    "Dermal papilla:receptor",
    "androgen_conversion.k",
    "receptor_activation.K",
)
#: Competing drivers, each tied to its own source: Wnt drive (R19), inhibitory tone
#: (BMP R4, PGD2 R10), DKK1 (R18) and TGF-beta1 (R17) gains, the regional
#: susceptibility threshold (setpoint) and the per-cycle response gains.
COMPETING_DRIVERS: tuple[str, ...] = (
    "papilla_response.wnt",
    "papilla_response.inhibitory_tone",
    "papilla_response.dkk1_gain",
    "papilla_response.tgfb_gain",
    "miniaturization.setpoint",
    "miniaturization.size_gain",
    "miniaturization.anagen_gain",
)
SENSITIVITY_OBSERVABLES: tuple[str, ...] = (
    "final:Scalp follicles.Follicle.diameter (mean)",
    "final:Scalp follicles.Follicle.anagen_modifier (mean)",
)


def sensitivity(
    model: ModelDefinition,
    *,
    months: float = 120.0,
    seeds: tuple[int, ...] = (1, 2, 3),
    relative_step: float = 0.1,
    targets: tuple[str, ...] = DHT_PATHWAY + COMPETING_DRIVERS,
) -> SensitivityReport:
    """Local sensitivity of mean follicle diameter and anagen modifier after ``months``
    to the DHT pathway and to its competing drivers (common random numbers over
    ``seeds``). The setpoint is held at its built value while the others move."""
    from vitalis.discovery.sensitivity import local_sensitivity
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.representation import Representation
    from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

    solver = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=months,
        observation_interval=months / 10,
        time_unit="month",
    )
    return local_sensitivity(
        model,
        default_registry(),
        Representation.UNIT_POPULATION,
        solver,
        list(SENSITIVITY_OBSERVABLES),
        parameters=list(targets),
        seeds=list(seeds),
        relative_step=relative_step,
    )


@dataclass(frozen=True)
class SweepPoint:
    factor: float
    mean_diameter: float
    functional_fraction: float
    mean_anagen_modifier: float


def sweep(
    model: ModelDefinition,
    target: str,
    factors: tuple[float, ...] = (0.25, 0.5, 1.0, 1.5, 2.0, 3.0),
    *,
    months: float = 120.0,
    seed: int = 1,
) -> list[SweepPoint]:
    """Final state after ``months`` with one DHT-pathway target (an initial value
    ``<entity>:<variable>`` or a parameter ``<binding>.<name>``) scaled by each factor;
    same seed throughout (common random numbers)."""
    from vitalis.discovery.sensitivity import initial_values, model_parameters
    from vitalis.domain.mechanisms import default_registry
    from vitalis.domain.representation import Representation
    from vitalis.simulation.factory import compile_for, create_simulation
    from vitalis.simulation.lifecycle import SimulationStatus
    from vitalis.simulation.solvers.base import SolverConfiguration, SolverKind

    initial, params = initial_values(model), model_parameters(model)
    if target not in initial and target not in params:
        raise KeyError(f"unknown sweep target: {target}")
    base = initial.get(target) or params[target]
    solver = SolverConfiguration(
        kind=SolverKind.UNIT_EVENTS,
        t_end=months,
        observation_interval=months,
        time_unit="month",
        snapshot_every=1,
    )
    out = []
    for f in factors:
        q = base.model_copy(update={"value": base.value * f})
        compiled = compile_for(
            model,
            default_registry(),
            Representation.UNIT_POPULATION,
            parameter_overrides={target: q} if target in params else None,
            initial_overrides={target: q} if target in initial else None,
        )
        result = create_simulation(compiled, solver, seed=seed).run()
        if result.status is not SimulationStatus.COMPLETED:
            raise RuntimeError(f"sweep run failed at factor {f}: {result.validation}")
        last = summarize(result)[-1]
        snaps = result.agents.snapshots  # type: ignore[union-attr]
        final = snaps["time"] == snaps["time"].max()
        out.append(
            SweepPoint(
                factor=f,
                mean_diameter=last.mean_diameter,
                functional_fraction=last.functional_fraction,
                mean_anagen_modifier=float(snaps["Follicle.anagen_modifier"][final].mean()),
            )
        )
    return out

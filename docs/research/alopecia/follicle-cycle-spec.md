# Follicle-cycle specification (Phase 0 deliverable 0.1) — DRAFT

**Status:** draft, 2026-12-09. Not reviewed by a domain expert. Every number below is
either sourced (with what was read: abstract or full text) or marked **ASSUMPTION**.
Nothing here is biologically reviewed.

## 1. Scope

The cycle of a single terminal scalp hair follicle in healthy adult human scalp, and of a
population of independently cycling follicles (D4). Miniaturisation, disease and
interventions come later and change parameters of this cycle, not its structure.

## 2. States and transitions

| State | Meaning | Visible hair? | Leaves by |
|---|---|---|---|
| anagen | growth | yes | → catagen |
| catagen | regression | yes | → telogen |
| telogen | rest; club hair retained | yes | shedding event, then → latency |
| latency (kenogen) | empty follicle before the next anagen | no | → anagen |

Shedding is an event, not a state (D1, [decisions.md](decisions.md)). Each follicle keeps
its identity and history across cycles: cycle count and cumulative variables persist;
only time-in-phase resets on phase entry.

Sources for the structure: R1 (review), R2 and Courtois 1994/1995 (PMIDs 8003330,
7756156; abstracts only) for the latency phase in human scalp.

## 3. Parameters

| Parameter | Value | Unit | Status | Source |
|---|---|---|---|---|
| Anagen mean duration | — | year | **OPEN**: primary human data needed | Candidates: R2, Courtois 1994/1995 (full texts not readable here) |
| Anagen duration distribution | — | — | **OPEN** (D2) | R2 full text |
| Catagen mean duration | — | week | **OPEN** | R1 full text (not readable here) |
| Telogen mean duration | — | month | **OPEN** | R1, R2 full texts |
| Latency mean duration | — | month | **OPEN** | R2, Courtois full texts |
| Textbook values for the zero-latency consistency check | anagen ≈ 3 years, catagen ≈ 2 weeks, telogen ≈ 3 months | — | **ASSUMPTION** (secondary, textbook) | Phase 0 plan §5.3; used only for the oracle consistency check, never for calibration |
| Follicle independence | independent | — | **ASSUMPTION** (D4) | R2 model structure (abstract) |

Secondary values seen while searching, **not used as parameters** (review-level, no
primary data): a clinical reference text states that a follicle "typically produces
anagen hair for almost 4 years and then rests for about 4 months", with about 85 %
anagen and 15 % telogen hairs in healthy scalp (Hughes et al., StatPearls, PMID
28613598, abstract).

## 4. What is needed to finish this document

1. Full texts of R2 (PNAS 2000) and Courtois 1994/1995 for per-phase means, spreads and
   the distribution family (D2), and of R1 for catagen and telogen durations.
2. Expert review of the state structure and the parameter table.

Until then, A2's engine, mechanisms and tests proceed with the parameter table marked as
assumptions, which keeps every model built on it visibly unreviewed.

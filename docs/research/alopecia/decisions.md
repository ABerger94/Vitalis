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

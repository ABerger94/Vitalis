# Design proposal — a per-follicle chronicity / damage variable for alopecia areata

Status: **scheduled as its own milestone (owner decision, Alek 2026-12-10).** Confirmed
**not** inside A8: it changes the areata state space, so the AA targets must be re-frozen
and the model re-validated — milestone-sized. **Sequenced immediately after A8, before
A9.** A8's AA worked example runs on the **current** no-memory model with that limitation
stated in the report. The design below stands as the starting point for that milestone;
the draft validation targets in §4 are **frozen as of the docs-first commit** and must not
change after any chronicity simulation is run.

## 1. The problem Milk's test exposed

Milk's JAK-timing test (2026-12-09; `E:\MilkSSH\jak-timing-results.json`) varied the start
time of JAK inhibition in the areata model from disease onset to +52 weeks and found
**start time changes nothing**: regrowth, responder status, and the ~9-week relapse lag are
identical at every start time. That is correct behaviour *for the model as built*, and it
is the model telling us what it lacks:

- Areata is **non-scarring by construction** — no absorbing state, every follicle can
  recover.
- Immune signals are **quasi-steady** (D8) — the collapse / attack / restoration rates
  read the *current* signal only.
- There is **no damage accumulator** — a follicle attacked for a year is identical to one
  attacked for a week once the signal is the same.

So the model has **no memory**. Two patients with the same current immune state behave
identically regardless of how long the disease has run. The clinical literature says the
opposite (§4): **long-standing disease responds worse**. The model cannot express that,
and no choice of rates fixes it — the missing thing is state, not a parameter.

## 2. What to add (proposal)

A **per-follicle chronicity (damage) variable** `c ∈ [0, 1]`, carried in the follicle's
cycle state like immune-privilege status, giving the follicle a memory of cumulative
attack.

- **Accumulation.** `c` rises while the follicle is under attack — e.g. `dc/dt = k_dmg ·
  (time spent in `anagen_collapsed` / `anagen_dystrophic`)`, saturating at 1. It is a slow
  integrator of time-under-attack, not of the instantaneous signal.
- **Decay (optional, to decide).** `c` may decay slowly during healthy cycling (`-k_rep ·
  c`), representing partial repair, or be irreversible (a floor). Which one is itself a
  design choice, surfaced for Alek; the targets in §4 are written to discriminate.
- **Effect.** High `c` makes recovery harder and/or incomplete. Candidate couplings (pick
  one, stated explicitly, not blended):
  1. chronicity lowers the **restoration** rate (privilege is harder to restore after
     prolonged attack) → longer time to regrow, lower responder fraction with duration;
  2. chronicity caps **re-entry growth quality** (an areata analogue of the AGA
     min(1, g/setpoint) rule) → incomplete regrowth in long-standing disease;
  3. chronicity raises the floor of **loss** that suppression cannot recover (a residual
     non-recovering fraction that grows with duration).

Coupling (1) is the lightest and most directly tied to the literature (duration →
responder status); (3) is the strongest memory. The proposal recommends **(1) with
irreversible-with-slow-decay `c`**, to be confirmed by Alek, because it reproduces the
duration→response gradient (§4) with one new rate and no new state topology.

## 3. Why this is out of A8's scope as planned

A8's exit gate is interventions + discovery with worked examples on the models **as they
exist**. Adding `c` is a **model change** to areata: new per-follicle state, a new rate,
new provenance, new observables (chronicity distribution, duration-stratified responder
fraction), and — critically — **new validation targets that must be frozen before the code
and compared only after**. That is a milestone-sized unit of work with its own exit gate,
not a rider on A8. Doing it inside A8 would either rush the freeze-before-code discipline
or bloat the A8 PR.

**Recommendation:** keep it as its own milestone (call it **A8.5 — AA chronicity**, or fold
into A9), run A8 as planned, and let Alek schedule this. The scope note is recorded in the
buildout log at the A8 docs-first boundary.

## 4. Draft validation targets — FROZEN 2026-12-10, held-out, NOT in the trusted registry

These are written **before any chronicity code exists**, so they cannot be tuned to. They
are **candidate held-out** targets: they are **not** added to the trusted registry in
`validation-targets.md`, and **no simulation is compared against them** until (a) Alek
adopts the chronicity variable and (b) they pass through the normal freeze/adoption
process into `validation-targets.md`. All are real-world retrospective findings — weak,
directional/threshold evidence — and are flagged as such. The sources are web-literature
scout values as read from published summaries (2026-12-10), not yet entered into
`references.md`.

### Observable definitions (fixed now)

- **Current-episode duration** D: model time from disease onset (the intervention that
  raises IFN-γ drive) to the start of JAK suppression. The model's analogue of "years since
  this episode began".
- **Responder:** a scalp reaching regrowth fraction R ≥ 0.5 (loss recovered by half) within
  36 weeks of the start of suppression — consistent with the A5 AA3 definition and the SALT
  ≤ 20 clinical endpoint direction.
- **Chronicity gradient:** the monotonic relationship between D and the responder outcome.

### Targets (draft, frozen)

| # | Quantity | Value (as read) | Context | Source (what was read) | Acceptance criterion | Set |
|---|---|---|---|---|---|---|
| CH1 | Effect of episode duration on JAK-inhibition response | shorter duration predicts response; duration < 2 y independently predicted week-36 response | human, refractory severe AA, real-world baricitinib/ritlecitinib cohort | Hayashi et al., *J Dermatol* 2026 (PMC13150673; doi 10.1111/1346-8138.70241) — abstract/summary | **direction + monotonicity only:** in the model, increasing D lowers the responder fraction / regrowth, strictly, other inputs held equal | **held-out candidate (weak: retrospective)** |
| CH2 | Duration threshold for SALT ≤ 20 regrowth | duration ≤ 4 y a strong predictor of achieving SALT ≤ 20 | human, AA, multivariate analysis n = 70 (as cited by Hayashi 2026) | as CH1 (secondary citation) | model shows a **markedly lower** responder fraction once D exceeds a few years vs early D; the exact threshold is not fit, only the presence of a strong drop | **held-out candidate (weak)** |
| CH3 | Duration vs regrowth rate (continuous) | longer illness duration associated with a lower hair-regrowth rate; duration ≤ 4 y greater SALT improvement and faster onset | human, AA, real-world baricitinib cohort | Wang et al., *Dermatologic Therapy* 2025 (doi 10.1155/dth/6399048) — abstract/summary | model's regrowth *rate* (not just final fraction) decreases monotonically with D | **held-out candidate (weak)** |
| — | Absolute responder percentages by duration band | — | — | — | **not a target:** real-world percentages mix drug, dose, and severity; only the direction/threshold is used | not compared |

### What these test, and what they do not

- CH1–CH3 test that the chronicity variable gives the model **memory**: late suppression of
  a long-standing episode recovers **less** than early suppression of a fresh one — exactly
  the behaviour Milk's test showed the current model **cannot** produce. If a chronicity
  variable is added and the duration gradient still vanishes, the coupling is wrong.
- They do **not** fix any absolute responder percentage, any threshold in years, or any
  drug pharmacology. The model remains a research model on a relative immune scale.
- They are retrospective and confounded (severity correlates with duration); hence
  direction/monotonicity only, never a quantitative fit.

Sources (not yet in `references.md`; to be registered if adopted):
[Hayashi 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13150673/),
[Wang 2025](https://onlinelibrary.wiley.com/doi/full/10.1155/dth/6399048).

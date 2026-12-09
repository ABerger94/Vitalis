# Model card: scarring (cicatricial) alopecias (milestone A6)

Code:
- the fibrosis library, `src/vitalis/domain/mechanisms/library/fibrosis.py`;
- the scarring model, `src/vitalis/biology/hair/diseases/scarring.py`
  (`build_scarring`, `compare_outcomes`).

Tests:
- `tests/scientific/test_scarring.py`;
- `tests/unit/test_fibrosis_rules.py`.

**Status: unvalidated research model.**
- Every binding has evidence status `unvalidated`, and no expert has reviewed it.
- The cited studies support *directions* of effect and the qualitative natural history.
  Every rate and every functional form is an assumption.
- No drug, dose or treatment is represented. "Anti-inflammatory", "anti-fibrotic" and the
  other levers are perturbations of model inputs, not clinical interventions, and nothing
  here is a clinical finding.

## 1. What it represents

A patch of scalp follicles on the R2 cycle (A2). Chronic peri-follicular inflammation
injures the follicular stem-cell niche and, through fibrosis, destroys the follicle
permanently (R28). Three states are added to the cycle, with increasing commitment:

```
anagen ──inflammatory injury──► inflamed ──niche injury──► niche_damaged ──fibrotic──► scarred
                                   │ ▲                          │ ▲         scarring   (absorbing)
                       resolves    │ │              niche       │ │
                       (recover)   ▼ │              repair      ▼ │
                                 telogen ◄────────────────────telogen
```

- `inflamed` and `niche_damaged` are **reversible**: the follicle is structurally viable
  and can return to the cycle (through telogen).
- `scarred` is an **absorbing** state (decision D9): no transition leaves it. A destroyed
  follicle never returns. The model has no regeneration mechanism.

Only anagen (active) follicles develop inflammation (R28). This is how "temporary
inflammatory change" and "persistent fibrotic remodeling" differ in reversibility: they
are different follicle states, reached by different signals.

## 2. Mechanism graph (shared fibrosis signals; decisions D8, D9)

All quantities are relative and dimensionless, each output normalized to 1 at the
**fibrotic reference** (every input 1). The fibrosis library computes four derived
signals from the environment inputs:

| Rule (library mechanism) | Inputs | Output | Direction from |
|---|---|---|---|
| `tgf_beta_signalling` | TGF-β drive, availability | TGF-β/SMAD signal | R30 |
| `fibroblast_activation` | TGF-β signal, inflammation | activated myofibroblasts | R30, R31 |
| `ecm_remodelling` | activated, MMP degradation | net ECM accumulation (fibrotic drive) | R31 |
| `niche_injury` | inflammation, niche protection | stem-cell niche injury | R28, R29 |

Each transition rate is a shared scale bridge, proportional to one signal (or constant):

| Transition | Rate at reference | Reversible? | Driver | Source |
|---|---|---|---|---|
| inflammatory injury (anagen → inflamed) | 1 / month · inflammation | — | inflammation input | R28 |
| inflammation resolves (inflamed → telogen) | 0.5 / month (constant) | ✅ recovery | — | R28 |
| niche injury (inflamed → niche_damaged) | 0.5 / month · niche_injury | — | niche_injury | R28, R29 |
| niche repair (niche_damaged → telogen) | 0.2 / month (constant) | ✅ restoration | — | R28 |
| fibrotic scarring (niche_damaged → scarred) | 0.5 / month · fibrotic_drive | ❌ irreversible | fibrotic_drive | R30, R31 |

All rates are ASSUMPTIONS (see `RATE_NOTES` in the code). The inputs and their levers:

| Input | Healthy | Changing it means |
|---|---|---|
| inflammation | 0 | disease onset; anti-inflammatory suppression |
| tgf_beta | 0 | disease onset; the pro-fibrotic drive |
| tgf_beta_availability | 1 | TGF-β blockade (anti-fibrotic) |
| mmp | 1 | raising ECM degradation (anti-fibrotic) |
| niche_protection | 1 | protecting the stem-cell niche |

## 3. Subtypes (distinct configurations)

The cicatricial-alopecia classification (R28) separates the primary scarring alopecias
by their predominant infiltrate. Two configurations are provided (`SUBTYPES`), differing
only in rate parameters:

- **lymphocytic** (e.g. lichen planopilaris): slower, stem-cell/niche targeted (R28,
  R29). The better-evidenced configuration.
- **neutrophilic** (e.g. folliculitis decalvans): faster and more destructive (R28).
  The rate contrast with the lymphocytic pattern is an ASSUMPTION; no quantitative source
  separates the two.

## 4. The four research outcomes (reported separately, never merged)

The specification keeps four distinct research outcomes. `compare_outcomes` runs an
untreated arm and a treated arm (sustained anti-inflammatory from a chosen week) and
reports each separately (`OutcomeClasses`):

| Outcome | How it is measured | Lymphocytic example (seed 1, treat from week 6) |
|---|---|---|
| **prevent damage** | scarred fraction averted vs untreated | ≈ 0.77 |
| **preserve survivors** | structurally viable fraction at the horizon | ≈ 0.83 |
| **restore viable follicles** | affected-but-viable follicles returned to the cycle | ≈ 0.38 |
| **regenerate lost follicles** | scarred follicles recovered | **0.000 by construction** |

**Regeneration is structurally zero**: the scarred state is absorbing (D9), so the model
has no mechanism to rebuild a destroyed follicle. This is reported as a hard zero with a
note, never blended into the other three. The four numbers are never combined into one
score.

## 5. Reproduced disease-associated behavior (exit gate)

The exit gate asks for at least one reproduced disease-associated behavior or a
documented failure analysis. The model reproduces the defining natural history of a
cicatricial alopecia, and the tests check it (seeds 1–3 where stochastic):

1. **Progressive, irreversible loss.** Untreated, the scarred fraction only ever rises
   (absorbing state) and reaches 0.74 (lymphocytic) / 0.91 (neutrophilic) at two years,
   with severe hair loss.
2. **Neutrophilic is more destructive than lymphocytic** at the same horizon and seed.
3. **Early intervention prevents damage but cannot reverse scarring.** An anti-inflammatory
   from week 4 more than halves the final scarred fraction; the scarred fraction never
   decreases in any arm.
4. **Viable follicles recover; scarred do not.** After treatment the cycling fraction
   rises (restoration of viable follicles) while the scarred fraction stays monotone.

A sharper finding, reported not tuned away: because TGF-β remains on after an
anti-inflammatory, follicles already in `niche_damaged` keep scarring, so suppressing
inflammation alone does not freeze the scarred count — only new entry is prevented. This
separates the "prevent damage" and "restore viable" outcomes cleanly.

## 6. Limitations

- **No fibrosis kinetics.** The library signals are quasi-steady (D8); ECM is not
  integrated. Persistence is a follicle state (the absorbing `scarred`), not an
  accumulating ECM mass (D9). A model needing ECM hysteresis would have to revisit D4/D8.
- **Signals are shared by every follicle (D4).** No patches, no local spread, no
  per-follicle immune memory.
- **No explicit immune populations.** Inflammation is a single input; the lymphocytic and
  neutrophilic subtypes are rate configurations, not mechanistic T-cell or neutrophil
  models. A future refinement could drive the lymphocytic subtype from the A5 immune
  library.
- **Most mechanism evidence is review-level (R28, R30, R31) or mouse (R29).** R30/R31 are
  cross-organ fibrosis biology generalized to scalp; each carries a transfer annotation.
- **Hair loss counts inflamed and damaged follicles as not hair-bearing** (they have lost
  their hair), so loss tracks disease activity, not only destruction.

## 7. What would change it

- Human in vivo rates for the inflammation → niche-injury → scarring steps.
- A counted stem-cell (bulge) pool, to make niche injury and repair mechanistic.
- Coupling to the A5 immune library for the lymphocytic subtype.

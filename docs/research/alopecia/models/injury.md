# Model card: anagen effluvium and follicular injury (milestone A6)

Code: `src/vitalis/biology/hair/diseases/injury.py` (`build_injury`,
`simulate_effluvium`).
Tests: `tests/scientific/test_injury.py`.

**Status: unvalidated research model.**
- Every binding has evidence status `unvalidated`; no expert has reviewed it.
- The cited reviews (R32, R33) give the natural history and timing in words. Every rate is
  an assumption. No drug or exposure is represented.

## 1. What it represents

Anagen effluvium is abrupt loss of *growing* hair after an insult to the rapidly
proliferating hair-matrix keratinocytes (chemotherapy, radiation, toxins): the shaft
fractures and is shed within days to weeks (R32), in contrast to the delayed, synchronized
telogen shedding of telogen effluvium (A2). One state is added to the R2 cycle:

```
anagen ──matrix injury──► injured_matrix ──recovery──► telogen   (reversible)
                                 │
                        persistent injury
                                 ▼
                               lost   (absorbing: permanent loss / secondary fibrosis)
```

- `injured_matrix` is the dystrophic, shedding anagen follicle; it is **reversible** (the
  matrix recovers and the follicle re-enters the cycle through telogen, then its normal
  latency, so regrowth is delayed by the cycle, not scripted).
- `lost` is **absorbing** (decision D9) — the same kind of irreversible endpoint as the
  `scarred` state of the scarring model. Persistent injury routed here is "secondary
  fibrosis". A fully mechanistic coupling (driving `lost` through the fibrosis library's
  ECM pathway) is obtained by composing with `build_scarring`; here it is one absorbing
  transition.

## 2. Mechanism graph

Two environment inputs drive the transitions through shared scale bridges, so a transient
pulse and a sustained injury are the *same model* under different interventions (the
extensible injury-mechanism interface: a new insult is a new scenario constructor).

| Transition | Rate at reference | Reversible? | Driver | Source |
|---|---|---|---|---|
| matrix injury (anagen → injured_matrix) | 8 / month · injury | — | `injury` input | R32 |
| matrix recovery (injured_matrix → telogen) | 4 / month (constant) | ✅ | — | R32 |
| persistent loss (injured_matrix → lost) | 2 / month · persistence | ❌ | `persistence` input | R33 |

All rates are ASSUMPTIONS (`RATE_NOTES`). `injury` is the insult intensity (0 uninjured,
1 a strong acute insult); `persistence` is the fraction of injury that becomes permanent
(0 fully reversible).

Scenarios:
- **toxic_insult** — a pulse of `injury` with no persistence (cytotoxic chemotherapy):
  the matrix recovers fully.
- **traction** — a lower `injury` held over a long window with `persistence` > 0
  (chronic mechanical traction): a fraction is lost permanently.

## 3. Reproduced disease-associated behavior (exit gate)

Checked in the tests (seeds 1–3 where stochastic):

1. **Reversible anagen effluvium (toxic pulse).** A 21-day cytotoxic insult sheds > 40 %
   of hair at the peak, then recovers fully: no permanent loss, hair returns near
   baseline. Matches R32 (regrowth after chemotherapy).
2. **Prompt shedding, delayed regrowth.** The dystrophic (shedding) state peaks within
   ~2 weeks of the insult (day ~63 for an insult at day 60), while the *hair-loss* peak
   comes months later (day ~140): shed follicles sit in telogen/latency (~5 months)
   before regrowth. The regrowth lag is the cycle, not a fitted parameter.
3. **Partly permanent traction loss.** Sustained traction (day 60→400) leaves a non-zero
   permanent fraction (~35 %) and does not recover. This reproduces the documented
   progression of traction alopecia from reversible to scarring (R33).
4. **Clean reversibility switch.** With `persistence` = 0 no follicle is ever lost
   permanently (the `lost` state stays empty); `persistence` > 0 is required for
   permanent loss. The `lost` count is monotone non-decreasing (absorbing).

Healthy baseline: with no insult there is no injury and no loss.

## 4. Limitations

- **Matrix injury is a single lumped input,** not a cell-level model of the proliferating
  matrix. A refinement could drive it from the A3 cellular library (proliferative-cell
  death).
- **Signals are shared and quasi-steady (D4, D8);** no per-follicle dose or local spread.
- **The `lost` state is a single absorbing transition,** not the full fibrosis pathway;
  for mechanistic secondary fibrosis, compose with the scarring model.
- **Evidence is two clinical reviews (R32, R33);** rates and the per-follicle timescale are
  assumptions, carried as transfer annotations from the verbal clinical descriptions.

## 5. What would change it

- Per-follicle injury dose-response (matrix-cell kill) instead of a lumped input.
- A measured anagen-effluvium shedding and regrowth time course to anchor the rates
  (would be entered as a held-out target through the process, not fitted here).

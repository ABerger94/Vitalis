# Model card: alopecia areata (milestone A5)

Code:
- the immune library, `src/vitalis/domain/mechanisms/library/immune.py`;
- the areata model, `src/vitalis/biology/hair/diseases/areata.py` (`build_areata`, `compare_targets`).

Tests:
- `tests/scientific/test_areata.py`;
- `tests/unit/test_environment_rules.py`.

**Status: unvalidated research model.**
- Every binding has evidence status `unvalidated`, and no expert has reviewed it.
- The cited studies support *directions* of effect. Every rate and every functional form is an assumption.
- JAK inhibition appears only as a perturbation of JAK/STAT signalling. No drug or dose is represented, and nothing here is a clinical finding.

## 1. What it represents

The model is a patch of scalp follicles on the R2 cycle (A2). Each follicle's
immune-privilege status is part of its cycle state:

```
anagen (privileged) ──collapse──► anagen_collapsed ──attack──► anagen_dystrophic
      ▲                                  │                              │
      └──────────restoration─────────────┘                    premature catagen
                                                                         ▼
latency ◄──shedding── telogen ◄────────────────────────────────────── catagen
```

Healthy follicles cycle exactly as in A2. Only anagen follicles can lose privilege or
be attacked. AA spares the stem-cell region (R8, review), so no follicle is ever
destroyed, and viability stays 1.

## 2. Mechanism graph (shared immune signals; decision D8)

All quantities are relative and dimensionless. Every output is normalized to 1 at the
**disease reference**, where all inputs are 1. A healthy scalp has an IFN-γ drive of 0.

| Rule (library mechanism) | Inputs | Output | Direction from |
|---|---|---|---|
| `jak_stat_signalling` | IFN-γ drive, JAK activity | IFN-γ signal = JAK · x(K+1)/(K+x) (n = 1) | R9 (mouse; human expression) |
| `interferon_response` | IFN-γ signal | CXCL9/10/11, IL-15 (proportional) | R26 (mouse), R9 |
| `cytotoxic_activity` | chemokine, IL-15, JAK, regulation, IL-15 availability | CD8⁺NKG2D⁺ activity = recruitment · IL-15 activation · (1+ρ)/(1+ρ·regulation) | R9, R26 (mouse) |
| `restoration_signal` (`privilege_restoration`) | regulation, effector activity | restoration drive = regulation · (1+κ)/(1+κ·activity) | R25 (human organ culture) |

Each transition rate is a shared scale bridge from one of these signals. The rate is
proportional to the signal, and zero without it:

| Transition | Rate at the disease reference | Source of the direction | Value |
|---|---|---|---|
| privilege collapse (anagen → collapsed) | 2 / month · IFN-γ signal | R25: IFN-γ induces MHC class I in human anagen bulbs (organ culture) | ASSUMPTION |
| restoration (collapsed → anagen) | 1 / month · restoration drive (2 / month when healthy) | R25: α-MSH, IGF-1, TGF-β1 normalize it | ASSUMPTION |
| cytotoxic attack (collapsed → dystrophic) | 4 / month · effector activity | R9: CD8⁺NKG2D⁺ cells are necessary and sufficient (mouse) | ASSUMPTION |
| premature catagen (dystrophic → catagen) | 4 / month (constant) | R27: IFN-γ induces catagen-like changes within 4 days (organ culture) | ASSUMPTION |

The inputs, and what changing each one means:

| Input | Healthy value | Changing it means |
|---|---|---|
| IFN-γ drive | 0 | disease onset; neutralizing IFN-γ |
| JAK activity | 1 | immune suppression (JAK inhibition) |
| regulation | 1 | restoration of normal immune regulation (a different term) |
| IL-15 availability | 1 | IL-15 neutralization |

Suppression lowers the IFN-γ signal itself. Restored regulation leaves that signal
unchanged: it lowers effector activity and raises restoration. A test checks this
difference.

The interventions are `onset`, `jak_inhibition` and `regulation_restored`. A
sustained window (D3) ends by returning the input to its earlier value, so withdrawal
of suppression is the end of the window.

## 3. Comparison with the frozen targets (AA1–AA5)

The targets were frozen in `validation-targets.md` (commit 55620a7) before the model
existed. The model, its parameters and the comparison protocol were committed
(b85d180) before the first comparison.

The protocol:
- disease onset at day 0;
- *established loss* is the first weekly observation with hair loss L ≥ 0.5;
- AA4 runs from that point with nothing changed;
- for AA3, AA1 and AA2, JAK inhibition (10 % capacity, ASSUMPTION) starts at
  established loss, lasts 52 weeks (as in R24), and is then withdrawn.

All results use 4,000 follicles, seeds 1–5.

| Target | Model (seed 1; seeds 2–5 alike) | Criterion | Verdict |
|---|---|---|---|
| AA4 persistence | established at week 14; minimum L over the next 36 weeks 0.51 (0.50–0.52) | L > 0.20 | pass |
| AA3 regrowth under suppression | R = 0.80 at 26 weeks (0.80–0.83) | R ≥ 0.5 | pass |
| AA1 relapse after withdrawal | loss of benefit at 9 weeks; none at 4 weeks; L at withdrawal −0.04 | in (8, 24] weeks, none by 4 | pass (all seeds 9 weeks) |
| AA2 relapse lag | 9 weeks | 4.25–17 weeks | pass |
| AA5 phase shift | anagen 0.71 → 0.08 and catagen + telogen 0.07 → 0.28 during attack; under suppression anagen 0.08 → 0.66 while the IFN-γ signal falls from 1 to 0.1 | directions | pass (after a protocol fix, below) |

**What the passes mean, and what they don't:**

- **AA1 is a near miss.** The 9-week relapse lag sits just above AA1's lower bound
  (8 weeks), at weekly resolution. It comes mostly from catagen + telogen (7.8 weeks,
  fixed by C1 before A5) plus the collapse and attack steps. It is not tuned, but the
  margin is thin. See §4.
- **AA5 is close to built in.** The model ends anagen by premature catagen, and the
  signal follows its inputs at once. It checks wiring, not much biology.
- **Patient heterogeneity is outside the model.** Each run is one scalp standing for
  the median patient. R24's spread (10 % relapsed at 8 weeks, 50–60 % by 24) cannot be
  reproduced, and was not attempted.
- **Regrowth is read early.** "Hair-bearing" counts a follicle as soon as it re-enters
  anagen, before a visible hair emerges. The target definitions record this, and it
  makes regrowth look faster than it is.
- **Hair loss goes slightly negative (L ≈ −0.04) during suppression.** A restored
  follicle restarts its anagen clock (ASSUMPTION), so suppression slightly lengthens
  anagen compared with healthy. This is an artefact of that assumption.

**Protocol correction, recorded after the first comparison.** The committed protocol
read AA5's "before suppression" values from the suppressed run at the instant
suppression started. That observation is taken after the intervention applies, so it
compared the suppressed signal with itself (0.100 → 0.100) and AA5 failed on all three
seeds. The fix reads those values from the untreated run at the same instant. Both runs
are identical up to that point under the same seed. No model parameter was changed,
and AA1–AA4 were unaffected.

## 4. Robustness: results as bands, not points

This follows the reasoning of `findings-2026-12-09.md` §1 (the A4 setpoint cliff):
the verdicts should be read across each assumption's range. Each row changes one
assumption (seed 1, 4,000 follicles). The rate rows halve or double the rate.

| Change | Established (week) | AA3 R | AA1 lag (weeks) | Verdicts |
|---|---|---|---|---|
| defaults | 14 | 0.80 | 9 | all pass |
| collapse ×0.5 / ×2 | 17 / 12 | 0.84 / 0.79 | 11 / **8** | all pass / **AA1 fails** (lag 8 is not > 8) |
| restoration ×0.5 / ×2 | 13 / 14 | 0.78 / 0.81 | 9 / 10 | all pass |
| attack ×0.5 / ×2 | 16 / 13 | 0.82 / 0.79 | 10 / 9 | all pass |
| premature catagen ×0.5 / ×2 | 15 / 13 | 0.79 / 0.81 | 10 / 9 | all pass |
| JAK capacity left 0.05 / 0.2 | 14 | 0.81 / 0.78 | 10 / 9 | all pass |
| JAK capacity left 0.5 | 14 | **0.36** | 15 | **AA3 fails**; AA1/AA2 not evaluable (L at withdrawal > 0.2: not a responder) |
| library K = 2, ρ = 3, κ = 3 | 14 | 0.80 | 9 | all pass (identical: see below) |

How to read the table:

- The **relapse lag is the fragile verdict.** It lies between 8 and 11 weeks across
  the rate ranges, and faster collapse puts it on AA1's excluded boundary.
- **Regrowth needs strong suppression:** at half JAK capacity the scalp does not
  respond.
- **The library parameters (K, ρ, κ) don't move these results.** The outputs are
  normalized to the disease reference, and the protocol varies only JAK activity. The
  parameters do matter for IL-15 neutralization, regulation changes and drives other
  than 1. No target constrains them.

## 5. Limitations

- **No immune kinetics.** Signals follow their inputs at once, and there are no
  T-cell numbers, memory or exhaustion. The relapse lag comes from the follicle steps
  and the cycle, not from immune re-accumulation.
- **The IFN-γ drive is an input.** The T-cell/IFN-γ feedback loop of R9 is folded into
  it, so the disease persists only while the drive stays on. Spontaneous remission is
  the drive turning off. Both directions are simulatable (tested), but their causes
  are outside the model.
- **Signals are shared by every follicle (D4).** There are no patches, no local
  spread, and no per-follicle immune memory.
- **Dystrophic anagen hairs count as hair-bearing** until catagen. In reality they
  break early (exclamation-mark hairs), so the model understates early loss.
- **AA does not miniaturize follicles here.** The chronic stage in R20 does, but A5
  does not couple to the A4 structural state.
- **Most mechanism evidence is mouse (R9, R26) or human organ culture (R25, R27).**
  Each carries a species-transfer or culture-transfer annotation.

## 6. What would change it

- **Human in vivo timing** of privilege collapse or attack. The onset-to-shedding
  target is blocked for lack of it.
- **Per-patient relapse curves.** These would allow a heterogeneous cohort instead of
  the median-patient mapping.
- **A visible-hair observable** (emergence delay after anagen re-entry). It would
  remove the early-regrowth bias.

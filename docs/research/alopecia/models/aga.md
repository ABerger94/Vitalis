# Model card: androgenetic alopecia (milestone A4)

Code: `src/vitalis/biology/hair/diseases/aga.py` (`build_aga`). Tests:
`tests/scientific/test_aga.py`, `tests/unit/test_transition_rules.py`.

**Status: unvalidated research model.** Every binding has evidence status
`unvalidated`, and no human expert has reviewed it. The cited studies support the
*direction* of each effect. Every functional form and every value is an assumption,
or a ratio read from an abstract. Nothing has been calibrated to C2, and nothing here
is a clinical finding.

## 1. What it represents

The model is a patch of scalp follicles on the R2 cycle (A2/A3: anagen, catagen,
telogen, latency). Each follicle carries its own androgen sensitivity. Each time a
follicle re-enters anagen, its androgen signalling is evaluated, and that signal
resizes the follicle and changes how long its next anagen lasts. Miniaturization is
never scripted per cycle. A follicle shrinks only while its own growth signal is
below the setpoint. A shorter anagen brings the next re-entry sooner, so susceptible
follicles shrink faster as they shrink: this positive feedback comes from the
mechanism.

## 2. Mechanism graph

All quantities are relative (1 = the occipital reference) and dimensionless.

```
testosterone T  (Systemic circulation, shared: exposure)
        │
        ▼                         5-alpha-reductase s (Outer root sheath, per follicle)
androgen_conversion:   DHT = k · s · T                       ── R16
        │                          androgen receptor r (Dermal papilla, per follicle)
        ▼
receptor_activation:   a = r · DHT^n / (K^n + DHT^n)         ── R15
        │
        ▼
papilla_response:      W = wnt / (1 + dkk1_gain · a)          ── Wnt R19, DKK1 R18
                       I = inhibitory_tone + tgfb_gain · a    ── BMP R4, PGD2 R10, TGF-β1 R17
                       g = W / (W + I)
        │
        ▼
miniaturization:       diameter, shaft_diameter ×= (g / setpoint)^size_gain
                       anagen_modifier          ×= (g / setpoint)^anagen_gain
                       (each clipped to [0, 1])
        │
        ▼
anagen mean and SD ∝ anagen_modifier (A3 scale bridges) → the follicle's next anagen
```

The four rules are `TRANSITION_RULE` mechanisms (decision D7). They fire, in
dependency order, when a follicle takes latency → anagen. Exposure (T) and
sensitivity (s, r) are separate variables. Systemic concentration alone never
determines a follicle's fate.

## 3. Parameters and their provenance

| Quantity | Value | Source |
|---|---|---|
| `k`, `K`, `n` | 1 | ASSUMPTION (relative scale) |
| `wnt`, `inhibitory_tone` | 1 | ASSUMPTION; Wnt direction from R19 (mouse), inhibitory direction from R4 (mouse) and R10 (human explants) |
| `dkk1_gain`, `tgfb_gain` | 1 | ASSUMPTION; directions from R18 and R17 (human papilla cells in culture) |
| `size_gain`, `anagen_gain` | 1 | ASSUMPTION |
| `setpoint` | g of the threshold follicle (r = 1.25, s = T = 1) | ASSUMPTION: the threshold lies between R15's non-balding (1) and balding (1.5) receptor levels; no data place it |
| receptor, male balding profile | mean 1.5 | R15: 0.06 vs 0.04 fmol/10⁴ cells (cultured papilla cells) |
| receptor, enzyme, occipital profile | 1, 1 | the reference by construction; R16 reports frontal > occipital |
| female frontal profile | receptor 0.9, enzyme 1/3.25 | R16: about 40 % less receptor, 3–3.5 times less 5-alpha-reductase than male frontal (relative to male balding, 1.5) |
| per-follicle spread | log-normal, CV 0.2 for receptor and enzyme | ASSUMPTION: no follicle-level data |
| functional (terminal) follicle | shaft diameter ≥ 0.5 | ASSUMPTION: a definition, not a measurement |
| growth output | mean over follicles of (in anagen) · shaft_diameter² | ASSUMPTION: shaft cross-section as a proxy for fibre output |

Every rule parameter has a `ParameterSource` that says it is an assumption. The
evidence records come from abstracts only. Their bibliographic identity was verified
in Europe PMC by the AI assistant (R15–R19 added; R4 and R10 were already in the
registry). Cell-culture and mouse evidence carries a species-transfer annotation on
the citing binding: direction only, with the magnitude as an assumption parameter.

## 4. Behaviour (2000 follicles, stationary start, seed 4)

Mean follicle diameter, and the fraction of follicles still functional:

| Profile | 5 years | 10 years | 20 years | Functional at 20 years |
|---|---|---|---|---|
| occipital (T = 1) | 0.99 | 0.97 | 0.95 | 0.95 |
| male balding (T = 1) | 0.76 | 0.59 | 0.43 | 0.41 |
| male balding (T = 2) | 0.46 | 0.21 | 0.08 | 0.05 |
| female frontal (T = 1) | 1.00 | 1.00 | 1.00 | 1.00 |

The diameter distribution becomes bimodal. At 20 years in the male balding profile,
the 10th percentile is about 0 and the 90th is 1: some follicles become vellus-like
while others stay terminal, as the follicle-level spread implies.

The female frontal profile does not miniaturize here. With R16's ratios its follicles
sit below the threshold. That is a consequence of the assumed threshold and of using
the male profile as the reference for R16's ratios. It is not a claim about female
pattern hair loss, which this model does not attempt.

## 5. Exit gate

**Emergence.** The model has no per-cycle factor: the only scripted update on a
re-entry is the cycle count. A test checks every follicle's diameter, shaft diameter
and anagen modifier exactly against min(1, g_i/setpoint)^cycles_i. Here g_i is
computed independently from that follicle's own receptor and enzyme values, and
cycles_i is its own number of re-entries.

**Direction of anagen shortening, compared with C2.** These are mean durations of
complete anagen phases that started in each window, in months:

| Profile | Years 0–2 | Years 6–10 |
|---|---|---|
| occipital | 16.3 | 15.7 |
| male balding (T = 1) | 14.3 | 8.2 |
| male balding (T = 2) | 11.3 | 2.7 |

In C2 (R2), the balding subjects 2 and 3 have mean anagen of 5.2 and 6.5 months,
against 16.9 for the non-balding subject 1. The direction matches: elevated androgen
signalling shortens anagen, and the effect grows over the years. Only the direction is
compared. The model is not calibrated to C2, and the magnitudes depend on the assumed
gains and threshold.

Recorded discrepancies:

1. R2's balding subjects also have a **shorter latency** (3.5 and 4.6 against 5.2
   months) and a **slightly longer telogen** (2.1 and 2.2 against 1.8). The model
   changes anagen only.
2. C2 is a cross-section of three men. The model's trajectory is a within-scalp time
   course. Comparing their directions assumes that balding scalp is a later point on
   the same course.

## 6. Sensitivity (the result is a test, not an input)

**Setpoint-reading label (D11, added 2026-12-10).** These sensitivities are computed by
**static parameter overrides** baked in at build, so they are **relative-reading** results
in the sense of D11: perturbing a parameter that also feeds `reference_growth` moves the
miniaturization setpoint along with the signal. This is the correct reading for a
sensitivity of the built model to its own parameters, but it is **not comparable** to
timed-intervention (absolute-reading) results and must never be averaged or quoted side by
side with them unlabeled. The `miniaturization.setpoint` row is the exception — it perturbs
the anchor directly. D11 adopted the absolute reading as the definition of the setpoint;
that does not change these numbers, it labels them.

Sensitivities are local and normalized (d ln Y / d ln p), with step 0.1. Y is the mean
diameter after 10 years in the male balding profile, with 1000 follicles and 3
replicates under common random numbers. The DHT pathway competes with drivers that
have independent sources:

| Rank | Target | S ± SE |
|---|---|---|
| 1 | `miniaturization.setpoint` (regional threshold) | −3.54 ± 0.09 |
| 2 | `papilla_response.wnt` | +2.80 ± 0.08 |
| 3 | `Dermal papilla:receptor` (DHT pathway) | −2.38 ± 0.08 |
| 4 | `papilla_response.inhibitory_tone` | −1.62 ± 0.06 |
| 5 | `receptor_activation.K` (DHT pathway) | +1.26 ± 0.05 |
| 6–8 | testosterone, 5-alpha-reductase, `androgen_conversion.k` (DHT pathway) | −1.22 ± 0.05 each |
| 9–10 | `tgfb_gain`, `dkk1_gain` | −1.22 ± 0.03 each |
| 11 | `size_gain` | −0.30 ± 0.01 |
| 12 | `anagen_gain` | −0.07 ± 0.02 |

Reading the result:

- **The DHT pathway is among the dominant drivers, but it is not the dominant one.**
  Receptor content ranks third. The ligand side ranks sixth to eighth.
- **The two drivers that rank above it are assumptions:** the threshold (setpoint) and
  the Wnt drive. They are where data would most change the model.
- **Testosterone, 5-alpha-reductase and k cannot be told apart.** They enter only as
  the product k·s·T. No observable of this model can separate exposure, conversion
  activity and the rate constant.
- **DKK1 and TGF-β1 gains are equal at the default values.** This is a symmetry of the
  defaults, not a finding.

Sweeps (`sweep`) of testosterone, 5-alpha-reductase and receptor (factors 0.25–3) are
monotone. At a quarter of the reference exposure, susceptible follicles keep their
size, so exposure and sensitivity act separately.

## 7. Limitations

- Androgen signalling acts only at anagen re-entry. There is no within-phase signalling,
  no catagen induction by androgens, and no effect on telogen or latency.
- Testosterone is constant. Ageing, circadian and hormonal changes are not modelled.
  It can be changed by intervention (D3).
- Follicles never grow beyond their starting size (cap at 1). Recovery stops at
  terminal size, so a spread in sensitivity produces slow loss even at the occipital
  site (5 % over 20 years).
- Aromatase (R16) is not modelled. Neither are follicle death or fibrosis: a
  miniaturized follicle is still a follicle, and nothing in the model ends one.
- Receptor and enzyme values per follicle are fixed for life.
- The papilla response is a phenomenological balance, not a pathway model. Wnt, BMP,
  PGD2, DKK1 and TGF-β1 are lumped into two terms.
- Evidence comes from abstracts only. Most of it is from cultured cells (R15, R17, R18)
  or mouse (R4, R19).

## 8. What would change it

- Follicle-level receptor and enzyme data from human scalp would replace the assumed
  CV and threshold.
- Phototrichogram data on how anagen duration and shaft diameter change across cycles
  in the same follicles (the Courtois cohort) would calibrate the gains. Under A7 rules,
  that data would come from the calibration set only.
- Whiting 1993 (terminal-to-vellus ratios in biopsies) is a candidate held-out target.
  It is not yet in `validation-targets.md`. Adding it needs an absolute diameter
  calibration first.

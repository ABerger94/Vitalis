# Sprint A2 validation report — healthy follicle cycle and telogen effluvium

**Status:** simulation output, **not reviewed** (no technical or biological review
record exists for the A2 models). Nothing here is a clinical prediction or a statement
about any intervention's benefit. Generated 2026-12-09 by `scripts/a2_validation.py`
(deterministic, fixed seeds); the numbers below are its output, unedited.

Targets are those frozen in [validation-targets.md](validation-targets.md) before any
simulation was compared with them. Parameters: [follicle-cycle-spec.md](follicle-cycle-spec.md)
§3.2 (R2 subject 1; catagen split and trigger are ASSUMPTIONS).

## 1. Engine checks (exact or statistical oracles)

`tests/scientific/test_unit_populations.py`, tolerances per D5 (3 SE, or KS at
α = 0.001). All pass.

| Check | Oracle | Result |
|---|---|---|
| Stationary phase fractions, at t = 0 and after 5 years | multinomial, p_i = d_i / Σd (latency included) | within 3 SE in every phase |
| Shedding count over 10 years | renewal: mean NT/μ, variance NTσ²/μ³ | within 3 SE |
| Zero-latency textbook cycle (3 y / 2 wk / 3 mo) | 91 / 1 / 8 % | within 3 SE |
| First-anagen durations, censored at 5 years | log-normal truncated at t_end (KS); censored share binomial | pass |
| Catagen and telogen durations | log-normal (KS) | pass |
| Kaplan–Meier under ~40 % censoring | true survival within 3 Greenwood SE at 5 ages | pass |
| Competing constant hazards | P(B) = r1/(r1+r2); sojourn Exp(r1+r2) | pass |
| Log-normal racing a constant hazard (root-finding path) | P = ∫ f_L e^(−rt) dt; sojourn CDF | pass |
| Hazard multiplier switched on mid-sojourn | piecewise survival keeping accumulated hazard (KS) | pass |
| Sustained (`until`) multiplier window | piecewise survival (KS); log shows start and end | pass |
| Per-follicle shedding history | snapshot counts = completed telogen sojourns per follicle | exact |
| Determinism and resume | same seed same hash; resume from every checkpoint (JSON round trip, including inside an active trigger) bit-identical | exact |
| D3 | overlapping sustained interventions rejected; abutting windows and a base change compose as specified | exact |

## 2. Healthy baseline and held-out target T1

### Healthy baseline (100000 follicles, 10 years, seed 20261209)

| Phase | Renewal oracle | Simulated at 10 y | 3 SE |
|---|---|---|---|
| anagen | 0.7066 | 0.7060 | 0.0043 |
| catagen | 0.0209 | 0.0218 | 0.0014 |
| telogen | 0.0539 | 0.0540 | 0.0021 |
| latency | 0.2186 | 0.2182 | 0.0039 |

Shedding: 0.04174 per follicle per month simulated; renewal oracle 0.04179 (1 / mean cycle length of 23.93 months).

**T1 (held-out).** Non-growing (catagen + telogen) share: 7.6% of follicles, 9.7% of follicles holding a hair (latency excluded). T1: 17.8 ± 2.8 %. Difference from the hair-holding share: 2.9 T1 SDs.

### Telogen effluvium (10 replicates x 20000 follicles; trigger x30 on anagen exit for 7 days at day 365; daily observations; seeds 7000-7009)

The baseline reproduces renewal theory (a consistency check of the engine on R2's
parameters, **not** validation: the fractions follow from the calibration data).

**T1 is not reproduced.** The model's non-growing share of hair-holding follicles is
9.7 %, about 2.9 T1 SDs below Friedel's 17.8 ± 2.8 %. This was predicted and recorded in
validation-targets.md before any simulation. Candidate explanations, none tested: T1's
phototrichogram counts non-growing hairs over a measurement interval (a definition that
may include late anagen or catagen hairs this model would count as anagen); R2's single
subject and 1 cm² site may not be representative; R2's mean anagen (16.9 months) is far
below the textbook value. No parameter was changed in response.

## 3. Telogen effluvium and held-out targets H1–H3

| Measure (days from trigger onset unless stated) | Mean ± SE over replicates |
|---|---|
| Excess shedding (% of follicles, first year) | 14.8 ± 0.2 |
| Onset: first day excess > 3 Poisson SE | 23.8 ± 0.5 |
| Peak shedding day | 45.0 ± 1.2 |
| Excess-weighted mean lag over the excess episode | 51.6 ± 0.2 |
| Same, positive excess only over 365 days (first definition; biased up by clipped noise) | 64.2 ± 0.6 |
| Anagen count back within 10 % of its largest deficit | 224.8 ± 3.0 |

Prediction before TE data: catagen + telogen mean 1.79 months = 54.5 days (R2), plus the time to leave anagen within the 7-day trigger.

| Target | Value | End point | Model measure | Model | Difference |
|---|---|---|---|---|---|
| H1 | 68.4 d | hair loss at monthly evaluation | excess-weighted mean lag | 51.6 d | -16.8 d |
| H2 | 64.8 ± 25.6 d | hair-loss complaint | excess-weighted mean lag | 51.6 d | -13.2 d (-0.5 target SD) |
| H3 | 133.5 ± 5.8 d | hair-loss complaint (other causes) | excess-weighted mean lag | 51.6 d | -81.9 d (-14.1 target SD) |

SD of replicate mean lags: 0.51 d

**Delayed shedding emerges from the cycle.** The trigger only raises the anagen-exit
hazard for 7 days; it schedules no shedding. Excess shedding starts about 24 days after
onset, peaks at about 45 days and has an excess-weighted mean lag of about 52 days,
close to R2's catagen + telogen mean (54.5 days), which fixed the timing before any TE
data were seen. The mean lag is slightly shorter than 54.5 days because the trigger also
depletes anagen: fewer follicles leave anagen in the following weeks, so a shedding
deficit begins about one catagen + telogen duration later and overlaps the tail of the
excess.

**Lag-definition note (recorded openly).** The first lag definition weighted only
positive excess over a 365-day window; with daily observations it is biased upward by
Poisson noise far from the peak (64.2 days). It was replaced, after this comparison was
first run, by the unclipped excess over the excess episode (51.6 days); the change moves
the model *away* from H1 and H2, and both values are reported. The trigger strength and
duration (×30 for 7 days) are ASSUMPTIONS: they set the size of the response (about 15 %
of follicles), not its timing.

**Comparison.** The model's shedding lags fall short of the clinical lags:

- **H1** (68.4 days to hair loss at monthly evaluation, about 30-day resolution; n = 30):
  the model's mean lag is 17 days shorter and its peak 23 days shorter. Clinical end
  points (loss noticed at a visit, a complaint) follow the onset of shedding, so a
  positive offset is expected, but its size is not known: H1 is **not contradicted, not
  confirmed**.
- **H2** (64.8 ± 25.6 days to complaint; n = 52, truncated at about 90 days): the model's
  mean lag is 0.5 target SD below. **Consistent** within H2's spread, with the same
  end-point caveat.
- **H3** (133.5 ± 5.8 days to complaint, other causes; n = 40, heterogeneous,
  self-reported trigger timing): **not reproduced** (14 target SD). Either complaint
  follows shedding by months in these patients, their triggers act for longer than a
  week, or the trigger mechanism differs (e.g. a premature telogen entry is not the
  cause). The weak target is recorded, not explained away.

**Recovery is not validated.** The anagen count returns to within 10 % of its largest
deficit about 225 days after onset, but no primary human source for TE recovery is
available (validation-targets.md, open gaps). The exit gate reports TE recovery as
**blocked** on data.

## 4. Uncertainty and provenance

- Every run records seed, model hash, mechanism versions and contract hashes, the
  trigger (target, value, start, end) in its event log, and the review snapshot.
- Healthy fractions: multinomial SE shown. TE measures: mean ± SE over 10 replicates
  of 20 000 follicles. Parameter uncertainty is **not** propagated: R2 gives fitted
  log-normal parameters for one subject without confidence intervals.
- Assumptions: catagen 0.5 ± 0.15 month and the telogen remainder (spec §3.2);
  independence (D4); month = 1/12 Julian year; trigger ×30 for 7 days.

## 5. Open gaps carried to the exit gate

One healthy subject; no human catagen duration; no primary TE peak or recovery data;
four held-out targets instead of five; T1 not reproduced; H3 not reproduced.

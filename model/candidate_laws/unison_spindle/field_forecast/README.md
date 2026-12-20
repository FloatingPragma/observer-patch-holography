# Which changes can another observer predict?

**Home 0 can predict a small part of what six other homes
measure.** Both the electric and the loop instruments confirm
this across 384 Level 2 Unison Spindle preparations. The six
homes together can also predict a change at 0. A separate
test finds a response to an opening choice two corner steps
away with every load transfer held fixed. Three steps remain
unresolved. Loom supplies a matched control. The final law
has not been found.

[Measurements and errors](METHOD.md) · [Results and addresses](study.json)
· [Reproduction](#replay)

## 2a · What the seven homes predict

Home 0 uses its last four reports. It predicts the impulse
over the next four at each of homes 12, 14, 18, 35, 51 and
65. None shares a corner with 0. Each also makes the reverse
forecast from its own four reports. Each home can compute
its forecast locally. The receivers at 0 and 319 compare the
answers after delivery. Both receive identical active records.

The electric answer measures the change in opening average
after subtracting the intervening transfers. The loop answer
sums four impulses from the corner readings. Future transfers
enter only the electric answer. The [local forecast](https://github.com/muellerberndt/universes/blob/33eb4f306ca3cf9fb5b270214e5c09b7ddc2e588/home/PLAN.md)
at 0 also supplies a comparison. The table gives the percentage
reduction in **observed** squared error against predicting zero,
including the detector noise. The intervals give the reduction
in total squared error in the original units. They account
for overlapping windows and shared detector readings.

| Prediction | Electric | Electric interval | Loop | Loop interval |
| --- | ---: | ---: | ---: | ---: |
| 0 to itself | 0.121% | 593 to 767 | 0.309% | 522 to 696 |
| 0 to six homes | 0.037% | 874 to 1,569 | 0.104% | 717 to 1,398 |
| Six homes together to 0 | 0.219% | 870 to 1,587 | 0.482% | 603 to 1,298 |

The 384 starts provide 12 to 961 active reports each.
Of 29,642 forecasts per home, 27,722 have complete answers.
Every start contributes. Each matched pair supplies one field.
The intervals use the conditional detector law at the actual
settings. They do not estimate the variation across new spheres.

**Do the forecasts distinguish two directions?** A fixed line
in the plane of the three contact differences fails for both
meters in all three pooled comparisons. The largest upper
tail for rank at most one is 6.18 × 10⁻²⁰. Reversing the
second forecast component makes both remote comparisons
worse on both detectors. Removing linear contributions of
the earlier gains and receiving homes' closes leaves both
forecast improvements and both directions resolved. That
check uses the delivered records.

* Of twelve directed pairs, eleven improve on zero on both
  meters. The loop result from 14 to 0 misses. **Only 0 to 51**
  resolves two directions on both meters individually.
* On windows with only 11 to 11 transactions at the receiving
  homes, all three forecasts improve on zero. The outward
  comparison leaves the second direction unresolved.
* Starting at index 64 leaves 10,650 windows on 164 starts.
  Home 0 retains its local improvement and two directions,
  also on its quiet subset. Neither remote forecast meets the
  joint gain or two-direction criterion on either selection.
  None of the three comparisons of early and late coefficients
  establishes a decline on both meters.

The rank tests pool preparations. Even a changing line can
give two directions in aggregate. The comparisons cannot
identify a separate field polarization on every sphere.

## 1 · What crosses a gap with all transfers fixed?

Forecasting can exploit shared history. Instead vary the sign
of an opening comparison with even incoming total. The sign
is a natural random input. Either choice gives the same
transactions. Use a collection of these signs to predict
changes at separated receivers. Use only their own loop and
electric readings for the outcomes, with no transfer subtraction.

| Minimum corner steps | Eligible signs | Loop Z | Electric Z |
| ---: | ---: | ---: | ---: |
| 1 | 40,150 | 19.78 | 13.04 |
| 2 | 22,511 | 5.24 | 4.27 |
| 3 | 22,114 | −0.05 | −0.08 |

Z is the signed sum in units of its conditional noise scale.
At two steps the upper bounds are 0.00000110 and 0.000108,
both below 0.0005. The earlier controls show no rejection.
This resolves dependence on the selected signs in aggregate.
It leaves the particular sign, route and first arrival open.

## 2a · Which shifts fit the two receivers?

Keep the same 92 sending contacts used at two steps.
Compare the 69 corners one step away and the 38 corners
two steps away. The respective electric detectors have
72 and 47 contacts internal to those sets. The inner
response clears both sign tests and both earlier controls.

Can the signs change only the strength of a common waveform?
Even with an arbitrary background independent of the selected
signs the loop test rejects this explanation (bound 0.0000272).
The electric test leaves it open (0.00899 against 0.004).
The joint exclusion therefore remains open.

For the actual pooled readings, allow an arbitrary scale
and shift the outer profile by an integer number of reports.
This comparison includes the background. A positive shift
pairs an inner index with a later outer index.

| Detector | Shifts remaining from −4 through 4 | Upper tail for zero shift |
| --- | --- | ---: |
| Loop | −2, 2, 3 | 4.46 × 10⁻¹⁴ |
| Electric | 1, 2, 3, 4 | 0.0000689 |

The common shifts are **two and three reports**. The
electric shift of four narrowly survives at 0.000829
against 0.0008. These tests concern the shape of the
reading. A change of waveform can mimic a delay.

## How fast do the same receivers' hands turn?

Each internal electric contact has two owners. The inner
set supplies 144 homes and the outer set 70, with no home
in both. Follow each hand from its previous measured reset
through the final analyser, crediting the free turns to
the station where the hand waited. Use only the first
eleven reports. The shared fields coincide in both laws.
Their separate hand signs test a constant multiplier of
each law's own pair of free angles. The [rate test](hands.py)
uses learned angles from other preparations as the reference
forecast. It keeps the observed transfers, port action,
resets and binary detector calibration.

| Stations | Signs per law | Spindle multiplier | Loom multiplier |
| --- | ---: | ---: | ---: |
| Inner | 103,355 | 0.98437 to 1.00977 | 0.98632 to 1.03223 |
| Outer | 50,067 | 0.97949 to 1.01368 | 0.97460 to 1.03614 |

These are outer covers rounded outwards on the tested
range from zero to twice the declared rate. All four
include one. Under a constant multiplier within each set,
the outer to inner ratio lies within **0.9700 to 1.0298**
for Spindle and 0.9441 to 1.0505 for Loom at the stated
coverage. They constrain the rate of the calibrated hand
in each group. They leave individual variations, extra
whole turns outside the search and physical duration open.

## 2b · What could distinguish depth?

A driven field on the surface can change strength and shape
between these instruments. A description with depth would
need a separate prediction, for example a return interval
or a focusing change after a measured source change, with
the clock and the detector response calibrated on other
events. The present shifts supply neither a physical speed
nor a third spatial coordinate. The measurements establish
no gravity, stable particle identity or rest mass.

## Replay

The [reservation](PANEL.md) at `3d3949974` precedes generation.
The [forecast](PLAN.md) at `ad7e392ca`, [sign](SIGNS_PLAN.md)
at `86eb8f8bd`, [waveform](SHAPE_PLAN.md) at `ff1e9e37e` and
[clock](CLOCK_PLAN.md) at `0b065d4d4` follow the start of
generation and precede scoring. The scorer at `a1211f06c`
precedes the results. The [earlier 384 pairs](../two_readings/README.md)
informed the field designs and the [earlier hand calibration](../registration/BLIND.md)
provides the reference probabilities. Neither supplies
outcomes for the tests here.

Use a clean checkout of the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the linked revision. Set LDC to that path and use a
fresh directory for generation. The original runs use
Windows, Node 22.14.0, Python 3.13.2, [pinned packages](../../../../requirements.txt)
and one BLAS thread. The generator runs both laws to their
own stop, verifies each replay and writes manifest files.
The study checks the file digests, both deliveries, the
transactions and the identity of the field records before
comparing the scores with [the saved results](study.json).
Use the last two commands alone for existing recordings.

~~~sh
p=model.candidate_laws.unison_spindle.field_forecast
python -B -m "$p.panel" temp/field-forecast "$LDC"
python -B -m "$p.study" temp/field-forecast
lean model/candidate_laws/unison_spindle/field_forecast/Forecast.lean
~~~

Both manifests bind L2-2274093 through L2-2657093 by 1000,
the active reports and receipt hashes at homes 0 and 319.
Their SHA-256 digests are

* Spindle `c032a2b86990faccfa0b0e97c4ca3c47137517aa110a9a6f45f8e85fffabd2e4`
* Loom `e2df26de64c12290a6f325260d359eeb555397bcad57134db8bf90db92491ba8`

Allow 0.0166 for the 166 forecast comparisons, 0.006 for
the twelve sign tests, 0.0264 for the additional inner,
waveform and shift tests and 0.001 for the four clock sets.
The combined allowance is 0.05 by a union bound under the
stated instrument laws.

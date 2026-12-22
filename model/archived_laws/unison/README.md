# Unison

[OPH scorecard](SCORECARD.md) · [Requirements](../../candidate_laws/REQUIREMENTS.md)

**[Unison Arc](round_screen/README.md)** tests a round screen with one additional local comparison. On one fully settled sphere the same two receivers compare a quiet interval, a large measured pulse and five actual round trips. The [two-clock test](round_screen/NEIGHBOURS.md) leaves the physical calibration open. The results below refer to the original meter.

**Observer 0 can predict a restricted class of later readings with a 2+1 wave model while repair is still running.** The new law supplies a coherent comparison mechanism and a clock. The data support a finite long-wave approximation on the supplied two-dimensional surface. They leave a classical description viable. No physical de Sitter reconstruction or proof for every possible observation follows.

[Order, fields and clocks](EVIDENCE.md) · [Law and clock](SPEC.md) · [Forecasts and failures](INTERPRETATION.md) · [Conditional continuum proof](FIELD.md) · [Remaining premises](PREMISES.md)

## Records from actual settlement

All enrolled homes compare their corner memories while they balance loads. Two readings on the same seam decide a spare by their difference and measure the gradient by their mean. The actual load gain kicks the measured memory. One complete pass writes one version per home. The records close at the first agreed load minimum followed by delivery and a seal. Every field reading precedes or belongs to the stopping pass.

| Homes | Seed | Active versions | Observer 0 seal | Last home seal | Shared records |
| ---: | ---: | ---: | ---: | ---: | --- |
| 20 | 1801 | 6 | 12 | 12 | [Initial](records/0/) |
| 80 | 1802 | 61 | 73 | 73 | [Initial](records/1/) |
| 320 | 1803 | 65 | 89 | 87 | [Initial](records/2/) |
| 1,280 | 1804 | 220 | 268 | 264 | [Exploratory](records/3/) |
| 1,280 | 2804 | 98 | 146 | 142 | [Repeat](records/repeat/) |
| 1,280 | 3804 | 167 | 215 | 211 | [Prospective](records/prospective/) |

**Clock.** The added private hand applies a fixed modular phase at every committed transition. Its reading is triggered by an actual local transfer, then reset. No hand signal is needed to make a wave. Repeating the original first four preparations with this instrument left every load and pointer byte unchanged. On seed 3804, receiver 0 pools the addresses of 5,988 consecutive X or Y readings to estimate 0.511 ± 0.014 radians per write, against π/6 specified. Over 6,869 longer gaps, the fitted phase gives Brier loss 0.147, compared with 0.378 stopped and 0.410 for three specified pulses per write. The estimate uses atan2 of minus the mean Y and mean X with a first-order sampling error, conditional on the trigger schedule. One write per phase is distinguished within those alternatives. Phase winding, the chosen reference and absolute physical duration need separate information. [Clock and packet checks](versions.json)

**Forecast.** On seed 3804 the program wrote 89 predictions during the first simulation. It had every origin's data through 47 versions earlier. Of 81 answered predictions eight writes ahead, mean squared error for the 27 long-wave projections was 14.30, compared with 17.63 for zero, 18.75 for a constant and 17.34 for reversed rates. The other eight targets never occurred. Improvement on the three raw local reports was only 0.64%. The [forecast file](issued.json) retains all three large runs. The [first amplitude estimator](INTERPRETATION.md#three-different-comparisons) lost to zero. The smallest histories do not resolve the full comparison.

**Scope.** The [passive record fit](PASSIVE.md) tests the dispersion and coupling. The [centered fluctuation test](COVARIANCE.md) shows one low result and a follow-up near the prediction. The [proof](FIELD.md) concerns a specified class of smooth effective measurements with detector and action calibration under refinement. The apparatus, full enrollment and equilateral surface are supplied. A raw load journal lacks the wave readings. The [earlier paired patches](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime_v2/PAIRED.md) are a separate construction.

## How much of a history does the wave model cover?

The [joint record bound](RECORD_LAW.md) covers every decision on the first eight nonconstant modes over 32 active writes on each of the three 1,280-home allocation paths. The maximum difference in event probability is at most 0.033 under the specified detector and [surface calibration](SURFACE.md), including the numerical spectral allowance. The bound concerns 768 recorded numbers jointly. It becomes uninformative for all 27 modes over the longest histories. The comparison is conditional on the supplied calibration and uses previously inspected records.

## Further checks on the same construction

* [Five-level hand](ports/README.md) and [sharp operations](ports/INTEGRATION.md). The five-level implementation has an exact two-level compression on the baseline programs. Extra preparations distinguish its twelve port directions.
* [Finite memory](capacity/README.md). A finite instrument approximates the complete binned field history on the specified domain. An undersized implementation fails.
* [Opening variance and maximum randomness](randomness/README.md). The six histories together distinguish the nominal thermal preparation from cold and hot controls even after binning. The smallest alone favors the hotter control. The entropy proof specifies the required opportunity and energy constraints.
* [Current conservation](channels/WARD.md). Two portions of the active record distinguish the sign of the spatial current in the joint comparison.
* [Two channels](channels/README.md). The lowest frequencies disagree on finite spheres. The [conditional limit](channels/LIMIT.md) gives predictions of a free 3+1 field for fixed smooth comparisons under growing resolution and a long filter.
* [Diamond and clock comparisons](diamonds/README.md). The [gain check](diamonds/GAIN.md) constrains the conversion from rate to displacement. The archived comparisons do not independently select a de Sitter geometry.

## Reproduce

From the repository root using Python with NumPy, SciPy and pytest. The first two commands simulate the preparations and write receipts. The others can be run on the saved records alone.

```sh
python -m model.candidate_laws.unison.candidate
python -m model.candidate_laws.unison.issued
python -m model.candidate_laws.unison.observer
python -m model.candidate_laws.unison.reader
python -m model.candidate_laws.unison.passive
python -m model.candidate_laws.unison.modular
python -m model.candidate_laws.unison.continuum
python -m model.candidate_laws.unison.covariance
python -m model.candidate_laws.unison.covariance --available
python -m model.candidate_laws.unison.record_law
python -m model.candidate_laws.unison.enclosure
python -m pytest -q model/archived_laws/unison
```

The [observer reader](observer.py) rebuilds data solely from received packets and checks both copies, active commitments and final local seals. The [online reader](issued.py) receives only arrived payloads during the simulation. The forecast never calls the sampler for future data. Retain the raw records for exact checks. Floating-point linear algebra, eigenspace bases and archive bytes can differ across platforms.

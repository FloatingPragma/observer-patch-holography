# Which edge moves?

On the [stationary comparison](../README.md), a receiver at 429 or 9 can
record an **earlier rise and a later fall** of the same pulse. After
correcting the gain, both edges move later and both bearings turn inward.
The interval between them still grows.

[Six optical records](../readings.json) · [Clock counts and comparisons](readings.json) ·
[Replay](measure.py) · [Independent calibration](test_front.py)

## Two local events

Use the same fully enrolled Level 4 apparatus and the same high and low
exchange work as the stationary comparison. The unperturbed c2 pulse
sets the rising threshold to its central value one sample before its first
positive maximum. The two source preparations share that threshold.
Start the receiver's commissioned hand at the first central signal above
$10^{-7}$ and stop at the first sample above the threshold. These rules
are a retrospective control on the original records.

For one turn from 9 to 429 the threshold is 0.0320232883091. Both pulses
start at mark 6. The higher-work pulse trips the receiver at 13 and the
lower at 14. Fresh binary readings on 773–781 bound the respective hand
intervals to [6.99291, 7.00770] and [7.99368, 8.00847] radians. The
[original falling threshold](../measure.py) gives the opposite order,
at 16 and 15. Both orderings hold in both directions for all three
launches. The reverse receiver uses 5–13. The two thresholds differ.
The hand measures local intervals **within** the received pulse.

## One level on both edges

At each of seven channels interpolate linearly at half the first peak.
Use either the same blank peak for both work settings or each channel's
own measured peak. The latter cancels arbitrary constant positive gain.
Read the lag at the centre. Read the turn of the first angular harmonic
of the six surrounding crossing times. Positive inward change means a
larger cosine relative to the inward direction from the source pilot.
The face 0 pilot gives the same signs.

| Single turn from 9 to 429, higher minus lower work | Lag in sample spacings | Turn | Direction |
|---|---:|---:|---|
| Blank half height, rising | −0.00023207 | −0.011931° | Outward |
| Blank half height, falling | +0.00184155 | +0.035514° | Inward |
| Own half height, rising | +0.00106243 | +0.024890° | Inward |
| Own half height, falling | +0.00143837 | +0.024646° | Inward |

All six records have these lag and inward or outward signs. Under gain
correction the half-height width grows by more than 0.00037 sample
spacings in every case. A translated copy of the interpolated waveform
with a constant gain preserves this width. The fractional lags are
features of calculated magnetic means. The binary hand resolves the
whole-mark intervals above. It does not resolve the fractional lags.
Field sampling noise is outside this comparison.

## Independent assessment of OW-27

**Keep local Partial.** The signed energy comparison predicts a
gain-independent timing change and an inward turn on this instrument.
[OpenWave](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md)
allows [other routes to the readings](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690).
Pulse distortion alone cannot exclude a metric contribution. The
identified response begins after the direct front and is explained by
exchange at a contact. To identify a gravitational delay one still needs
a common propagation geometry from the source records predicting both a
bearing and a calibrated time comparison. A useful test would predict a
held echo on a second path where the direct pulse returns before a new
signal can travel via the contact.

Run from RER with the research Python environment and adjacent Collider checkout.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.front
python -B -m "$m.measure" --verify
python -B -m pytest -p no:cacheprovider -q model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/front
~~~

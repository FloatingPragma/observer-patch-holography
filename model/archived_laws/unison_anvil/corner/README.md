# Predicting a landing after three bends

In **Unison Anvil corner** the two sides of a contact
compare pressure directions using the cyclic order of
their ports. In [Unison Anvil coherent](../interference/README.md)
they compare port numbers. These are experimental laws.
Each runs once with the Spindle hand and once with the
Loom hand for each booking and steering setting. Spindle
remains the reference law and Loom its control. The final
law remains open.

## 1 · Substrate

The [plan](PLAN.md) separates the exploratory bookings
from four fresh ones. The [law](law.py) changes the
transport of the comparison at a crossing. It leaves
the recoil, voltage, capture, emission and two clock
rules alone. The older two-bend measurements set four
direction comparisons. The [derivation](THEORY.md)
bounds the third reading for every remaining twist.

A [finite memory](local.py) makes the same sign choices
using only the sequence of left and right bends and
returns. Its 48 states are necessary for the sign over
arbitrary words. Reproducing the entire record also uses
the original flight, accumulated guide time and readout
convention. This alternative limits what the experiment
can establish about spatial transport.

## 2a · Observer measurements and effective quantum fields

Fit on the steering-disabled corner runs with the Spindle
hand at Level 1 seed 63192 and Level 2 seed 97193. Of 85
bend pairs, 20 follow earlier independent pressure
calibrations at both homes. Keep all 85 for the forecast.
The [interval fit](fit.py) retains possible assignments
of the beam powers separately. No third turn or landing
sets the four comparisons.

The [reader](forecast.py) predicts the response from three
reported bends and the opening probe. It combines that
forecast with the first bend's clock comparison and the
last guide's opening conditions. Both alternative impacts
must be resolvable before the next mark. A second weight
uses pressure and work without the clock phases. The
questions concern withheld fields of delivered reports.
The reader needs the ordinary pilot and the next opening
voltage. It cannot issue this forecast at the first bend.

The [source split](../../unison_aperture/THEORY.md)
sets the weight at √3/4 with the Spindle hand and 1/2
with Loom. Neither the agreement of the scales nor the
choice of steering identifies an electron. Spin,
exchange, a common proper clock for independent devices
and a laboratory scale remain open.

### Which forecasts separated the rules?

On four fresh bookings the learned comparisons cover all
2,560 eligible two-bend taps and all 1,693 three-bend taps
of the corner law. Of those, 1,196 pairs and 634 triples
follow the pressure calibrations at the homes involved.
The coherent rule's label comparison covers all its own
eligible taps. The [counts and manifest digests](results.json)
include both intersections and exclusions.

| Corner hand and steering | Three bends | Eligible flights | Right landing, pressure, power and time | Also reweighed | All three homes calibrated beforehand and reweighed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Spindle on | 423 | 238 | 238 | 237 | 76 |
| Loom on | 419 | 220 | 220 | 220 | 58 |
| Spindle off | 432 | 227 | 227 | 226 | 122 |
| Loom off | 419 | 191 | 191 | 191 | 73 |

With steering on, 161 triples lacked two resolvable
alternative impacts, 110 were crowded, 109 had active
controls, three ended and one lacked a clock reading.
Of 458 issued forecasts, 330 go to the far home. Matching
port numbers misses 45 landings on each hand. Ignoring
steering misses 54 with Spindle and 59 with Loom. In the
disabled arm the ordinary pilot gets all 418. Applying
steering anyway misses 81 and 56 respectively. The two
missing second weights are unresolved at the precision
cut. Counts describe overlapping observations.

In the older coherent law, matching port numbers instead
gets all 501 eligible landings with steering on. Applying
the corner calibration to those reports misses 52 on
Spindle and 58 on Loom. For the new law the finite memory
reproduced all 16 releases, including the journals,
record arrays and both receivers' receipts.

For example, on Level 2 seed 127193 with Spindle and
steering on, a negative carrier turns at 307, 306 and
318 at their respective marks 1579, 1618 and 1570.
All three have earlier pressure calibrations. The
first phases give a weight of 0.432993 to 0.433036.
The predicted third scalar is −0.719 to −0.689.
Both rivals predict onward motion. The carrier returns
to 318 at its mark 1572 as the calibration predicts.
The measured pressure is 1.657908, power 1.713522
and duration 0.563440. The second weighing gives
0.432903 to 0.433085.

## 2b · Emergent consensus universe

Home 0 and home 79 at Level 1 or home 319 at Level 2
receive the records separately. Match both endpoints in
local echo order. Check that the charge and energy
accounts close, including any storage and release. A
short run can end before a challenge from 0 arrives.
At Level 1 seed 127192 this happened at home 52. The
initial reader required every such receipt. The corrected
check requires every receipt due by the last local mark
and requires the later ones to be absent. The bookings,
measurement cuts and forecasts are unchanged.

If one common rotation describes the two pairs of
orthogonal analyzers, their fitted determinant bounds
the cosine between outward normals. The 85 passages
place that cosine between −1 and −0.99298. This
interpretation requires identifying the analyzers with
pressure directions. The [separate check](contact.py)
conditions on one contact at a time without pooling its
neighbors. Neither inference fixes curvature away from
the measured guides.

With steering on, none of 193 repeatedly observed
corner contacts excludes opposing normals. In the
coherent law 118 of 298 exclude them. Requiring prior
calibrations at both ends leaves zero of 84 and 54 of
125 respectively. The disabled controls give zero of
266 and 111 of 314 without that restriction. These are
counts of contacts within runs. The two laws can expose
different contacts. In just 30 of the 193 active corner
cases the separate determinant bound by itself forces
an obtuse angle. Most contacts leave more freedom than
the pooled fit.

## Replay

Follow the [parent setup](../README.md#replay) with a
fresh directory `output` and the specified Collider source
`ldc`. Keep one thread for numerical comparisons. Run
from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
module=model.candidate_laws.unison_anvil.corner
python -B -W error -m "$module.law" "$output/old" "$ldc" pilot
python -B -W error -m "$module.calibrate" "$output/old" "$output/calibration.json"
python -B -W error -m "$module.release" "$output/new" "$ldc"
python -B -W error -m "$module.assess" "$output/old" "$output/new" "$output/events.json"
python -B -W error -m "$module.summary" "$output/events.json"
python -B -W error -m "$module.local" "$output/new"
```

The Collider runs the ternary service. Python runs the
hand and instrument and replays the full release. Each
ternary pass is also checked in a second legal order.
The assessment verifies the files and both delivery
receipts. It names homes and local
marks in the event file. The summary recounts outcomes
from those events. The last command tests the alternative
memory against the full corner records and both receipts.

Keep runs with different manifest hashes separate.
On macOS arm64 with Python 3.13.7 and NumPy 2.3.5,
steering gives 454 eligible flights in 862 triples.
All 454 forecasts agree with the landing, pressure,
power and time. The second weighing resolves on 453
and agrees on each. Matching port numbers misses 93.
The finite memory reproduces all 16 corner releases.
The SHA-256 of the summary output on that build is
`5859fd73b7ec4f0bf7fd5c7a50e081ff160f102323eb0d169226d8e79b2b004c`.

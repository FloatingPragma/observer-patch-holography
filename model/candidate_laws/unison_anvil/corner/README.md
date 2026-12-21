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
hand and instrument and checks the full replay using
reverse legal service. The assessment verifies the files
and both delivery receipts. It names homes and local
marks in the event file. The summary recounts outcomes
from those events. The last command tests the alternative
memory against the full corner records and both receipts.

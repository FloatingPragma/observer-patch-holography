# Can a carried phase change where a charge lands?

**Yes, on Unison Anvil coherent.** Home 0 and the last
home each use the crossing reports and two clocks to
predict where a charge will land, its pressure on
arrival and the power delivered to the entrance. A
second weighing uses electric work at that end. With
steering, the two weights agree on all 194 resolved
predictions. Only 11 reach the far end. The other 183
come back. These are guided charges in an experimental
law. The final law remains open.

**Does this identify a spin-half particle?** A classical
orientation register with 48 settings gives the same
records, including the clock comparisons. The turns
are internal to the apparatus. Spatial spin, exchange,
an electron identification and a laboratory mass scale
remain open.

## 1 · Substrate

The [ordinary release rule](../README.md) already has
two probes that follow the same clock. Give just one
a comparison of the incoming and outgoing pressure
channels. At the next free turn use the difference
between two interference outputs to choose the beam.
This changes which way the charge moves and what work
it exchanges with the electric field. Neither the
power at creation nor the clock couplings change.

The [derivation](THEORY.md) gives the operation, how
to read its phase from a history of meetings and why
a finite table can replace the orientation part of
the dynamics. On a capture, all comparisons on that
charge end. An emission starts new probes.

The [full releases](manifests.json) use the Spindle
and Loom hands separately. Unison Spindle remains the
reference law of OPH. These runs use the Collider's
ternary repair and Python for the hand, field, probes
and delivery. They are new experiments on the same
bookings. The six pilot settings use Level 1 seed
63192 and Level 2 seed 97193. On Level 2 seeds 99193,
100193 and 101193 run just the single comparison at
each crossing (`native`) and the same comparison
with steering disabled (`blind`). This gives 36
settled runs in all. No external particle data enter.

### Does the order of the comparisons matter?

On the pilots, run the same comparison four times
at each crossing (`circle`) and eight times
(`double`). Also use two half turns in each of two
planes, alternating (`alternate`) or in consecutive
pairs (`grouped`). The two orders have the same
multiplicity of every operation.

On the first and third settings the entire records
match one another. On the second and fourth they
match one another and the lab readings of the parent
release rule. This is the predicted sign difference
between the two orders. The relative sign can
change the direction of the electric current.
Reversing both signs together has no effect.

## 2a · Observer measurements and effective quantum fields

### What can the homes predict with the interference taps hidden?

Use the records delivered to home 0 and independently
to the last home, 79 or 319. Order reports at each
address by its own echo marks. Keep contacts with one
interior charge and the other contacts clear at both
ends. Exclude active brake or hold settings. Allow
0.5001 millionths of rounding per real reading.

The [reader](reader.py) uses the possible orientations
from earlier landings with the probe readings hidden. Give
it the previous power, difference, charge and share,
the next opening voltage and the pilot for the ordinary
turn. Predict the next endpoint hit or the signed
current when the charge stays between homes. Require
distinct resolved predictions for the two choices
of output. Then check the taps and the actual response.
The reference tap must have unit visibility. The
test tap can be dimmer. Check both components of
their relative signal within the rounding intervals.
Each line pools the three test bookings on one hand.

| Setting | Sign unresolved | Zero difference | Negative overlap | Distinct forecasts there | Match with steering | Match without |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Spindle, steering | 1,703 | 788 | 289 | 128 | 128 | 0 |
| Loom, steering | 1,541 | 699 | 321 | 140 | 140 | 0 |
| Spindle, blind | 2,507 | 580 | 366 | 227 | 0 | 227 |
| Loom, blind | 2,135 | 690 | 339 | 233 | 0 | 233 |

For positive overlap the usual output is expected
on either setting. All 2,570 resolved checks with
steering and 2,386 without it match. In the 268
negative overlap tests with steering, 202 forecasts
distinguish opposite landing homes. Three tests
resolve the full negative identity on the carried
basis. One full turn of a chosen analyzer can give
that identity. The history need not consist of
identical turns.

### Can one weigh the charge on the following leg?

The [second test](balance.py) starts at a single
resolved crossing and hides both beam powers and
pressures. Require all compatible histories to give
negative phase overlap. Use two clock advances on
that crossing to weigh the charge. The outgoing
transfer, its duration and its two voltages now
predict the launch power and pressure. Give the
reader the same opening settings as before. Require
predictions of landings at opposite ends before
the next mark, each with pressure and power widths
at most 0.02. The two tests can reuse a crossing.

| Setting | Timed | Forecasts | Correct end, pressure, power and duration | Far end | Resolved weight from work | Agrees with clocks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Spindle, steering | 161 | 101 | 101 | 6 | 101 | 101 |
| Loom, steering | 149 | 93 | 93 | 5 | 93 | 93 |
| Spindle, blind | 253 | 186 | 186 | 175 | 184 | 184 |
| Loom, blind | 240 | 169 | 169 | 161 | 169 | 169 |

The comparison changes the subsequent paths. Counts
between settings are not paired trials. Repeated
encounters are not independent samples. The two
mechanical abstentions stay in the forecast count.

## 2b · Emergent consensus universe

### One negative charge from 113 through 124 to 127

With the Spindle hand, Level 2 seed 99193, home
124 records the passage at mark 1087. The manifest
SHA-256 is
`e750cb37cebd6295d7ad5500f985205ba853d2e0fbbbeb3615eff1b8ca8ad0ef`.
Home 127 receives the charge at its mark 1099.
The numbers on those two clocks cannot be subtracted.

* The first phase advances by 0.039390 to 0.039400
  radians in magnitude. The second gives 0.181949
  to 0.181958. The piecewise guide time gives
  0.181947 to 0.181969. The ratio of the two phases
  with the clock calibration gives a weight between
  0.432963 and 0.433077.
* Interference predicts a landing at 127. Ignoring
  the phase predicts a return to 124. The predicted
  pressure at 127 is 2.01155 to 2.01384 and the
  power is 2.05779 to 2.05971. The entrance records
  2.012736 and 2.058788.
* Using the earlier pressure 2.196459, the arrival
  pressure and the voltages 0.260771 and −0.654137,
  home 127 obtains a weight between 0.432910 and
  0.433126 without either clock.

The weight is in model units. Its prediction comes
from the chosen source split. These comparisons
use the same contact apparatus. They establish
neither a common spatial interpretation of the
analyzers nor proper time for independent devices.

## Replay

Follow the [parent setup](../README.md#replay) with
a fresh output directory. Compare every input
manifest digest printed by the reader with the
[originals](manifests.json). Keep a different digest
as a separate experiment.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
module=model.candidate_laws.unison_anvil.interference
python -B -W error -m "$module.law" "$output" "$ldc"
python -B -W error -m "$module.reader" "$output"
python -B -W error -m "$module.table" "$output/pilot" "$output/test0" "$output/test1" "$output/test2"
```

The [law](law.py) compares its projection calculation
with a cross product on the Python replay. The
[table](table.py) instead replaces the probe dynamics
by one summed guide time and an integer orientation.
It compares the complete journals, pass and version
arrays and both receiver commitments. On each pilot
it compares the two pairs of settings. In the reports
delivered to home 0 it checks for opposite currents
on the same contact at the same local mark. It replays
the parent release rule to compare lab readings.
The reader matches the brakes and both clock taps
at the two ends of every contact and checks the
parent energy and charge accounts. Each output JSON
gives the counts and example addresses for one group
of bookings.

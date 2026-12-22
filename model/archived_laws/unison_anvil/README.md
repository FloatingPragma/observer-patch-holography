# Weighing one charge from the recoil of a finite instrument

On Unison Anvil, home 0 sees a negative charge come
from 64 and leave toward 3. Its local mark is 1051.
Two pressure differences give a weight of **0.432987
to 0.433040**. Two total powers alone give **0.433003
to 0.433024**. The charge's two clocks give **0.432995
to 0.433029**. The clocks and journey also agree on
the elapsed time along the guide.

These measurements concern the mobile signal produced by
a strict repair in this experimental law. The [source
split](../unison_aperture/THEORY.md) fixes the invariant
at √3/4 with the Spindle hand and 1/2 with Loom. There
is no measurement of spin or exchange to identify an
electron. The scale is in model units. Spindle remains
the reference law and Loom its control. The final law
remains open.

## 1 · Substrate

[Rail](../unison_rail/JUNCTION.md) deflects a charge
without paying for recoil. Anvil adds a finite instrument
at each home. The charge has to pay the change in its
power. An exit that cannot pay is closed. The home then
keeps the incoming charge and its energy. The [derivation](THEORY.md)
gives the test, the release threshold and the pressure
bound that limits repeated use of an isolated instrument.

Run three rules separately. In each, compare the three
independent response channels with the planar control.
Use the Spindle and Loom hands on each setting.

* **Isolated.** Keep all pressure and captures at the home.
* **Linked.** Also let both ends of a contact exchange
  pressure at each existing appointment.
* **Release.** Also let stored energy pay for emission
  on a later pass. Captures keep just a count and a net
  charge alongside the energy and pressure. The new
  signal starts fresh clocks.

Every row below comes from complete settlements on Level 2
with seeds 99193, 100193 and 101193 unless marked as a
pilot. A home can appear in more than one release.
The [manifest digests](manifests.json) distinguish the
preparations. All measurements use the records delivered
to homes 0 and 319, with 79 in place of 319 at Level 1.
The second receiver checks agreement on the same reports.

### What changes in the delivered record?

The [law](law.py) keeps Rail's 102 columns, including
the echo mark, the mobile charge and the two probes.
On each of the three contacts it adds the following
totals in the order shown.

| Rule adding the readings | Contact readings |
| --- | --- |
| Isolated | Incoming difference and power, outgoing difference and power, departures, captures, exit proposals |
| Linked | Also impulse and work with the partner |
| Release | Also signed emission, emitted difference and power |

The final two columns give the number and net charge
held at the home. No charge identifier travels in these
reports. [The balance check](ledger.py) starts with
the unmarked opening report, before the first echo.
Discarding it loses the first conversions. It checks
mobile and stored counts and charge against current.
On every contact it matches the brake settings and
both clock readings at the two ends. It also checks
the pressure exchanges and the energy account.

The contact account includes the change in electric
half square during transport, the unit conversion
cost, and all powers entering and leaving both homes.
There is one extra term. On Loom a charge born at rest
can change the contact that holds its report without
moving from the home. Omitting these changes failed
16 of 4,440 balances on the Level 1 release pilot with
three channels. Infer the integer moves from changes
in occupied shares less recorded transfers, conversions
and crossings. Check they cancel at the home before
assigning half a unit of power to each such charge.
Spindle admits no such change in the recorded runs.

All real readings allow 0.5001 millionths of rounding.
For energy allow up to eight rounded powers and both
voltage errors, with another 0.00001 millionths for
arithmetic. The balance covers the mobile service.
The other stock and loop kicks, construction of the
instruments and cost of retaining records still need
their own accounts.

### Does charge keep moving?

Each line follows 250 converted units. Mobile means
still carried on a contact at consent. A stationary
occupant of a contact counts as mobile. The last
column separately counts actual arrivals over the
last three local spans at each home.

| Rule | Setting | Hand | Mobile at close | All arrivals | Late arrivals |
| --- | --- | --- | ---: | ---: | ---: |
| Isolated | Three | Spindle | 8 | 1,098 | 2 |
| Isolated | Planar | Spindle | 10 | 2,282 | 9 |
| Isolated | Three | Loom | 6 | 1,023 | 3 |
| Isolated | Planar | Loom | 15 | 1,943 | 23 |
| Linked | Three | Spindle | 21 | 2,761 | 29 |
| Linked | Planar | Spindle | 11 | 2,154 | 18 |
| Linked | Three | Loom | 17 | 2,439 | 15 |
| Linked | Planar | Loom | 8 | 1,880 | 4 |
| Release | Three | Spindle | 108 | 6,921 | 174 |
| Release | Planar | Spindle | 156 | 9,767 | 268 |
| Release | Three | Loom | 107 | 6,435 | 193 |
| Release | Planar | Loom | 146 | 9,163 | 237 |

## 2a · Observer measurements and effective quantum fields

### Two scales and a clock comparison

Calibrate each isolated apparatus on the Level 1
seed 63192 and Level 2 seed 97193 pilots. Use the
intersection of instrument weight and angle intervals
from homes with a resolved later forecast, irrespective
of its outcome. Keep each hand and setting separate.
Using this calibration at other homes assumes the
same apparatus. Take the first arrival at each
test home when there is one arrival and one exit.

The opening example is on seed 100193 with the
Spindle hand and three channels. The [two scales](weigh.py)
give the following readings.

| Measurement | Readings used |
| --- | --- |
| Pressure differences | 0.610542 entering and 0.314746 leaving |
| Total powers | 0.748506 entering and 0.535318 leaving |
| Clock ratio | Twice the first advance divided by the second |
| Two straight pieces | Sum of √(duration²−transfer²) on each side |

The second advance lies between 0.632322 and 0.632331.
The pieces give 0.632324 to 0.632331. Substituting
the planar pressure calibration gives a weight between
0.925150 and 0.925254, incompatible with the clocks.

For the clock check require one interior occupant on
arrival and one after departure, with each occupied
share at least ten millionths from either endpoint.
Require one piece on each of the two contacts, no
new conversion there and at least 0.0001 for both
durations and both transfer magnitudes. Check equal
polarity, complementary durations and the [two
phase increments](../unison_aperture/watch/THEORY.md).
The two sensors use different operations on the same
signal. Agreement is a consistency test.

| Setting | Hand | First single exits | Pressure weights | Power weights | Pressure and clocks agree | Opposite calibration agrees |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Three | Spindle | 499 | 499 | 499 | 350/350 | 0/350 |
| Three | Loom | 498 | 498 | 498 | 437/437 | 0/437 |
| Planar | Spindle | 723 | 723 | 0 | 562/562 | 0/29 |
| Planar | Loom | 695 | 695 | 0 | 610/610 | 0/61 |

All 997 paired weights overlap. All 787 timed
three-channel cases also agree with the power scale.
The other 210 lack a resolved clock comparison. On
the planar control the product bound never resolves
a power weight. Count only positive weights with
width at most 0.02. The opposite calibration column
uses only cases where it gives a resolved pressure
weight and the clock comparison is available.

### Can a home predict what the instrument does next?

[Infer its initial weight and three mutual cosines](pressure.py)
from the earliest resolved four-reading comparison at
the same home. Use no other calibration, target label
or prescribed angle. Stop the analysis at the first
capture. After calibration, take the next single
incident charge. Expose the earlier records, partner
impulses and work, incoming difference and power and
the contact offered by the switch. Withhold the
capture decision and outgoing readings.

An offer counts even when the bounds leave the outcome
undecided. Score a forecast only when it forces capture
or when the outgoing difference is positive with width
at most 0.02. On passage check both this difference and
the outgoing power. This tests the local collision with
the measured switch choice. It does not predict which
charge will arrive or which exit will be offered.

| Rule | Setting | Hand | Calibrated homes | Offers | Passage forecasts | Capture forecasts |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Isolated | Three | Spindle | 5 | 4 | 2 | 2 |
| Isolated | Planar | Spindle | 122 | 78 | 55 | 16 |
| Isolated | Three | Loom | 0 | 0 | 0 | 0 |
| Isolated | Planar | Loom | 91 | 47 | 36 | 10 |
| Linked | Three | Spindle | 444 | 293 | 184 | 26 |
| Linked | Planar | Spindle | 933 | 587 | 267 | 56 |
| Linked | Three | Loom | 425 | 271 | 173 | 31 |
| Linked | Planar | Loom | 931 | 581 | 294 | 81 |
| Release | Three | Spindle | 607 | 503 | 280 | 43 |
| Release | Planar | Spindle | 932 | 846 | 355 | 92 |
| Release | Three | Loom | 623 | 518 | 298 | 44 |
| Release | Planar | Loom | 931 | 823 | 386 | 129 |

All issued forecasts match. For example, on release
with three channels the two hands together give 1,021
offers. There are 578 passage forecasts, 87 capture
forecasts and 356 abstentions. In all three-channel
calibrations the determinant bound requires three
independent responses. Every planar control leaves
a zero determinant possible. This identifies the
apparatus within the fixed response model.

### What can the same home weigh without a fresh instrument?

On the release rule, use the same test encounter.
Keep single departures. Hide the incoming and outgoing
powers as well as both clocks. Use only the earlier
local calibration, the partner exchanges up to the
impact and the two differences p and y.

The [reader](moving.py) knows the stored power E and
the projections of the accumulated pressure A s on
both channels. With d = p u + y v the change in
squared body momentum is

    D = ‖d‖² + 2 (A s)·d.

Replace the fresh work by D / (√(E²+D)+E) in the
[pressure weighing](THEORY.md). Require a definite
sign of work and a positive weight with width at
most 0.02. Compare both predicted powers with the
meters. Where isolation exposes the two clocks,
check the phase ratio and guide interval as before.
As a control forget the previous pressure and work
and reuse the fresh instrument calculation.

| Setting | Hand | Single exits | Resolved weights | Timed agreement | Reset agrees |
| --- | --- | ---: | ---: | ---: | ---: |
| Three | Spindle | 453 | 115 | 85/85 | 0/38 |
| Three | Loom | 471 | 125 | 111/111 | 0/49 |
| Planar | Spindle | 746 | 140 | 104/104 | 0/77 |
| Planar | Loom | 693 | 181 | 155/155 | 0/120 |

All resolved weights pass both power checks. The
reset column counts only timed cases where the
control gives a resolved weight.

For example, on seed 99193 with the Spindle hand
and three channels, home 74 reads 0.593464 entering
and 0.330238 leaving at mark 1243. The negative
charge weighs 0.430310 to 0.435768 by recoil. Its
two clocks give 0.432999 to 0.433027. The reset
control gives 0.344523 to 0.345998. Previous
exchanges at this home matter.

## 2b · Emergent consensus universe

The [five-home comparison](RINGS.md) checks whether
the local directions can all be spatial bearings in
one flat chart. Each test setting has 36 possible
rings across the three bookings. With release, the
three-channel setting gives all five readings on
seven rings with the Spindle hand and five with
Loom. The planar setting gives 33 and 29. Every
complete ring excludes straight connections in
Euclidean three-space at the measured echo lengths.
The measurements still allow the curved ring
examples and an internal response with no spatial
interpretation.

The experiments leave a sharper distinction between
charge and identity. The count survives a capture.
An emission can restore traffic but cannot say which
of two earlier charges came back. A theory with a
different exchange phase could reproduce the same
powers and counts. Establishing an electron would
require a comparison that sees that phase, a test of
spin against spatial rotation and an independent
scale.

The [interference experiment](interference/README.md)
changes one of the two probes at each successful
crossing and lets their comparison steer the charge.
The next landing tests a relative phase. A finite
orientation register reproduces those readings.

The [corner experiment](corner/README.md) asks whether
two earlier comparisons predict a landing after a third
bend. In [Unison Anvil transverse](transverse/README.md)
two other homes can then weigh the charge from recoil
alone. Both use experimental rules. Their response
directions admit a local memory explanation.

## Replay

From the repository root set `output` to a new directory.
Use Python 3.13 and NumPy 2.3.5 for comparison with the
original Windows [manifest hashes](manifests.json).
Set `ldc` to a clean Large Defect Collider checkout at
[5e1371f8](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
Use the [build and replay instructions](../unison_rail/README.md#replay).
The Collider runs the ternary service. The hand, field,
instruments, delivery and analysis run in Python.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for mode in isolated linked release
do
  python -B -W error -m model.candidate_laws.unison_anvil.law "$output" "$ldc" "$mode"
  python -B -W error -m model.candidate_laws.unison_anvil.study "$output" "$mode"
  python -B -W error -m model.candidate_laws.unison_anvil.rings "$output/$mode" "$mode"
done
python -B -W error -m model.candidate_laws.unison_anvil.moving "$output/release"
```

Each rule has separate pilot and test manifests, with
two instruments at each booking. The [release procedure](../unison_return_field/replay.py)
checks the full home, pass and version files and each
receiver commitment. A different digest gives a fresh
experiment. The [study](study.py) prints the SHA-256
of each input manifest for comparison. Each rule gets
`readings.json`, with home addresses, marks and the
resolved forecasts. Each panel gets `rings.json` and
the release panels also get `moving.json`.

A Python replay checks the Collider transfers and
reconstructs the lab records. It verifies the electrical
gain by inversion, the clock exponential by series,
elastic recoil by a convex solve and the partner exchange
by reversing the normal differences in their common
rest frame. The replays share the booking and law.
They do not add independent observations.

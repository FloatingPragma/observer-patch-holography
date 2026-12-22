# Do both clocks put a returning charge back at the same place?

**The simplest fixed-home geometry fails.** On Unison
Aperture, a home detects a charge leaving and returning.
At home 195, either clock makes the shortest possible
inertial middle leg more than twice as long as both
remaining legs could cover together. Even an unknown
constant clock rate per journey cannot repair this
example. The final law remains open.

The test concerns a proposed interpretation of the
[two clocks](README.md). Their ratio still predicts
the electric response. Whether their common interval
is a proper time in a shared geometry is a separate
question.

## 1 · Substrate

Use the same releases and [manifest digests](manifests.json).
There is no new repair. This is a retrospective test.
One home suffices. Read four consecutive marks with
the local echo separation. Require a crossing through
the home, then one whole piece on the outgoing contact,
then a crossing through the same home in reverse along
that contact.

The [reader](return_bounds.py) requires exactly one
occupant across the three ports at each mark. The first
crossing uses one arriving and one departing piece.
The next comparison has just one piece and no arrival.
The final crossing has one returning piece and one
departure. Exclude new conversions, vanishing transfers,
ambiguous shares and additional uses of any port.
The [track conditions](../MEASURE.md) and the absence
of extra pieces link the four readings. Check the same
charge sign against current, voltage and the signed
share of the home. No simulator label, position or
geometry enters the selection.

## 2a · Observer measurements and effective quantum fields

On the aligned Spindle setting of Level 2 seed 99193,
home 195 receives a negative charge from 193. It moves
onto the contact with 192, returns to 195 and leaves
toward 194. The table gives positive angle advances
over each **whole** span. Duration and share refer only
to the portion on the contact with 192.

| Marks of 195 | Duration | Signed share | First angle | Second angle |
| --- | ---: | ---: | ---: | ---: |
| 1250 to 1252 | 0.002781 | 0.002337 | 0.015770 | 0.072837 |
| 1252 to 1254 | 1 | 0.120071 | 0.014713 | 0.067958 |
| 1254 to 1256 | 0.122691 | −0.122408 | 0.014556 | 0.067235 |

The signed shares sum to zero. A path drawn with the
share as its only coordinate returns successfully.
The clocks impose a different test.

Compute each advance from the chord of the two received
phasors and check its direction. Each complex reading
is within 0.71 millionths of a unit phasor. The chord
changes by at most twice that. On the observed branch
below 1.01 in chord length the derivative of twice the
arcsine of half the chord is below 1.2. Allow 4.3
millionths of a radian on the unrounded calculation.
The [clock bounds](THEORY.md) exclude extra turns.
Allow 1.01 millionths on the sum of the two partial
durations. The middle piece uses one whole local span.

## 2b · Emergent consensus universe

### Which assumptions fail together?

Suppose the two crossings mark visits to the same
fixed place in the home's chart. Use the local service
as chart duration, with the speed limit set to one.
Suppose one clock has a fixed rate C per proper unit
throughout this trip. For the middle span only, take
the charge to move inertially. Its endpoint distance D
then satisfies D² = 1−τ² where τ is its proper duration.
Assume distances obey the triangle inequality and
travel on the two outer pieces cannot exceed their
durations. No spatial dimension, bearings, conversion
from share to range or global time origin is needed.

Write a, b and c for the three observed advances of
this clock. Since a whole span has proper duration at
most one, C ≥ max(a,b,c). The middle span lies entirely
on the contact. If the two outer pieces have total
duration T, the triangle inequality requires

    1 − (b / max(a,b,c))² ≤ D² ≤ T².

In the example T is below 0.125474. Even using the
largest permitted middle angle and the smallest
permitted first angle gives D above 0.358 on each
clock. The two contradictions use separate calibrations.
No distribution of an outer span's angle between
contacts can fix either one.

### Could the charge simply change speed?

Use the supplied stationary calibration of one radian
per span for the second meter. If speed v varies in
the middle span, the proper duration obeys

    τ = ∫ √(1−v²) dt ≥ ∫ (1−v) dt = 1 − path length.

Thus the middle path at home 195 must have length above
0.932 even though its endpoints are at most 0.125474
apart. A straight path without reversal still fails.
Even a bent path whose velocity stays within 82 degrees
of a single direction would project more than 0.125474
along that direction. This last bound uses the fixed
rate. The unknown-rate test above assumes an inertial
middle span.

### How frequent is the obstruction?

Homes 0 and 319 each recover the same counts from the
Level 2 deliveries. Both brake settings enter. The
first two columns count four-mark windows with the
specified arrival pattern and those passing the full
isolation check. The next columns count exclusions
among clean returns. Do not add them together.

| Hand | Windows | Clean returns | Inertial at unit rate | Straight without reversal at unit rate | Inertial at any constant rate on both clocks |
| --- | ---: | ---: | ---: | ---: | ---: |
| Spindle | 3,151 | 373 | 175 | 127 | 7 |
| Loom | 3,165 | 349 | 156 | 115 | 3 |

This local comparison includes seed 101193. Its
incomplete ranging still prevents the separate
[flight analysis](README.md). Its four-mark returns
need only the reporting home's own echoes. Two of
the seven Spindle exclusions at unknown rate occur
on this seed. The Level 1 pilot gives three clean
returns on Spindle and nine on Loom, with no exclusion
at unknown rate. Passing a bound leaves the geometry
undecided. The counts reuse signals and histories.

The observations leave open a curved or reversing
path inside a piece, a moving or extended receiving
region, a different conversion of local marks to
duration, or a clock responding to an internal motion.
Identifying a port encounter with spatial coincidence
needs an independent ranging test.

### Can the same instruments measure an interval along the contact?

Yes, if the transverse response can be internal. Write
Lᵢ = √(tᵢ²−xᵢ²) for the interval on one piece of the
guide. This definition uses a unit speed in transferred
share per local span. It agrees with the speed of the
one-hop echo between the endpoints. Interpolation
between endpoints is a choice. The two clocks read
something different from this interval in general.

Let Dᵢ be the difference of the two received fringe
intensities on this piece. Write φ and θ for the
magnitudes of the first and second phase advances
over the whole span. The [fringe rule](../law.py) and
the [probe identities](THEORY.md) give

    Dᵢ = B Lᵢ,     θ = (M/B) Σ Lᵢ,     2φ = M θ.

Here B is twice the geometric mean of the two arm
powers. Reciprocal gains and row exchange preserve it.
There is no hand turn between the two pieces of a
crossing. Hence the same B applies to both. Eliminate
both B and M to get

    Lᵢ = Dᵢ θ / √(2φ Σ Dⱼ).

The inverse takes only the fringes and the two advances.
It uses neither the weight nor an analyzer reading.
Use outward interval arithmetic with 0.5001 millionths
per fringe intensity, transfer or partial duration.
Allow one millionth on the comparison transfer.
The two clocks share inputs with the fringe comparison.

Test this reading three ways after selecting the returns.

1. With only the middle span, infer the magnitude of
   its transfer as √(1−L²). Replacing L by the raw
   second advance misses 373 of 373 Spindle readings
   and 348 of 349 Loom readings.
2. With the two outer spans, subtract the magnitude
   of the outward transfer from that of the return.
   For each use √(t²−L²) with the measured partial
   duration. This gives the signed middle transfer.
3. Also hide both partial durations. The other contact
   at each crossing has a measured transfer y and a
   reconstructed interval J. Use 1−√(y²+J²) for the
   time left on the contact of interest.

| Hand | Returns | Middle magnitude resolved | Signed from outer spans resolved | Signed without fine timer resolved |
| --- | ---: | ---: | ---: | ---: |
| Spindle | 373 | 364 | 373 | 373 |
| Loom | 349 | 342 | 349 | 347 |

All intervals overlap the readings. Resolved here
means width at most 0.01. With the fine timer all
signs resolve. Without it one Loom interval still
admits both signs. The middle angle increment and
middle fringe readings stay out of both outer
calculations. Event selection uses the full record,
including a check that shares close. The outer spans
also include a later observation. This is recovery of
a masked reading, not a forecast or an independent
test of closure.

At home 195 the raw second angle would give a middle
transfer of about 0.997688. The recovered interval
along the contact is 0.99256 to 0.99298. It gives a
magnitude between 0.11829 and 0.12175. The two outer
spans without fine timing give a signed transfer
between 0.11998 and 0.12015. The home reads 0.120071.

This calculation supplies a time along one guide.
It does not identify a shared three-dimensional
trajectory or make either uncorrected clock universal.

## Replay

After [regenerating the two-clock releases](README.md#replay),
run the following command.

```sh
python -B -W error -m model.candidate_laws.unison_aperture.watch.return_bounds "$output"
```

Each panel gets `triangles.json` with the counts and
the strongest joint exclusion at unknown rate on
each release where one exists. The [tests](test_returns.py)
compare the local chord calculation with the two-ended
track reader and phase quotients.

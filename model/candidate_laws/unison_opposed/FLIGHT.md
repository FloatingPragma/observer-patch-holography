# Can the receivers recognize the same wave later?

**The receivers can distinguish two conserved signals on the Spindle
arm of opposed triplets. Neither stays compact on these releases.**
On each pure signal three different ways of timing the moving power
agree through as many as 100 transfers. A quarter turn of one entry
at launch breaks that agreement without changing the launch powers.

This experiment adds instruments to the [charged rule](law.py).
The final law remains open. The Spindle and Loom arms use their
own hand turns, the same bookings and separate deliveries.

## 1 · Substrate

The [calculation](CHANNELS.md) gives two signs preserved by every
link history. Launch a common reading on the three ports of each
home. Use either the opening load less one or a single unit at home
0 with silence elsewhere. Divide by √2 for the right triplet. Multiply
that triplet by +1, −1 or i to obtain the left. The first two launches
are pure signs. The last has half the power in each sign.

The [instrument](flight.py) records four powers per port, the
input determinant magnitude, the compared right triplet CR,
the left triplet and the incoming link phases. Each real component
rounds to 10⁻⁶. Six passive waves start at the first adjacent echo.
Their final overlaps with the active wave give six quadratures per
home rounded to 10⁻⁸. They contribute no electric current. All arms
run to settlement with electric reaction from the active wave.

## 2a · Observer measurements and effective quantum fields

### Which sign predicts later exit powers?

Keep the first CR display and the entrance phases of the subsequent
contacts. Propagate both signs without any further wave samples.
Use only home 0's exit powers over the first half of the transfers,
rounded down in number, to reject a sign. Test the surviving
prediction over the remaining transfers at homes at least two
adjacent spans from home 0. The split and the concentration test
are subsequent analyses. The incoming phases are observed inputs
throughout. This is a prediction of withheld readings on the
given history, not a forecast of the field from its opening.

* Spindle. Each of the 12 fully surveyed pure launches selects
  one sign at home 0. All **357,696** distant port sums agree
  with that sign. The other sign fails on 356,928 sums and at
  least once at every tested distant home. On each of six mixed
  controls both pure hypotheses fail at home 0 and at every
  tested distant home.
* Loom. Both signs remain possible at every comparison, even
  on the six mixed controls. With no turn the predicted powers
  coincide. An observer with both triplet samples can still
  separate their signed sums.

With both triplet samples the [reader](sectors.py) also checks
each step and the conservation of each sign separately. On each
hand it checks 2,174,400 complex component predictions. A silent
component counts as a prediction. No comparison exceeds its
digit allowance. None of these counts is a sample size for
independent trials.

### Which duration follows the wave?

The [phase probes](PROBES.md) travel with the wave and compare
their phases with it at reception. No accumulated interval is
sent. Each setting adds a small rotation of either sign. One
setting makes a common comparison on both columns of the link.
One compares them separately. One can align their combined
signal. In exact linear response the common and combined
settings attain the [two extremes](BOUNDS.md) over unitary
resolutions of the columns.

Here are the terminal readings on the L2 81193 single launch
after 100 transfers on the Spindle arm. The unit is half an
adjacent echo round trip under the declared service.

| Launch | Common | Separate | Combined |
| --- | ---: | ---: | ---: |
| Plus | 84.392 | 84.392 | 84.392 |
| Minus | 84.120 | 84.120 | 84.120 |
| Mixed | 73.415 | 84.358 | 89.715 |

Allow 0.044 per displayed value for finite differences, arithmetic
and rounding. The measured controller can reduce each optimum
by less than 0.007 more here. All three response intervals
overlap on all 860 pure prefixes on each hand. They have no
common point on any of the 430 mixed prefixes on each hand.
Each response agrees with its own separate prediction from
the powers and the determinant within the stated errors.
Prefixes reuse earlier transfers. These are averages weighted
by the power present at each link. Timing an unresolved aggregate
does not assign a duration to a single particle.

## 2b · Emergent consensus universe

Homes 0 and 79 on Level 1 or 0 and 319 on Level 2 read the
same reports through independent deliveries. The [echo
comparison](MEASUREMENTS.md) must finish for every pair of
homes before using the joint readings. Each booking supplies
six releases per hand.

| Panel | Level | Seed | Closes | Transfers compared |
| --- | ---: | ---: | ---: | ---: |
| sectors | 1 | 63192 | 37 | 35 |
| sectors | 2 | 81193 | 102 | 100 |
| fresh | 1 | 84192 | 18 | Ranging incomplete |
| fresh | 2 | 85193 | 82 | 80 |

### Can a localized body carry that reading?

At each display sum the exit powers over both triplets at each
home. The local comparison preserves this sum. Find the smallest
echo ball containing half the total, then nine tenths. Try **every
center**, allowing a different center at each display. For each
home extend the six readings by their digit errors before taking
sums and minimizing. The two bounds agree at the final readings
below. These radii use the declared echo service.

| Single Spindle launch | Diameter | Half, plus and minus | Nine tenths, plus and minus |
| --- | ---: | ---: | ---: |
| L1 63192 | 11 | 5 and 5 | 8 and 8 |
| L2 81193 | 23 | 10 and 10 | 16 and 17 |
| L2 85193 | 23 | 10 and 9 | 16 and 16 |

Throughout the latter half on both L2 bookings, even a moving
center needs at least eight spans to hold half the power of
either pure launch. This excludes compact transport of most
of the opening unit at smaller radii. It permits a smaller
component or a distributed excitation.

The [stationarity tests](CHANNELS.md) use the measured transports
alone. All 18 surveyed Spindle histories and all 18 Loom histories
separate every directed port over the full record. A stationary
second moment on those links must give uniform power. On Spindle,
1,107 of 1,200 overlapping windows of six transfers also exclude
any fixed triplet profile even with independent phase turns
at each home. The remaining windows are unresolved by this
test. Across each complete history every link is excluded
somewhere. The five increment test needs nonzero mixing and
does not apply on Loom.

The sign is a field label. Neither sign denotes spin or electric
charge sign. The experiment has no three dimensional trajectory,
physical proper time, electron assignment or absolute mass scale.

## Replay

Use the [same Collider and numerical build](MEASUREMENTS.md#replay).
The [four manifest hashes](manifests.json) identify the original
panels by hand. Keep each replay in its own destination.

~~~sh
p=model.candidate_laws.unison_opposed
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B -W error -m "$p.flight" "$output" "$collider"
python -B -W error -m "$p.sectors" "$output"
python -B -W error -m pytest -q model/candidate_laws/unison_opposed
~~~

The [generator](flight.py) checks the Collider against the Python
repair with reversed disjoint exchanges. It also checks the probe
exponential by a separate series and the common optimum by a
determinant identity. The [reader](sectors.py) verifies the files,
receipts and receiver agreement before saving observations.
A different manifest identifies a different replay.

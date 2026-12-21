# Unison Counterflow

**Can the electric work that moves a signal also tell a home
how fast its clock should run?** On this guide, yes. A receiver
can weigh the signal at a crossing without looking at its
clock, powers or time spent on either side. That weight predicts
the phase the receiver will see on other trips. The taps that
prepare the signal help set its weight. This experiment supplies
neither an electron nor a mass in physical units.

Counterflow is a candidate with added instruments on the Spindle
and Loom repairs. The readings belong to Counterflow. The final
law remains open.

## 1 · Substrate

In [Duplex](../unison_duplex/ELECTRIC.md) the electric field
can lose energy at consecutive moves while the signal keeps
its internal profile. Here two opposing flows exchange work
with the same electric meter that pushes them. One gains
what the other loses per unit transferred. The [local
rule](THEORY.md) conserves their product. It also accounts
for the electric cost of that particular exchange.

One packet starts on the first contact of home 0. Its
preparation sets a charge and two incident powers. An equal
opposite charge stays behind. The guide, uniform service,
central voltage taps, clock and precision are supplied. The
ternary repair determines when the history ends. The packet
does not extend it.

## 2a · Observer measurements and effective quantum fields

### Weigh the packet at home 12

Read the balanced positive launch on Level 1, seed 63192.
At marks 1009 and 1011 home 12 sees the occupied pair
change from 16 and 12 to 12 and 15. Two marks here span
one calibrated interval. On the Spindle hand, 0.496319
leaves home 16 and 0.292331 arrives at home 15. The
cumulative work at the opening, crossing and close is
about 0.165885, 0.213078 and 0.650228 in units of half
the squared central voltage.

The [inverse calculation](WEIGH.md) first excludes a turn
and then finds the weights consistent with that one span.
Keep these outward bounds from the first qualifying
crossing on each hand for all subsequent forecasts.

| Hand | Weight from work and whole marks | Energy in a separate resting launch |
| --- | ---: | ---: |
| Spindle | 0.374982 to 0.375018 | 0.375 |
| Loom | 0.499978 to 0.500021 | 0.5 |

The bounds allow for meter rounding. They are not sampling
errors. A [second weighing](node.py) uses the durations on
either side but dispenses with the balanced start. It gives
0.374919 to 0.375093 and 0.499833 to 0.500192 respectively
on the first usable positive crossings.

### Does the weight predict another transfer?

Use a change of occupied pair and the next two **opening**
voltages. Withhold the transfers, closing voltages, powers
and phase for that next span. The [forecast](forecast.py)
must identify the next home, both shares and closing voltages,
the energy and the phase. It abstains if the direction,
crossing or absence of a reversal is uncertain. This tests
the response to a measured drive. It cannot forecast the
drive itself.

These are the fresh balanced launches of both charge signs
on Level 2 in the challenge panel. The procedure and weights
were fixed before these releases. Seeds 99193 and 100193
complete their ranging. Seed 101193 stops with 46 readings
and contributes no forecast.

| Hand | Pair changes with another span | Direction known | Forecasts | Matched all readings | Wrong weight misses both share and phase |
| --- | ---: | ---: | ---: | ---: | ---: |
| Spindle | 330 | 225 | 157 | 157 | 154 |
| Loom | 305 | 220 | 146 | 146 | 143 |

Each forecast resolves a positive arrival to a width below
0.007 of the unit. The other hand's weight leaves three
forecasts open on each hand. In 77 Spindle departures the
packet returns work and in 80 it takes work. At home 51
between marks 1208 and 1209 on seed 99193, the positive
release predicts 0.407637 to 0.407853 at home 49. The
record gives 0.407745.

The earlier Level 2 seeds 96193 and 97193 were development
data for that procedure. They gave 110 matches from 162
changes on Spindle and 94 from 146 on Loom. A [different
test](predict.py), fixed before those releases, takes the
incoming transfer and its duration as given. Including
the moving positive launch, it predicts 240 departures
in 354 marked Spindle spans and 218 in 354 on Loom. All
match. Two of the Spindle bounds are at least 0.01 wide.
These tests share observations.

## 2b · Emergent consensus universe

### Compare a round trip with staying at home

Use the neutral preparations. The clock reports a phase.
Read each increment on its principal branch and divide by
the measured resting rate. Shifts by whole turns remain
possible without a bandwidth limit. Speed is transferred
share per adjacent echo span.

| Spindle hand | Speed | Energy | Radians per span | Carried spans per home span |
| --- | ---: | ---: | ---: | ---: |
| At rest | 0 | 0.375 | 0.375 | 1 |
| First moving launch | 0.8 | 0.625 | 0.225 | 0.6 |
| Second moving launch | 0.6 | 0.46875 | 0.3 | 0.8 |

The values are the predictions admitted at meter resolution.
On Level 1 seed 63192 home 12 records the same occupied
pair and shares at marks 1009 and 1059. That gives 25 home
spans against 15 carried. The second moving launch tests a
new speed in both directions. All 704 measured increments
across the four complete challenge bookings agree and exclude
the resting rate. On Level 2 seed 99193 home 48 reads marks
1033 and 1433 at equal shares on the same pair. The home
counts 200 spans and the moving clock gives about 160.
Reversing the preparation gives the same comparison at
home 0. The Loom preparations all stay at rest in these
neutral tests. With no displacement the voltage change
alone leaves all three charge assignments tied.

### Can a moving clock keep that calibration under pressure?

Across the eight complete charged challenge releases per
hand, 638 of 876 Spindle spans and 666 of 876 Loom spans
have one paid segment per visited edge. The [voltage
correction](WEIGH.md) recovers the home span on every
one of them. The elapsed bounds are less than 0.00012
wide. In 117 and 185 cases respectively, the endpoint
phasors suffice for the angle. The rest need extra local
angle readings. Using the resting rate alone misses the
home span in 623 and 652 cases. The finer timers and
transfers predict the final phase with the correction.
Omitting it misses 616 and 651 phases.

### What keeps these results from identifying a particle?

The [port rule](law.py) confines the motion exactly. Write
a directed pair as (i, j) and the turn as s. Crossing j
replaces that triple by (j, k, −s), where k lies s ports
from i at j. Crossing back steps −s ports from k and
recovers i and the original turn. Thus a forward step is
a permutation of the finite triples and a backward step
its inverse. Any field history keeps the packet on the same
orbit. Changing the voltage cannot steer it off this guide.

Also, multiplying both incident powers by a positive factor
multiplies the weight by that factor at unchanged initial
speed and charge. The allowed taps deliberately preserve
the product for this comparison. The rule has no process
that selects that product through formation or scattering.
There is one packet and no exchange experiment. Its charge
response leaves spin and statistics open. Agreement on
the guide supplies neither free motion in three dimensions
nor a proper clock shared by different kinds of matter.

## Replay

The [bookings](law.py) give all 150 releases and the
[manifest SHA-256 values](manifests.json) identify the
originals. The original and replay use Python 3.13,
NumPy 2.3.5 and one OpenBLAS and OpenMP thread each.
Use an empty output path and a clean Large Defect Collider
checkout at `5e1371f8276a9b01989c3dbc855c178da660f31d`.
The [Collider service](../unison_loom/circuit_work/release.py)
runs the ternary step. The field, gate and recording run
in Python. Each release compares the full result with a
Python replay that also checks the gain and echo routes.
Homes 0 and the last home (19, 79 or 319) separately read
the same settled history. Their agreement counts once.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.unison_counterflow
python -B -W error -m "$p.law" "$output" "$collider"
python -B -W error -m "$p.read" "$output"
python -B -W error -m pytest -q model/candidate_laws/unison_counterflow
```

The reader writes `observations.json` in each panel. The
first four panels use six preparations per hand. The
challenge panel adds two new neutral preparations and one
charged preparation on each booking, plus balanced positive
and negative launches on the three fresh seeds. The Loom
moving and balanced taps coincide. Repeated settings,
nearby spans and reports from different receivers are
not independent samples.

| Panel | Bookings with full ranging | Bookings with incomplete ranging |
| --- | --- | --- |
| pilot | L1 63192 | L0 60191 |
| live | L2 81193, 93193 | None |
| new | None | L1 94192, L2 95193 |
| more | L2 96193, 97193 | L2 98193 |
| challenge | L1 63192 and L2 97193, 99193, 100193 | L2 101193 |

A short delivery retains its length only. The reader checks
the manifests and reports differences from the original
digests. Numerical builds can differ. The [tests](test_counterflow.py)
use limits on measured values and check that removing the
finer timing and power channels leaves the whole span weighing
unchanged.

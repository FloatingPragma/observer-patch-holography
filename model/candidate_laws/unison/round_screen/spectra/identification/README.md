# Can a field tell two observers how long a clock waited?

Home 0 and the last home on each Unison Arc sphere compare their
[delivered records](../../receive.py). They can learn how the corner
readings respond to each other on one settlement. On all 15 other
settlements that rule predicts the next rate better than repeating
the last rate. At longer waits they can also compare two clock readings
made from separate groups of detectors.

The [load reports](../../../CHARGE_MODES.md) have a separate
limit on persistent oscillation. A [comparison at home 10](CHARGE_ORBIT.md)
shows which returns a different transfer rule would produce.
With the load words hidden, the receivers [reconstruct a charge
track](CHARGE_IDENTITY.md) over 2,465 moves and compare its
electric sign in two separate windows.

These comparisons concern active records of [Unison Arc](../../README.md).
Spindle is the reference law.
The final law has not been found.

The [pair counts](INVENTORY.md) test whether the opening loads
and their disappearance can be read at a common equilibrium
price. The test uses the same unforced deliveries.
In [697 matched pairs of arrivals](HOLDING.md) on level 4,
the receiving home's wait predicts opposite signs. The records
allow a common waiting rate on vacancies, singles and doubles.

The [single-home comparison](DRIFT.md) reads the drift inside each
measurement and tests a clock that integrates field changes. The
[interval test](INTERVAL.md) compares the private hand with the
pin reading, allowing the proposed clock any placement and gain.
The [restoring comparison](RESTORING.md) separates a change in rate
from a change in position. The uniform response turns more slowly
at level 4 than at levels 2 and 3 in units of the private hand.
The [signal test](FLIGHT.md) uses the separate pulse preparation.
It bounds the angular range of every first crest directly from the
private clock reports on those same histories.

A separate [calculation on the law](IMPULSE.md) subtracts the rates
of a quiet run from those of a pulse run with the same noise. The
result supplies a response calibration on each level. Given that
calibration, [material transfers and detector fluctuations](UNITS.md)
separately constrain the step. On level 3, home 0 can
[locate a reply](RANGING.md) among 1,920 edges using its own record
and compare its clock with the responding home.

With separate settlements the observers can [set both scales](STANDARDS.md)
including calibration uncertainty. They can also [read the replies](SINGLE.md)
from one complete calibration launch. A short calibration gives
false returns in all four trials. The [force comparison](RESONANCE.md)
finds a restoring response consistent with the pin alone on all six
reserved launches at levels 2 to 4.

On [eight new Collider settlements](BEARINGS.md) three homes
identify six launch directions and date undated segments from
their own local rates. The directions span three axes on a surface.
The records leave physical depth open.

On [twelve further settlements](TURNS.md), a resolved moving
interference pattern fails the proper clock comparison on three
rings under a shared pulse delay. Reversal and a separate pair of
stations give the same exclusion.

On the [five exchanges with home 15](BUDGET.md), the first
and last return dates bound a proposed conversion of private
clock readings to expansion time. The bound depends on which
signal sets the shortest light travel time.

## 1 · What enters the comparison

Use all 20 complete spheres of the [no-pulse preparation](../quiet.py).
Each home makes three contacts per active write. Home 0 compares with
home 19, 79, 319, 1279 or 5119 at levels 0 through 4 respectively.
The [archive reader](archive.py) checks both release manifests, binds
the no-pulse load journal to the published run and checks all three
input files. The two receivers check the overlapping copies, the load
rule, the stop and their distinct seals. They agree on the active digest.
Count each shared report once. Only the no-pulse readings enter the
two tests below.
No subtraction of a matched pulse or reconstruction of private variables
enters either reader.

On each sphere size use the first preparation in the [campaign](../campaign.py)
for calibration. Its seed is 1801 plus the level. Reserve the other
three entire settlements for the comparisons below. The calibration
transfers by corner and side addresses. This is a retrospective split of
a public archive. Active counts align the origin records after delivery.
An online observer would also need time to receive them.

## 2a · A rule learned from the drift predicts the next change of rate

The [reader](response.py) takes the opening mean of the two comparisons
on each side and subtracts it from the closing reading. Fit this change
by least squares to the two endpoint rates in that write. Each row of
$C$ has these two fitted entries. At the corners fit the change of the
pin, a separate local position reading, to the rate with one common
slope $a$. Both fits go through zero.

The test uses the same coefficients in the opposite direction. Start
with corner rates $y$, closing side readings $z$ and closing pins $u$.
Advance the forecast by

$$
 y' = y-C^T z-a u + b C^T f,\qquad
 z'=z+C y',\qquad u'=u+a y'.
$$

In the blind forecast set $f=0$. No intermediate readings enter.
A second comparison supplies the signed transfers $f$ recorded in
each intervening write, including the target write. Fit $b$ once on
the calibration run by projecting $y'-y+C^T z+a u$ onto $C^T f$.
This second test asks whether knowing the repair helps explain the
response. It cannot predict the transfers themselves.

The transpose and signs are hypotheses from the [three strokes](../../../candidate.py).
The two adjacent half kicks act on the same position. In the exact
drift and kick terms let $B$ be the weighted side difference, $m$ the
[pin coefficient](../../law.py) and $h$ the step. Substitution gives
$C=hB$, $a=hm$ and $b=1/h$. The reader receives none of these values.
The meters add noise to both regression axes and the dynamics. Thus the
fits are predictive slopes with possible bias. Agreement cannot establish
the exact coefficients or a unique microscopic law.

Compare mean squared error over all corners at the end of intervals
of length 1, 8 or 32 active writes. Start at the first closing report,
restart at each endpoint and omit an incomplete tail. Retain all short
records with their interval counts. Each entry below counts settlements
where the named forecast has strictly smaller error than its alternative.

| Forecast and alternative | 1 | 8 | 32 |
| --- | ---: | ---: | ---: |
| Blind versus repeating the rate | 15/15 | 9/9 | 9/9 |
| Blind versus a common slope on every side | 11/15 | 9/9 | 9/9 |
| With transfers versus blind | 14/15 | 9/9 | 7/9 |
| With transfers versus reversed gain | 15/15 | 9/9 | 9/9 |
| With transfers versus a common slope and its own gain | 11/15 | 9/9 | 8/9 |
| With transfers versus dropping the pin after fitting | 7/15 | 9/9 | 9/9 |

The common slope multiplies the difference of the two rates in
increasing corner order. On level 4 the blind 32-write error spans
3.51% to 4.97% of the error from repeating the rate. On level 2
it spans 84% to 92%. These are comparisons of finite histories.
Intervals share endpoints and detector readings are correlated.
The pin is part of the law. This test gives no separate evidence of
a particle threshold.

## 2a · Hide the interval between two sign readings

Each home has a private [hand](../../../SPEC.md). A transfer triggers
a sign read and reset. Keep intervals between successive sign reads
at that home, excluding delivery and seals. Test waits of 2 to 12
active writes. Count adjacent pairs and longer waits separately.
An interval is eligible by its recorded length. The reader receives
no length, intermediate reports, hand signs or transfer history.

Divide the corners into equal groups by the difference in graph
distances to the first and last home triangles, breaking ties by
corner ID. Cut every crossing side. The two groups share the training
run and sample one field. Their test instruments use disjoint columns.
Each [clock reader](clock.py) starts from its group's first rates,
closing readings and pins. It predicts 1 to 12 steps without input.
Compare the vector of final rates to each predicted vector by the
cosine of their angle. Choose the largest cosine, taking the earliest
in a tie. Count each pair of matched boundary indices once for this
test. Multiple homes can read their own signs on the same pair.

| Level | Distinct pairs | Exact in first group | Exact in second group | Sign intervals exact in both |
| --- | ---: | ---: | ---: | ---: |
| 0 | 5 | 2 | 1 | 0/10 |
| 1 | 17 | 11 | 13 | 39/53 |
| 2 | 1,208 | 1,044 | 919 | 1,932/2,547 |
| 3 | 4,352 | 4,351 | 4,352 | 13,809/13,815 |
| 4 | 26,046 | 26,046 | 26,046 | 110,129/110,129 |

On the training run take the mean signs $X,Y$ after adjacent reads
on even and odd homes. Use $\theta=\operatorname{atan2}(-Y,X)$.
For a waiting estimate $g$ and home parity $j$, the forecast probability
of a plus sign is

$$
 [1+0.99\cos(g\theta+j\pi/2)]/2.
$$

The cosine and axes come from the hand design. The factor 0.99 keeps
the log score finite. The calibration at level 0 has only five signs
per axis and even the sign of its fitted angle differs from the others.
Use the same calibration for a comparison given the true count.

The [scores](readings.json) give the squared probability error and the
log likelihood advantage over the best constant probability per home
fitted to the test signs. Both groups beat this latter comparison on
all six level 3 and 4 tests. The smallest advantage is 197 natural log
units. Neither group does so consistently at level 2. At level 4 both
forecasts have the same squared error as the count reader, 0.1241 to
0.1259 across runs. Exact interval recovery does not predict every
random sign.

A finite error check applies under a specified null. Condition on the
training data, transfer triggers and field records. Suppose the selected
test signs are independent with a constant probability per home. For a
fixed reader its likelihood divided by the maximum constant likelihood
is no greater than the ratio to the true null likelihood. Summing the
latter ratio against the null gives at most one, since the forecast
probabilities multiply to a normalized law. Thus a log advantage of at
least $s$ has probability at most $e^{-s}$ under that null. This argument
requires fresh sign draws under the null. The archive comparison is
exploratory. It gives no independence between the two clock estimates
or between overlapping field intervals.

## 2a · How many detectors does this clock use?

An [independent calculation](windows.py) removes all hand triggers.
For each start that admits 32 more writes, give each wait from 1 to 32
once, in permuted order. Classify each endpoint separately. Eliminate
the predicted closing readings after the first step to obtain

$$
 y_{k+1}=(2-a^2)y_k-y_{k-1}-C^T C y_k .
$$

This follows by subtracting consecutive blind rate steps.
The [tests](test_identification.py) compare both implementations and
check that erasing intermediate records leaves the answer unchanged.

Within each half, keep the receiving triangle, then include corners
at most two or four side contacts away, then use the whole half.
Keep only sides internal to the selected set. As a control, shift the
final rates cyclically by one place in corner ID order. This preserves
the readings and their norm while changing the addresses.

| Level | Decisions per footprint | Triangle | Two contacts | Four contacts | Half | Half with shifted addresses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 12,544 | 415 | 2,181 | 3,179 | 4,754 | 250 |
| 3 | 35,648 | 949 | 6,186 | 13,932 | 34,819 | 316 |
| 4 | 270,080 | 7,261 | 47,598 | 124,253 | 270,080 | 1,914 |

Entries count exact decisions, two per endpoint pair. At levels 0
and 1 no test interval covers the full range. The [counts](windows.json)
give results for each wait and origin, including misses by one.
At level 4 the two groups of 1,281 corners each recover every wait.
With just the three corners of the receiving home this rule gives
2.69% exact against 3.125% for uniform guessing. Cutting the sides
also changes the boundary conditions of the forecast. This comparison
cannot exclude a different reader at a single home.

[A calibrated triangle reader](LOCAL_CLOCK.md) tests the same two snapshots
on sixteen new Level 3 settlements and compares two sealed predictions.

## 2b · What these clocks agree on

On matched active events the receivers can compare the waits they
infer from two parts of the same field with the signs of a third
instrument. They can do this after settlement. They share the record
matching, training and the choice of one active write as a reference
interval. The private hand advances by design on each write.
The [field comparison](../../FIELD.md) also admits a classical
Gaussian account of these readings.

There is an exact ambiguity even with perfect decoding. Assign each
successive matched count a positive duration $d_j$. Express a hand
turn $\theta$ and a drift step $h$ as rates $\theta/d_j$ and
$h/d_j$ on that interval. Multiplying back by $d_j$ leaves both
updates unchanged. Keep all other per-record operations unchanged.
Induction over the matched records leaves every predicted reading
unchanged. This is a relabelling of the finite protocol, with freely
varying rates. It need not preserve a metric with independently fixed
rates. A proper-time interpretation needs an independent constraint,
for example the same rate law for a transported clock and free motion
over separately ranged paths. This comparison supplies neither such
motion nor a conversion to seconds. It gives no particle identity.

## Replay

Under `ROOT` put the [spectra manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/20261218-spectra-v1/manifest.json)
and its 20 run manifests at their listed paths. Put the
[no-pulse manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/20261218-spectra-v1/unforced/manifest.json)
under `ROOT/unforced` with its 20 run directories. Each contains
`manifest.json`, `home.json`, `pass.npz` and `versions.npz`.
The release SHA-256 values are
`a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8`
for `20261218-spectra-v1` and
`b993374aed660ec108de2ee7f9c03019fa8fc00ec03f03fe010230543b11d621`
for `20261218-unforced-v1`. The output binds each run manifest, receiver
pair and active digest. From the repository root run

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p" ROOT readings.json
python -B -m "$p.windows" ROOT windows.json
python -B -m "$p.local" ROOT local.json
python -B -m "$p.restoring" ROOT restoring.json
python -B -m "$p.scales" ROOT .  # writes width.json, uniform.json and scales.json
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison/round_screen/spectra/identification
~~~

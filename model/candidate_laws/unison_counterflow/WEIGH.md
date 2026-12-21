# Weighing a signal from a settled delivery

**One observer needs only whole marks, changes of occupied
share and voltages to weigh a balanced launch.** A second
procedure gives up the assumption of a balanced launch and
uses a finer instrument. Both statements concern
[Unison Counterflow](README.md) on its stated preparations.
The final law remains open.

## 2a · Observer measurements and effective quantum fields

### Which measurements are available?

At the endpoints of each contact the supplied meters record
the signed transfer, its share of the service, the voltages
before and after the wave kick, the encounter angle and
the number of parts of that comparison. Directional signs
reverse at the other end. Each home also records its share
of the signal, the two beam intensities and the two phasor
components weighted by that share, and the opening once.
The three contacts and the [echo apparatus](../unison_tally/meters.py)
identify neighbours, range and local gain. The common mark
of the first echo is local to each home. The opening
transaction has no display mark. The reader scores an
elapsed span only between marked events.

Each real meter resolves millionths. The [reader](read.py)
uses e = 0.5001 × 10⁻⁶ as a rounding allowance. A complex
component pair has error Z = √2 e. There are at most two
occupied ends. The sum of both arm intensities has error
at most 4e and the phasor sum has error at most 2Z. The
extra analogue comparisons, precision and communication
of these observations are parts of the candidate.

### A scale without the finer timer

Start from balance, with an unknown common energy M.
The [work identity](THEORY.md) gives the energy at any
subsequent event as M + w, where w is cumulative work
on the signal since launch. Read w solely from the changes
in half the squared central voltage across the signal kick.

A packet meeting the next home within a span can visit
no second distinct vertex that span. Its speed in shares
is strictly below one. It can turn and revisit the first
vertex, but the alternating rule then retraces the preceding
contact. At most two edges contribute to work. A pair of
rounded voltages G,H costs at most e (|G|+|H|+e) in work
error. Take the two largest bounds at every span, including
when rounded equality might hide a transfer.

Look for two consecutive readings supported on A,B and B,C
respectively, with distinct outer homes. Call the opening
fraction on A x and the closing fraction on C y. These
are net amounts toward B and away from B. Use the difference
of the two display marks at B divided by its calibration
interval. The result T is one adjacent echo span. No
subdivision of T enters this calculation.

#### Exclude a hidden change of direction

A turn requires P = 0, hence w = 0. On a given oriented
edge with starting voltage G, signed unit charge q and
net distance d the addition to w is d(qG−d/2). Repeated
exchanges telescope in that same voltage. The measured
voltage jump and the net share on each edge must agree
in magnitude and give one consistent charge sign.

Let s = (T−x−y)/2. Any overshoot at either end consumes
that much extra travel twice. On the first contact the
possible displacement from the start lies in [−s,x].
On the second, measured from B, it lies in [0,y+s].
The work on each is a concave quadratic. Check the lower
bounds on w at both extremes of both intervals, including
the hypothetical extremes. Strict positivity excludes
a turn. Other cases remain unresolved. The [test](hour.py)
uses no power, turn flag, clock phase, hand coefficient,
contact duration or signed momentum to do this.

#### Solve for the weight

Let a,b,c now denote cumulative work at the opening, B
and the close. For a trial M the momentum magnitude and
time per transferred unit between two work values are

    P(w) = √(w(2M+w)),
    R(a,b) = (2M+a+b)/(P(a)+P(b)).

These follow from the invariant and the ratio of endpoint
sums in the [local comparison](THEORY.md). The measured T
requires

    x R(a,b) + y R(b,c) = T.

At positive work put cosh r(w) = 1+w/M. Then R(a,b)
is coth of the mean of r(a) and r(b). Thus the left side
increases strictly in M and decreases in each work value.
It tends to x+y at zero mass and grows without bound.
For x+y below T there is exactly one positive weight.
This is uniqueness for the declared comparison only.

Take the longest times from the upper distance bounds
and lower work bounds. Their root bounds M from below.
The opposite corners bound it from above. The implementation
uses outward arithmetic and bisection. It leaves an interval
unresolved if the travel could fill the entire span or
the upper root cannot be bracketed. Each inversion stands
alone. Intersecting the results tests for a common value
without assuming statistically independent data.

### Predict the next complete comparison

The [forecast](forecast.py) takes the earlier records
through B,C, including work, and two new **opening**
voltages. It uses no new transfer or closing reading.
The observed turn from A,B to B,C selects the opposite
cyclic turn at C. Read the opening gains on the remaining
contact and the resulting exit. Infer the work at C from
the measured remaining share and the first opening gain.
If the work stays positive, the same R gives the time
to C. Reject a prediction that might exhaust the span
before reaching C.

Let t be the remaining time, U and P the energy and
positive imbalance at C, and F the new outward opening
voltage times the measured sign. Require P + t(F−t/2)
strictly positive. This covers the largest possible debit,
including earlier partial times since the lower bound is
concave in t. No reversal is possible. Solve

    U v − P − t(F−t v/2)(1−v²)/2 = 0.

The left side changes sign on [0,1]. Its derivative is
U + t(F−t v/2)v + t²(1−v²)/4, positive under the stated
bound. Enclose the root, multiply by t and predict the
new shares, voltages and energy. The predicted angle is
U T less P times the total transferred distance. Release
the withheld readings only after these calculations.
If the other hand's weight cannot pass the same selection,
report that control as open.

### Another scale on a moving launch

The [junction calculation](node.py) uses the finer meter.
Require one measured segment on each of the two active
contacts. Orient both in the direction of travel. Obtain
their speeds v and u by dividing transferred amounts by
their measured service shares. Multiply those shares by
the respective mean signed voltages to get impulses I
and J. Put

    d = (1−v²) I/2,       f = (1−u²) J/2.

The endpoint equations at the common home give P−v U = d
on arrival and P−u U = −f on departure. Hence

    U = (d+f)/(u−v),     P = U v+d,     M = √((U−P)(U+P)).

A speed difference admitting zero gives no finite inversion
here. This method uses no rest preparation or source work.
The estimated U and P also predict the two endpoint energies
and the total angle. The [partial comparison](predict.py)
uses an earlier calibration and the incoming segment alone
to infer the same U and P. Indeed the mean energy on the
incoming segment is √(M²/(1−v²)+I²/4). Add v I/2 to this
mean for the arrival energy. For arrival momentum multiply
the mean by v and add I/2. Test the outgoing segment exactly
as above. This procedure needs the extra meter even when
the whole span procedure succeeds.

## 2b · Emergent consensus universe

For a neutral opening the [clock comparison](clocks.py)
uses just two consecutive supports to infer travel. On
one edge use the absolute change of a share. For a change
of edges sum the two outer shares. Neutral motion has no
turn. The two measurements each cost e in the distance
bound. Use the marks of the shared home. Check energy
and the complex ratio with the mechanically measured M.

For an angle interval compare the ratio with the phase
at the midpoint, allowing half the interval width and
5Z for the two phasors and arithmetic. Quoted frequencies
use the principal phase branch. Without a limit on the
turn per span, phases differing by whole turns are tied.
An echo range between two reported occupied homes less
two spans is a conservative separation if the signal
lies on the measured adjacent links. The guide and this
placement hypothesis limit the interpretation of a trip.

### Can a charged clock be read at the standing rate?

Keep comparisons with one paid segment on each visited
edge. A reversal splitting an edge comparison does not
qualify. Write A for the segment's encounter angle, g for
the mean signed voltage and M for the earlier mechanical
calibration. The [clock calculation](THEORY.md) has a
single nonnegative solution for the interval L,

    L² = 2 A² / (M² + √(M⁴ + g² A²)).

When there is just one segment and the largest possible
angle at its measured voltage lies below π with room for
the meter error, the [reader](clocks.py) takes A from the
two endpoint phasors alone. The bound follows from L ≤ 1.
Otherwise it uses the extra local encounter counts, which
supply an unwrapped angle on each edge. Retain the latter
assumption when interpreting these results.

The first check predicts each segment's share of the service
as √(L²+x²), with x the measured transfer. Compare their sum
with the home marks and the individual predictions with the
finer meter. The control replaces L by A/M. The second check
works in reverse, taking each interval from the finer timer
and the transfer. Predict the total endpoint phase, with and
without the voltage term. The two checks reuse the same
measurements in different combinations.

At home 12 between marks 1009 and 1011 in the balanced
positive release on Level 1 seed 63192, the corrected carried
count is between 0.60625 and 0.60632. The two measured time
shares and transfers give 0.60628 to 0.60630. The corrected
prediction for elapsed time at home admits one. Reading the
same clock at the standing rate gives a prediction above
1.0046 and below 1.0048. This example uses both local counts
and belongs to the mechanical calibration crossing.

# How far could the reply have travelled?

**Home 238 sent a vacancy at write 28. Home 228 received it at 30
and sent it back at 31. Home 238 recorded the return at 34.** On this
settled Spindle sphere, changing the launch changed the remote reading.
With the launch held fixed, changing the reply changed what 238 received.
The two stations could verify all four contacts after delivery.

**Seven writes are too short for one proposed geometry.** Place the
stations anywhere in their two triangles on the [round field chart](../CENTRED.md).
Let the two-band field speed limit local signals, with its original
clock calibration. Even if the signal can cross a flat three-dimensional
ball, the round trip needs more than 8.77 writes. The same issue occurs
on three other returns. The low bands still predict their original
measurements. Extending that fit to a universal local speed and these
station locations fails.

**The comparison leaves room for a different decoding.** Giving the
stations a smaller radius lets all 24 primary Spindle histories meet
the contact deadlines. Either a surface or a ball works. Expansion,
steady distances and contraction all work, as do opposite signs of a
weak radial clock gradient. Those are examples with supplied geometry.
An observer still needs an independent measurement of depth and of
the response to a source.

[Plan and follow-ups](PLAN.md) · [Observed routes](records.json) ·
[Four controlled comparisons](replies.json) · [Numerical bounds](bounds.json) ·
[Schedules](placement.json) · [Clock and gravity bounds](CLOCKS.md) ·
[Lean implications](Windows.lean) · [Independent checks](test_records.py)

## 1 · What was actually run

Start with all twelve L2 histories from the [original Spindle runs](../manifest.json)
and [replications](../clock_replica/manifest.json). Each starts from
random loads on 320 homes. Each runs to consent and final delivery.
Homes 0 and 319 independently unpack the public records. They agree
on the transactions, measurements and active signs. The twelve
[matched](../../unison_loom/manifest.json) [Loom runs](../../unison_loom/clock_replica/manifest.json)
have the same load and analogue records and firing pattern. The
hand signs differ at 9,341 readings. Count the shared trials once.
The [reader](records.py) checks all four manifest digests, file
digests, both endpoint words and seals. Pooling independent
preparations is an external check.

Follow a vacancy (load 0) or double (2) through exchanges with
singles (1). Break identity at a meeting with any other discrepancy.
For each immediate reversal among moves, expand both ways until
the route ceases to retrace a simple path. Holds are allowed.
The 18,957 moves give 2,237 such turns, including 605 with at least
two outward steps. Routes can overlap. These are retrospective
selections from completed records.

The [flight test](flight.py) found four turns that fail even with
the whole triangle available. For **each** of those four, run the
[actual Spindle law](../law.py) from the same initialization four
times. The [input driver](replies.py) transposes the two independent
Gaussian opening draws at the outgoing launch, the first reverse
move, both or neither. This reverses the local comparison. No load,
hand, detector outcome or end time is set. Keep the other draws and
the original hand stream. The ordinary contact rule chooses the
winner even where the transposition has no effect on the loads.

All sixteen runs used the [Collider service](../repair.mjs)
at kernel revision `1510d6f5e11f963990f80451bf813f30eab4ccac`
for forward service and checked the reverse legal order in Python.
They include every link update, hand turn, measurement, repair and
delivery through the individual stop. All four unchanged runs
reproduced the archived three files byte for byte. The [twelve
changed runs](settlements/) retain both the measurements and
versioned journals. A changed reply in the 238 case changed the
stop from 89 to 86. Each branch has its own evidence.

## 2a · Two measurements on one journey

For L2-110093, the route out is 238 → 239 → 236 → 230 → 231 → 228.
It returns along the reverse path. Read each station's **incoming
partner load**, before its own allocation. Time is local active write
number, with free modular increment $\pi/(6\log 3)$ under the
[Spindle reference](../CLOCK.md). The seven-write allowance uses
only 238's clock. Neither a common time zero nor a conversion to
seconds enters.

| Opening draws swapped | 228 reads at 30 | 238 reads at 34 | Active writes to stop |
|---|---:|---:|---:|
| Neither | 0 | 0 | 89 |
| Reply only | 0 | 1 | 86 |
| Launch only | 1 | 1 | 89 |
| Both | 1 | 1 | 89 |

The outgoing comparison is contact 466 and the reverse choice is
365. Read the four columns of each stored word as own input, partner
input, own output and partner output. The sender, turning home, 0
and 319 verify the same public readings in every run. The tests
independently check the input stream for provenance. The observer
calculation uses only the delivered records.

All four selected cases change the remote input when the launch
changes. Conditional on a send, all four change the return input
when the reply changes. With the launch held back, changing the
reply has no effect on that input. **A return alone can mislead.**
Home 76 sees a double even in the two runs with the launch held
back. The other three senders then see a single. This is a
controlled dependence on the two comparison inputs. No observer
chose the draws as a deliberate message. No claim of a unique
particle identity, propagation speed or independent sample of
four follows.

### Can the change be confined to just one draw?

**Yes for the 238 comparison.** In [four additional runs](lower.json)
change only the lower opening noise at the chosen contact. Map its
standard normal draw to its cumulative probability, add a half
modulo one and apply the inverse normal distribution. This preserves
the Gaussian marginal. The choice of shift used the earlier draws.
The upper draw stays untouched. The independent input check also
verifies that the reported upper opening at that contact stays
unchanged when toggling this decision with the other one fixed.

The [three changed histories](lower/) give the same load journals
byte for byte as the corresponding two-draw changes, including the
stop and the entire table above. All 960 additional receiver seals
verify. The timing schedules carry over exactly. Assigning the
lower opening to the lower home is still an assumption about where
the input is available. If an input is available across the union
of both partners' triangles, our station bound need not apply.

**The loads miss a clock reading.** Compare the two runs with both
decisions changed, one using transpositions and one using single
draws. Every closing and loop reading agrees. Home 228 gets plus
in the first and minus in the second at write 52. This is the only
changed active hand sign between those two runs. Tracking the hand
by its actual exchanges puts its origin at 231, with 45 turns since
reset and one crossing in the last write. With the sign hidden,
the [ordinary clock](../clock.py) gives plus probabilities 0.4724
and 0.0554. This comparison was selected after seeing the difference.
It illustrates what the hand adds to the shared record. One sign
cannot calibrate a gravitational clock.

## 2b · Testing a common local speed

The hypotheses are that the launch choice becomes available in
the sender's triangle during the named write, its effect reaches
the turning triangle before the reply there, and the reply affects
the sender inside the receiving write. Each contact sits within
its endpoint writes. Physical locality of the two changes, absence
of earlier access and the station geometry are hypotheses. Two
distant records of the same comparison need no second flight.

Use the supplied unit round chart. If $u$ points along the
difference of the two unit face centres, let $x$ be the smallest
vertex projection on the sender side and $y$ the largest on the
turning side. When $x>0>y$, every pair of points in the spherical
triangles has chord separation at least $d=x-y$. Indeed normalizing
a convex combination can only increase the magnitude of its signed
projection on that side. This permits different points at reception
and emission. Each leg has length at least $d$, even allowing a
straight chord. A sender leaving in write $j$ and seeing the reply
in $k$ has at most $w=k-j+1$ periods. Thus $2d\le wv$ is necessary
if the projected speed is at most $v$ in sender periods.

| Booking | Sender → turn | Send / remote in / reply / return | Lower bound on round trip | Upper distance at field speed |
|---|---|---|---:|---:|
| 110093 | 76 → 6 | 9 / 10 / 11 / 13 | 0.625672 | 0.601250 |
| 110093 | 183 → 187 | 22 / 24 / 25 / 26 | 0.649836 | 0.601250 |
| 110093 | 238 → 228 | 28 / 30 / 31 / 34 | 1.055226 | 0.841750 |
| 113093 | 151 → 46 | 67 / 69 / 70 / 73 | 0.972274 | 0.841750 |

The [independent bound](bounds.py) reconstructs the Gram matrix
from graph distances to the twelve original vertices, with interval
arithmetic. For the [two calibrated bands](../../unison_loom/RELATIVITY.md)
let $A$ be corner adjacency and $D$ the degree diagonal. Exact
integer elimination counts the negative pivots of
$6(D-A)-\lambda D$ by signs of successive leading minors. The
counts at 0.26780, 0.26781, 0.78319 and 0.78320 are 1, 4, 4 and
9. They bracket the three and five eigenvalues of the two bands.
In each band take the mean of the square roots to get $k_1,k_2$.
For those wavenumbers,
the principal sampling branch at step $1/3$ gives

$$
v^2=\arcsin^2(k_2/6)-\arcsin^2(k_1/6),\qquad
0.12023 < v < 0.12025 .
$$

Here $v$ is in field radii per write. The bounds certify that
specific calibration. No measurement of a high frequency front
enters it. [Lean](Windows.lean) checks the implication from the
numeric hypotheses, including the 238 exclusion and a necessary
radius below 0.798 if both stations move to the same smaller shell
at fixed speed. This rescales the stations relative to the field.
Changing the units of both together leaves the discrepancy unchanged.
An expanding comoving chart with projected speed bounded by its
launch value also obeys the exclusion. The restriction on projected
speed matters in a general curved metric.

[All 2,237 tests](flight.json) give 2,045 exclusions for fixed
face centres and four each for the edge and triangle projection
bounds. At double speed the triangle bound excludes none. The
projection test can miss obstructions. The four reruns test the
cases it detected. They supply no population frequency estimate.

## 2b · Can a ball fit the same events?

Use one trial period per active write and free clock origins.
Give each home a fixed angular direction at its face centre and
a common radius $R$ in units of the field radius. Require the two
participants to finish each exchange before either starts its
next appointment. Charge both directions in parallel, assigning
at least $R\ell/v$ time for a unit chord or arc length $\ell$.
First charge only odd swaps. Then charge all contacts. All
appointments must respect local order in both tests.

For an ordered path starting at $i$ and ending at $j$ inside
one label, sum the charged lengths. Let $L_{ij}$ be the maximum
across paths and labels. The offset $o_i$ of each home must obey
$o_i+(R/v)L_{ij}\le o_j+1$. Summing along a cycle eliminates
the offsets. Conversely if a potential $z$ obeys
$z_i+L_{ij}\le z_j+m$, use $o_i=Rz_i/v$. Whenever $Rm/v<1$,
the remaining slack allows a positive duration at every contact.
The [reader](placement.py) supplies a matching cycle of mean $m$
and a potential, and directly schedules at 99.9% of the limiting
ratio. These thresholds are numerical. The tests repeat the
path and time calculations with a different legal ordering.

| Placement of signals | Largest required speed at unit radius | Radius ceiling at nominal speed |
|---|---:|---:|
| Ball, exchange cost on swaps | 0.80589 | 0.14920 |
| Surface, exchange cost on swaps | 0.80676 | 0.14904 |
| Ball, cost on all | 1.30112 | 0.09241 |
| Surface, cost on all | 1.30277 | 0.09229 |

The swap bound has a short witness. On L2-8093 at write 40 a
double moves 0 → 16 → 32 → 48 → 64 → 0 in a single local write
at 0. Each centre chord is about 0.16118. All five triangles
meet at one corner. Allowing the contact points to move there
would remove this particular bound. The placement assumptions
explain why the whole-triangle test is important.

**A family of compatible timings.** In a trial three-dimensional
unit ball with comoving coordinate $X$ use

$$
ds^2=-v^2 N(X)^2 dt^2+R^2 a(t)^2 |dX|^2,\qquad
N(X)=1+\epsilon(|X|^2-1).
$$

Put stations at $|X|=1$, $R=0.02$, $|\epsilon|\le0.05$ and
$1/2\le a(t)\le1$. Then $N=1$ at each station and $N\ge0.95$
throughout. The transit time allowed by a straight comoving
segment is at most $R\ell/(0.95\,v)$ even for the larger arc
cost. A signal can wait. [Forward placement](placement.json)
at $v=0.12023$ leaves over half a period to spare in every
history, with 0.001 extra per contact. The same allowance works
on a two-dimensional surface using arcs. The radius, lapse,
scale history and candidate coordinate are supplied here.

For example take $a(t)$ increasing from 0.5 to 1 over an active
span or reverse it. The volume in this trial ball then increases
eightfold or decreases eightfold. For a stationary scale the
radial acceleration of a free probe initially at rest at the
surface has sign opposite to $\epsilon$ by the geodesic equation.
The timing records permit both signs and zero. These examples
fit **the order and contact windows**. They supply no dynamics
for the observed amplitudes, no measured interior and no
derivation of that metric from an OPH source. The two-band drive
still needs its own account of how comparisons reach it.

Across the twelve originals and twelve changed inputs,
[all 7,680 local seals](placement.json) agree with each run's
public packet set and import distances. This uses the existing
[seal verification](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_rise/consensus.py) on all 320
homes per run. The matching records are available after delivery.
The observers' private final signs and clock origins can differ.
No common time before their emergence is assumed.

## What could distinguish the geometries?

A fresh comparison would need to time the same identified return
at two independently calibrated depths, with a bound on turnaround.
An independent redshift or released probe at those depths must see
the response predicted for the same measured source. The present
records provide the two-way dependence and upper time limits.
[Clock bounds and the OPH gravity premise](CLOCKS.md) describe
the next missing calibration. No grade changes here.

## Reproduce

From the repository root, `python -m pytest -q model/candidate_laws/unison_spindle/causal_clock`
checks the stored settlements and certificates. To regenerate, run
the following in order using an empty output path for the sixteen
primary simulations, another for the four single-draw checks and a
Collider checkout containing the pinned revision.

```sh
base=model.candidate_laws.unison_spindle.causal_clock
python -m "$base.records"
python -m "$base.cones"
python -m "$base.exterior"
python -m "$base.flight"
python -m "$base.replies" ../large-defect-collider /tmp/spindle-four-replies
python -m "$base.replies" ../large-defect-collider /tmp/spindle-lower --lower-only
python -m "$base.bounds"
python -m "$base.placement"
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/causal_clock/Windows.lean
```

The last two Python checks read the filed settlements. Compare
the output files of the reruns against [the digests](replies.json)
on the original platform. Different numerical libraries can give
different late analogue readings. Keep such runs separate.

# Which traffic lets two changes repeat at rest and in flight?

**1 · Substrate. Level-Indexed Repair v0.1.** In the stripe family
below eight is the first width with a stationary and a moving
pair of the same sign on the same background. All 320 signed
tables with both at width eight give one reunion in four
transfers at rest and one in eight in motion. They are locked
to **different** cycles of the traffic. A transfer in this proof
is a step in the calculation. The [observers](README.md) receive
no transfer counter. The final law remains open.

## A finite bound on the first meeting

Use the [signed change in payments](../LIFT.md) on the
[repeating preparations](../ROUTES.md). Take m stripes, no
reserves and a regular interior. At the first visit a station
pays through one or two of its three doors in order. At its next
visit it uses the remaining doors. The deliveries must supply
exactly this pattern. The background repeats after four transfers.
Every site on a lane and stripe uses the same opening.

Track exactly two changes of the same sign. At a station with
ordinary first door h and n ordinary payments, a positive change
uses door h+n and a negative one uses h−1, modulo three. Call this
the first route. If the two meet, one uses the first route and
the other takes the next door in signed order. This describes the
two counts together. No tag decides which one continues first.

The first route is a function F on 4m states, the transfer phase
modulo four and stripe modulo m. Each step also contributes a
fixed chart displacement. F permutes the states on its cycles.
Even with the chart position included, the restriction remains
one-to-one. The predecessor state fixes the step to subtract.

Suppose two counts leave together. After one step they are
separate. Until they meet they follow F. Every cycle contains
at least four states since the phase advances by one. Therefore
a first route reaches a cycle in at most 4m−4 steps. Once both
are on cycles at distinct positions at the same transfer, the
one-to-one property prevents any future meeting. This proves

    first reunion, if any, within 4m−3 transfers.

A repeated sequence of meetings has another restriction. Follow
the first route through each split. A repetition of the joint
state then repeats a state on this one F orbit. Hence every
recurrent joint state is already on an F cycle. The diverted
count must rejoin **on its first entry** to the recurrent set,
or it will never rejoin. Require both coordinates to match.
Returning to the same stripe can leave the two counts far apart.

Connecting those successful first meetings gives a partial
function on the recurrent states. Its cycles are exactly the
repeating joint departures. Each period is a multiple of the
period of its first route and has exactly that multiple of its
displacement. In particular a pair at rest cannot enter the
moving cycle while these rules and the background stay fixed.
A rotation or translation of a whole preparation supplies no
such transition.

### Can an extra pulse release the standing pair?

The restriction extends to additional changes of a single
sign on the same traffic. With positive counts, every occupied
station sends at least one count down its first route. Thus
each originally occupied position has a continuing first route
in the support of the new counts. In particular a closed
stationary route remains occupied at each of its returns.
Extra positive counts alone cannot move all of that support
away. The same argument applies with negative signs reversed.

Try only incoming negatives against the positive pair. Each
cancellation removes a positive count. A subsequent positive
pair requires both original counts to survive, in which
case no negative met either and their two trajectories are
unchanged. This also fails to release the pair.

These arguments concern the signed comparison in the
[transfer recurrence](../LIFT.md), in the regular interior
with no reserve and no outside injection of other changes.
They permit no conclusion about mixed pulses, a changing
background, or identity inferred from other records.
Occupancy of a signed route is a calculation. The remote
detector in [the echo test](ECHO.md) can miss both branches.

### When are the payments legal?

On a visit with n ordinary payments let p be the signed count
now and p′ the signed count on the previous visit to this
station. The payment count is n+p−p′. A positive first route
arrives through a contact that did not pay in the ordinary
transfer. A negative one arrives through a contact that did.
Two arriving positives therefore require n=1 and two negatives
require n=2. The two arrivals must be from distinct neighbours
because the two doors used at a split are distinct.

For positives this bounds n+p above by three. If p′=2 then
n=2 because the previous ordinary count was one. Otherwise
p′≤1. Both give a nonnegative result. For negatives n+p≥0.
When p′=−2 we have n=1, and otherwise −p′≤1. The count again
lies between zero and three. These bounds apply to cycles
with actual incoming routes. A joint start imposed by hand
need not have two such predecessors. At the stationary reader
S in our example n=1, p=2 and p′=1 give **two** payments.

### A lower bound for a mixed impulse

Compare two fields of signed counts P and Q at the same
transfer. Use **the same ordinary traffic** in both. The
positive and negative parts of P−Q each have nonincreasing
total. To see this, increase the signed count at one
station by one. This adds one unit at exactly one destination,
even if it removes a negative. Thus at a site with positive
difference the entire output difference is nonnegative
and sums to the input difference. The reverse holds for a
negative difference. Combining the outputs at a destination
can only cancel differences.

Let Q be the stationary positive pair and P its continuation
after a disturbance. Require a clean release at a later
transfer, with only two positive counts in P, disjoint from
Q. The final difference has two positive and two negative
counts. Hence **an impulse of one plus and one minus cannot
do it** anywhere in this class. Here an impulse specifies
a change of the signed counts at one transfer. This is a
necessary test on the recurrence, not a way to rewrite the
simulator during a run.

With exactly two plus and two minus no cancellation between
the differences is possible before release. At each site
with negative difference, subtract its deficit from Q and
compare the two outputs. This determines the next two
deficits independently of the positive differences. At
release these two deficits must coincide with Q, including
multiplicities.

On our eight stripes we can work all the way backwards.
For phase t start with the one deficit pair equal to Q at
t. Replace each phase's set by the preimages of the next
phase's set. For each destination pair try the nine pairs
of incoming neighbours including repetitions, keeping
exactly those whose output difference agrees. The sets
grow because a pair covering Q keeps covering it.
[After eight steps](release.py) all four sets are unchanged
by a ninth. Thus the list covers arbitrarily long
approaches on the repeating interior, within the model of
this comparison.

| Initial phase | Possible deficit pairs | Latest first touch | Latest full cover |
| ---: | ---: | ---: | ---: |
| 0 | 10 | 2 | 8 |
| 1 | 6 | 1 | 7 |
| 2 | 7 | 1 | 6 |
| 3 | 9 | 3 | 5 |

A touch means at least one deficit shares a site with Q.
The [forward check](../../../../test_paired_clock.py)
enumerates every pair inside the nine-step contact cone
independently. The calculation allows even pairs that cannot
be launched physically. **No balanced disturbance of size two
per sign can stay disjoint for four consecutive transfers
and then give a clean release** of this stationary pair.
The test leaves larger impulses, earlier contact, changes
in traffic, extended wakes and other observer descriptions
open. It establishes no general lower bound on physical work.

### Would the same push on a blank also travel?

Put the same impulse of two counts per sign on the opening
without the stationary pair. Call this the control. On these
eight stripes, **if the loaded run ever becomes just a moving
pair, the control carries at least one positive count through
each of its joint meetings from step 24 onwards**. In particular
the control cannot become blank. Step zero is the impulse.
The statement allows arbitrary initial sites and all translates
of the positive moving cycle. It concerns the signed recurrence
on the repeating interior, including impulses which might
have no legal opening. It is not a measurement of a force.

Here is the finite reduction in [control.py](control.py).
Write the impulse as X−D with disjoint positive and negative
parts. The previous bound restricts D to 32 phase and site
choices. A moving meeting is disjoint from Q and repeats every
eight steps. Hence there can never be cancellation of differences
from Q in a successful run. By step eight the deficits cover Q
and the loaded run consists of just two positives.

For each D also propagate −D **alone**. On step eight its two
counts are separate. The following table gives their possible
second coordinates and the recurrent first routes of positives.
The positive columns are residues modulo eight. Every positive
first route is recurrent by step eight.

| Phase | Moving | Fixed | Negative alone |
| ---: | --- | ---: | --- |
| 0 | 0, 1 | 5 | −4, −3, −1 |
| 1 | 1, 2 | 6 | −4, −3, −1 |
| 2 | 1, 2 | 7 | −5, −3, −2 |
| 3 | 0, 1 | 6 | −5, −4, −1 |

Each column maps bijectively to its next row by the indicated
first route. This follows by applying the three-door rule.
Coordinates in the same row and stripe translate by the same
step. The separated negatives therefore stay separate and
cannot reach a moving first route after step eight.

Trace an ordinary positive first route from each site in X.
Suppose one avoids both Q and the negative-only sites from
step zero through eight.

* In the loaded run it carries a positive difference through
  step eight. At each departure Q is absent there and positive
  differences cannot cancel. In the control the same route
  stays positive. Indeed the control dominates the negative-only
  run everywhere by monotonicity. At each step the route sends
  at least one more count to its next site than the negative-only
  run, whose total there is zero.
* From step eight the loaded run has only positives. Its route
  continues through every later meeting. To reach a moving
  meeting it must already be on the moving cycle at eight.
  The negative-only sites can never intercept it again.
  Thus it continues through the same meetings in the control.

It remains to check when **both** starting routes hit Q or
the negative-only sites by step eight. Take every first-route
preimage back to the initial phase, remove sites of D and try
all unordered pairs with repetition. This gives 904 cases.

| Phase | Lost difference by eight | Stay apart | Rest | Move with control present |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 117 | 211 | 3 | 15 |
| 1 | 55 | 89 | 2 | 9 |
| 2 | 98 | 79 | 5 | 5 |
| 3 | 113 | 87 | 14 | 2 |

After excluding losses, inspect the first meeting in steps
16 through 24 inclusive. If there is none, both paths have
followed first routes separately for eight steps and cannot
meet later. Every meeting found is either the stationary
cycle or the moving one. In all 31 moving cases the control
has exactly one positive count there. Its first route follows
every subsequent meeting, protected by the same separation
from the negative-only sites.

A control carrying one branch and a loaded run carrying two
can still have distinguishable readings. This result excludes
a clean release with a silent signed control. A larger drive,
a wake, or changes in the ordinary traffic require a different
comparison. No rule for physical inertia follows from this test.

## Exhausting the tables

Choose chart steps (1,0), (0,1), (−1,−1) on the even lane
and their negatives on the odd lane. A cut between stripes
records four bits for first-visit payments. In order they
describe even upwards, even downwards, odd upwards and odd
downwards across that cut. Up means increasing the second
coordinate. Write the lower cut as (a,b,c,d), the upper cut
as (e,f,g,h), and the within-stripe payments as p and q.
The even doors pay according to (p,e,b), the odd to (q,d,g).
Each triple must have one or two set bits. This fixes its
cyclic start uniquely. With n and k the two counts, require

    k = p+a+f,       3−n = q+c+h.

These are precisely the odd first receipts and the even
receipts for the next visit. Complementing the door sets
supplies the other visits. Thus each cyclic word of compatible
cuts gives a table and every table gives that word. The
[catalogue](catalogue.py) enumerates once up to rotation,
weighting by the number of distinct starts. It keeps both
signs and all indexed tables, even those with shorter periods.
Odd widths fail because twice the sum of the first even counts
must equal 3m.

| Width | Neither | Rest only | Motion only | Both |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 128 | 0 | 0 | 0 |
| 4 | 1,056 | 1,440 | 0 | 0 |
| 6 | 15,008 | 44,976 | 48 | 0 |
| 8 | 228,768 | 1,246,944 | 832 | 320 |

The [published six-stripe example](../MOVING.md) has one
positive meeting cycle and no negative one. Its displacement
is (3,0) in eight transfers. Some other six-stripe tables
give a return to the same station in eight. A period by
itself does not distinguish rest from motion. The
[tests](../../../../test_paired_clock.py) compare the cut
method to direct enumeration at widths two and four and
follow both paths explicitly at every start on the two
selected tables.

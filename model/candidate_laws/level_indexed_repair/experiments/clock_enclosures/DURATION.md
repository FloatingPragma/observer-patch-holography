# Which readings of two clocks fit the exchanges?

**2b · Observer agreement.** A can learn how much B's clock
advanced between two of A's readings. B may likewise enclose a
sequence of A's ticks. This gives a test for proposed proper
durations that allows curved spacetime and uneven ticks. We
prove it for two marked chains in any finite record order and
[apply it](README.md) to Level-Indexed Repair 0.1. The final law
remains open.

## What is assumed

Give every entry a distinct event on its author's future timelike
path. A payment must connect its issue to its receipt by a future
causal path. Additional causal relations are allowed. The order
records what was communicated. Silence need not mean spacelike
separation.

Choose marks A₀, A₁, … and B₀, B₁, … in local order. A tick joins
successive marks. Assume that each cross comparison between marks
has a connecting path of positive proper duration. In the application
each mark is an issue. A chain to the other reader's issue includes
a receipt followed by local handling. The positivity assumption
requires positive time for that handling. If zero duration is
permitted, the weak inequalities below remain necessary.

Propose a positive proper duration for each tick, in one unit.
Write T for the sum on a span of ticks at one reader. Let D be
the supremum of proper durations between the span's endpoints
in the proposed spacetime. Fix a finite bound G ≥ 1 and require

    D ≤ G T

on **every marked span** of each reader. A bound on single ticks
alone would miss turns between ticks. G = 1 means the reader's
path maximizes elapsed time on the indicated spans.

## The exact test

Whenever two marks of one reader enclose two marks of the
other in the communicated order, require

    T(inner) < G T(outer).

These inequalities are necessary and sufficient for an
order-preserving realization with the proposed durations and
span bound. Sufficiency allows arbitrary changes of velocity,
arbitrarily short positive transfer delays and free placement of
the readers. It does not impose a field equation, a light speed
for payments or a prescribed distance between readers.

**Necessity.** From the outer start, follow the communication
to the inner start, follow the inner reader to its end, then
return along the second communication. This path lasts strictly
longer than T(inner). Its duration is at most D(outer).

**Assign dates.** Work first with an auxiliary list of real
dates. For consecutive marks give the forward edge weight T
for that tick and the reverse edge weight −GT. Each directed
edge requires the target date to be at least its source date
plus the weight. Cross edges require strictly increasing dates.

Keep only the first B mark reporting each advance in the latest
A mark known at B. Each retained A to B edge starts later and
ends later than the previous one. All dropped comparisons follow
by local order. Apply the same reduction from B to A.

A simple directed cycle meeting both readers crosses exactly
once each way. To see this, cut it at every crossing. Each
remaining piece uses an interval of a single chain, possibly
just one vertex. Pieces on one chain are disjoint by simplicity.
Thus the order of their entry vertices is also the order of
their exits, even for pieces traversed backwards. A crossing
maps the ordered pieces on one chain to those on the other by
an increasing bijection. Two crossings therefore return to the
same piece. One cycle cannot contain a second piece on either
chain.

A simple cycle within one chain has weight at most zero. In a
crossing cycle both local pieces cannot go forward, including
zero steps, since the original order is acyclic. When both go
backwards, the local weights sum to a negative number. When
one goes forward and the other backwards, the sum is
T(inner) − G T(outer), strictly negative by the test. A single
positive weight small enough for all crossing edges therefore
leaves every cycle nonpositive. There are finitely many simple
cycles. Longest path weights from an extra source with a zero
edge to each vertex give admissible dates.

Insert each unmarked event between its latest dated predecessor
and earliest dated successor, using the full order. A missing
bound leaves that side free. The dated events respect every
precedence strictly, so there is always room.

**Realize the dates.** Use a flat spacetime with c = 1. Put each
reader's events at its own fixed spatial point, choosing the
points closer together than the smallest positive date gap on
a required transfer. Every transfer can then be causal.
For a marked tick of date length L and proper length T, we have
T ≤ L ≤ GT. Between each two consecutive entries in that tick
let the reader travel out and back at speed
\(\sqrt{1-(T/L)^2}\), turning halfway in coordinate time.
This preserves all entry positions and gives total proper
duration T. Parallel separate tracks suffice. Outside the marked
ticks the reader may stay at rest. The greatest duration between
any two marks at one point equals their date difference. Adding
the tick bounds gives the required bound on every marked span.
This proves existence. The records need not select this geometry.

## If the clock shapes are unknown

Let H ≥ 1 bound the longest tick divided by the shortest at
each reader. Allow distinct scales x and y so ticks at A lie in
[x,Hx] and those at B in [y,Hy]. For each span at B enclosing a
span at A, divide the number of enclosed A ticks by the number
of enclosing B ticks. Let α be the largest such fraction, or zero
if there is none. Write β for the reverse maximum.

With r = y/x the exact test becomes

    α < GH r,     β r < GH.

Necessity follows by using the shortest allowed inner ticks and
longest outer ticks. For sufficiency apply the date argument with
fixed durations x and y and bound GH. For each tick of date length
L at A choose proper duration min(L,Hx), and likewise at B with
Hy. Then L is at most G times the chosen duration. The same
out-and-back construction works. Hence some scales work exactly
when \((GH)^2 > \alpha\beta\). The restriction to G,H ≥ 1
remains. In particular at fixed H the infimum of GH is
max(H, √(αβ)). It is attained exactly when H² > αβ, at G = 1.
The [three-reader comparison](../clock_crossing/MOTION.md)
has a different lower bound and the same restriction G ≥ 1.
When H = 1 and β is positive, the period ratio lies
strictly between α/G and G/β. If β vanishes there is no upper
bound.

The [reader](read.py) checks proposed durations directly and
returns witnesses for both maxima. The [tests](../../test_clock_enclosures.py)
also solve the date inequalities without reducing the crossings.
The argument with ordered pieces applies to two readers. Further
clocks constrained at the same time can give further cycles.

## Why a single tick does not suffice

The [separated readers](README.md) give a stronger example.
Take just the order of the forecast marks at distance d = 3
or 5 contacts. Every positive ratio of proper periods fits
even if each individual tick maximizes elapsed time and even
if all unrelated **marks** must be spacelike.

Choose the two periods. Call the longer P and the shorter S.
Give Aᵢ date iP and Bⱼ date (j−½)P in flat space. Set

    a = √(P²−S²)/2,     R = (d−1)P/2.

Put the slower clock at rest at \((0,\sqrt{R^2-a^2})\).
The faster clock alternates between \((a,0)\) and \((-a,0)\),
travelling straight between marks and turning at the marks.
Either A or B can be the faster clock. Each moving tick has
proper length \(\sqrt{P^2-4a^2}=S\). Across two such ticks
the clock returns to its starting place, so D/T is P/S.

Every cross distance is R. Reported comparisons have date
gaps at least dP/2. Unrelated marks have gaps at most
(d−2)P/2. Thus the exact causal order on these marks holds
whatever P/S. This example specifies only the marked events.
It makes no assertion about the intermediate payment paths.
R and the dates are choices in the example.

## What motion would steady periods require?

In Minkowski space take a frame in which both readers have speeds
at most v < 1 over the measured spans. For each reader the
coordinate duration is the integral of the Lorentz factor
against proper time, and D cannot exceed this duration. Thus
\(G=1/\sqrt{1-v^2}\) works. Conversely, for that G the flat
construction above never exceeds v. For steady periods with
unknown ratio and positive αβ, the exact condition on this
speed ceiling is

    v² > 1 − 1/(αβ).

This is sharp when only the recorded precedences must hold.
The ceiling concerns motion in one common frame. Constant
relative motion alone still leaves both paths maximizing.

One can also dispense with a preferred frame. On the enclosing
spans attaining α and β write K for the total change of
four-velocity along each span, measured in rapidity. For a
piecewise smooth timelike path this is the integral of the
magnitude of proper acceleration against proper time, with
each jump contributing the relative rapidity across it.

To see the bound, join the two velocities at each jump by
a straight boost and take the rest frame of the velocity
halfway along the resulting velocity curve by length. In that
frame write a unit four-velocity as
\((\cosh h, \sinh h\, n)\) with n a unit spatial direction.
The squared length element on the velocity hyperboloid is
\(dh^2+\sinh^2 h\,|dn|^2\), by differentiation. Hence h from
the midpoint is at most K/2 on either half. Coordinate time
on the span is at most \(T\cosh(K/2)\), so the same bound
holds for D. Each span can use its own frame.

The enclosure attaining α requires \(D_B/T_B>\alpha/r\).
The one attaining β requires \(D_A/T_A>\beta r\). Multiplying
gives

    cosh(K_A/2) cosh(K_B/2) > αβ.

If αβ ≥ 1, at least one of these two spans has
\(K > 2\,\operatorname{arcosh}(\sqrt{\alpha\beta})\).
This lower bound uses Minkowski spacetime. The general enclosure
test still applies without it, but a long geodesic in curved
spacetime can fail to maximize elapsed time.

## Repeated enclosures

When αβ ≥ 1 the same reader has to exceed the speed threshold
in every inertial frame, though the records may leave its
identity open. One fixed enclosing span has D/T greater than
√(αβ), independently of the frame.

Take adjacent readers, still with steady periods. Count every
single B tick enclosing at least two A ticks and likewise in
reverse. If A's period is at least B's, every such B tick has
D/T > 2. Otherwise every such A tick does. Each selected tick
of the shorter clock needs more than \(2\operatorname{arcosh}2\)
of rapidity change within that tick in Minkowski spacetime.
The interiors are disjoint, so these lower bounds add. Jumps
at shared endpoints are unnecessary in the count.

## How curvature can change the conclusion

The speed and turn bounds above use global Minkowski space.
Here is a counterexample for the two enclosing spans in a
static metric. It is an alternative description of an example
order, with no assertion about the repair law's geometry.

Use \(ds^2=-N(x)^2dt^2+dx^2\) and a positive smooth N with
a minimum of ½ at x = 0 and a maximum of 1 at x = 1/10.
For instance \(N(x)=(3-\cos(10\pi x))/4\). Both stationary
paths are geodesics since N has zero derivative there. A
signal can cross in coordinate time at most 1/5 along a null
path, so allow ½ for each communication and positive handling.

B at the minimum counts two unit ticks from date 0 to 4.
A at the maximum counts three from ½ to 3½. Exchange places
after date 4 and repeat with roles reversed. To align the
marks exactly, take the two trips along the same track in
opposite directions, each of proper length 3/2. Such a trip
exists by traversing the segment uniformly in a coordinate
duration L. For L = 1 it is timelike and shorter than one
proper unit. Its proper duration is continuous and grows
without bound as L increases. At the maximum, A waits ½
before departure and B waits ½ after arrival. Thus A's first
outer mark at date 4+L is two proper units after its last
inner mark. B's first inner mark at 4+L+½ is two proper units
after its last outer mark. Intervening unit marks fit both
trips. Turns can occur outside the enclosing interiors.

The two enclosures give a product of at least 9/4, yet
the readers can rest with zero acceleration inside both
outer spans. The product bound on D/T still holds. Even
flatness alone needs care for the turn estimate. On a
spatial circle a constant velocity traveller can return to
the same position with less proper time than a stationary
one and no acceleration. The global rest frame argument
for bounding D by the traveller's duration then fails.

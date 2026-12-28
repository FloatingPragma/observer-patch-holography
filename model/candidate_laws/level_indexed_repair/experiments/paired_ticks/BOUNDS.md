# How much must a flight clock vary?

**Level-indexed repair v0.1 · 2b.** The [two-clock argument](../flight_geometry/README.md)
uses a station tick enclosed by another. Using all the enclosures on
one flight gives a quantitative bound even when every station chooses
its own scale. The physical calibration and final law remain open.

## A comparison on one path

Use consecutive visits of the identified original to each station s
on an isolated release. A tick I joins two such visits at s. Suppose
a common reconstruction gives the station positive finite proper time
τ(I) and lets observers join its segments to the original's causal path.
Write D(I) for the supremum of possible proper times between the two
endpoints. If it is infinite, the lower bound is automatic.

Let x(s) be the shortest tick at s in the experiment. Let R be the
largest D(I)/x(s) across ticks and stations. Inside an outer tick,
pick complete ticks with disjoint interiors in receipt order. They can
share endpoints. Follow the original to each selected station, follow
its worldline for the tick and then resume along the original. The
connectors can have zero duration. Thus

    R x(s) ≥ D(I) ≥ sum of x(v) over the selected inner ticks at v.

For each station take the largest such packed sum over all its ticks
and the trivial value x(s). Call the result F(x) at s. The shared
calculation takes a common minimum per station across the specified
releases. It never joins endpoints from different flights.
Stations with no complete tick can be omitted. An arbitrary positive
weight there enters only the trivial comparison with itself.

## Exact bounds

A nonzero nonnegative vector v with F(v) ≥ L v gives a lower bound.
Take the smallest x(s)/v(s) among v(s)>0 and call it k. Since x ≥ k v
and F is monotone and positively homogeneous,

    R x(s) ≥ F(x)(s) ≥ k F(v)(s) ≥ k L v(s) = L x(s)

at a minimizing station. Conversely, strictly positive u with
F(u) ≤ U u gives an upper bound on the infimum required by this
finite system of inequalities. Such a vector alone supplies no
geometry. The physical conclusion uses the lower bound.

| Experiment | Lower L | Upper U for the inequalities |
|---|---:|---:|
| Whole Level 1, one grant at 100 | 47.04161 | 47.04162 |
| Bounded Level 202, twelve clocks, 36 receipts | 5.71911 | 5.71912 |
| Same three arms, all 1,976 common receipts | 12.78763 | 12.78764 |
| Bounded Level 202, isolated grant 14 | 60.27511 | 60.27512 |
| Bounded Level 202, isolated grant 15 | 13.92622 | 13.92623 |
| The 32 isolated grants, common station scale | 68.36153 | 68.36154 |

For Level 1 use the [ordinary placement](README.md).
For Level 202 use [the released trials](../../observer_trials/README.md)
with seed 1499, placement 1, stock four and reversed receiver priority.
After clearing the six neighbouring grants, grant at 0 and clear each
flight before the next. The two common readings above stop on the
19 to 8 payment before the grant-15 funding choice. The isolated rows
include the whole release, with no reserve intervention.
The joint result uses comparable physical
durations across flights. Grant 14 alone already implies its own bound.
The different preparations give no scaling law between levels.

The [integer verifier](bounds.py) reconstructs the paths and searches
for the two vectors by an iteration over intervals sorted by end point.
For each lower-bound failure it removes the failing component. For an
upper-bound failure it raises the component to cover the required sum.
The search need not converge in general. An independent backward
recursion checks both final inequalities by integer multiplication.
At an inner start, either skip it or add its weight and resume at its
next visit. No numerical convergence criterion enters the result.

## An exact check using just twelve clocks

Take the [36 enrolled receipts](../flight_kinematics/clock-group.json).
Each station has three. In the list restricted to these stations,
two of its receipts are adjacent. Call that tick short and the other
long, referring only to position on this list. All short ticks have
disjoint interiors. The long ticks enclose the following short ticks.

| Group in order | Stations | Short ticks enclosed by each long tick |
|---|---|---|
| A | 34, 82, 283, 338 | Later members of A and all of B, C and D |
| B | 401, 466, 610, 778 | Later members of B and all of C and D |
| C | 1652, 1277 | Later members of C and all of A |
| D | 350, 409 | Later members of D and all of B |

Choose weights so each long tick encloses λ times its station's
weight in short ticks. Write t = 1 + 1/λ. Starting with outside sum
S in the last column, work backwards through a group of n members.
Each gets the current sum divided by λ, increasing the sum by the
factor t. The group weighs (tⁿ − 1)S. Using group names for totals,

    A = (t⁴ − 1)(B+C+D)       B = (t⁴ − 1)(C+D)
    C = (t² − 1)A             D = (t² − 1)B.

Thus A = t⁴ B and **(t⁸ − 1)(t² − 1) = 1**. The product decreases
continuously from infinity to zero as λ grows from zero. The
[rational check](../../test_paired_ticks.py) brackets its root
between 5.71911 and 5.71912. Set B = 1 and work backwards as above
to obtain positive weights. These certify the lower bound. They
also attain the upper inequality at λ. Any enclosed long tick can
be replaced by its own enclosed short ticks for a gain since λ > 1.
This proves optimality for the packing inequalities on these 36
receipts. A spacetime realizing them could face further restrictions.

## What would an independent motion instrument have to see?

If H bounds each station's longest tick divided by its shortest and
G bounds D(I)/τ(I) on every tick, then R ≤ GH. Constant periods
therefore require some large departures from maximum aging. Maximizing
paths require some large changes in period.

In one flat 3+1 chart, let M bound the relative Lorentz factors
between velocities within each tick. The [four-velocity bound](../flight_kinematics/README.md)
gives G² ≤ (1+3M)/4. Consequently H√(1+3M) ≥ 2L. On the very same
twelve clocks, steady individual rates require a relative factor
with supremum above **43.277**, strengthening the four-inner-tick
bound of 21. If M ≤ 2 instead, some station's period varies by a
factor above **4.323**. On the whole common prefix, the steady-rate
lower bound on M exceeds **217.697** somewhere among the larger set
of stations. An independent sky measurement would need stable
directions and a bound on missed turns. These books supply neither.

In Minkowski space consider one station segment of total rapidity
variation K. In units c=1 this is the integral of the magnitude of
proper acceleration over proper time, including the hyperbolic angles
of any abrupt changes of velocity. Interpolate jumps on the future
unit hyperboloid. Choose w halfway along the resulting four-velocity
curve by its length. Every velocity lies within hyperbolic distance
K/2 of w by the triangle inequality. In the rest frame of w each time
component of the four-velocity is therefore at most cosh(K/2).
Integrating bounds the elapsed coordinate time, which in turn bounds
the endpoint chord's proper length. Hence

    D(I) / τ(I) ≤ cosh(K/2).

Two equal proper-time legs at opposite rapidities about w attain the
chord bound in unrestricted Minkowski space. Thus with constant
proper periods, the isolated grant-14 experiment requires total
rapidity variation of at least 2 acosh(60.27511), about 9.584, within
one station tick in a flat fit. This is a requirement on that
interpretation. No accelerometer supplied it. The published flat
examples allow unrestricted turns. Independent bounds on turning
and clock variation at the same contacts would test the interpretation.

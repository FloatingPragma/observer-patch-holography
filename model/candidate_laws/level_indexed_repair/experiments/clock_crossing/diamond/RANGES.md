# Can arbitrary clock rates make the returns straight?

**Level-Indexed Repair v0.1 · 2b · Shared causal order.** On
the complete Level 3 sphere and the bounded Level 202 patch,
three observers and a centre have a set of comparisons that
cannot come from direct travel at one speed between stationary
points in Euclidean space of any dimension. The test allows a different
positive duration for **every** local tick. The larger tests
also allow a fixed nonnegative delay for each station to send
and another to receive. A [second test](GEOMETRY.md) asks
whether changing the curvature could account for these reports.

This conclusion requires the measured order to give both sides
of a signal threshold. A missing comparison need only mean
that the signal did not travel on these payments. Routing on
the screen is a live alternative. The test does not infer a
physical speed, acceleration or gravity. The final law remains open.

## What the observers compare

Use the order of local books and the matching issue and receipt
of each payment. Call every third receipt at a station a close.
These comparisons concern closes of registers on lane 0. Take
a station I and another station J. The notation (k,d) means
all four of the following facts.

* I's close k is below J's close k+d in the order.
* I's next close is not below that event.
* J's event is below I's close k+2d.
* It is not below I's close k+2d−1.

For example, on the bounded patch with seed 78197, let I be
306 and J be 2140. In the first comparison at d=12, J's close
13 lies above I's first close. It lies below I's close 25.
Moving either I boundary one close inward loses the corresponding
comparison. The [ticket reader](four.py) establishes all four
facts by propagating bits for just the queried closes along the
actual payments. The [separate check](../../../test_diamond_clock.py)
traces the latest reachable credits for every comparison in this panel.

### The readings

Start from the centre O. Use distance in pairs of contacts only
to select stations. Choose the first triple A,B,C in address order
each at distance r from O and 2r from each other. Use every arm
as I. For each of the following rows take every indicated k.

| J | d | k |
| --- | ---: | --- |
| O | r | 2, 4, …, 4r−2 |
| Each other arm | 2r | 1, 3, …, 2r−1 |
| O, extra test for r ≥ 5 | r | 1 |
| First station two contacts towards O, for r ≥ 5 | 1 | 2, 4, …, 2r−2 |

[New settlements](range_runs.py) use placement 1, seed 78197
and four initial units unless stated. These are counts of
comparisons, many involving the same events.

| Opening | O | r | A, B, C | All four facts |
| --- | ---: | ---: | --- | ---: |
| Level 3 | 2302 | 4 | 1470, 1854, 2526 | 45/45 |
| Level 3 | 2302 | 5 | 1458, 1842, 2514 | 72/72 |
| Level 3 | 2302 | 6 | 854, 1974, 2134 | 87/87 |
| Bounded 202 | 1338 | 4 | 570, 1604, 2414 | 45/45 |
| Bounded 202 | 1338 | 5 | 428, 1860, 2732 | 72/72 |
| Bounded 202 | 1338 | 6 | 306, 2140, 3072 | 87/87 |
| Level 3, two units | 2302 | 4 | Same arms as above | 3/45 |
| Level 3, two units | 2302 | 5 | Same arms as above | 9/72 |
| Level 3, two units | 2302 | 6 | Same arms as above | 13/87 |

On the last row three comparisons run beyond the stored prefixes.
On the [earlier books](../../interval_clock/README.md) at r=4
the checks give 45/45 at Levels 2, 3, 4, reversed Level 3 and
bounded 202. At two units 7/45 match, 36 fail and two lack a
prefix. We do not apply the implication to a failed panel.

The native second monitor must be on lane 1. In separate matched
placements at r=4 put it one contact short of J on a shortest
route from I. At its close k+d the last reported close of I is
k, and I first reports that monitor close at k+2d−1. This
additional forecast holds in 45/45 comparisons on each new
four-unit opening and 0/45 at two units. No monitor supplies
an edge to the ticket reader.

## An inequality without synchronizing clocks

Test the following reconstruction. Each station has arbitrary
strictly increasing dates T on one proposed flat chart. In this
chart let the directed travel threshold from I to J be a fixed
number b(I,J). A comparison holds exactly when the date gap
reaches this threshold. Write D(I,J) for the sum of the two
directed thresholds. There is no assumption of equal outward
and inward travel times. The dates belong to the proposed
description, never to the repair scheduler.

Subtracting the unknown date of J's event from the two
comparisons involving it gives

    T(k+2d−1) − T(k+1) < D(I,J) ≤ T(k+2d) − T(k).

All T here are local to I. Let Zᵢ = D(I,O). Sum the 2r−1 outer
windows with d=r, then the r inner windows with d=2r for a
single other arm J. Their duration sums are identical. In
units of two successive local ticks, the first sum counts
blocks of length r at 2r−1 consecutive starts. The second
counts blocks of length 2r−1 at r starts. Each block begins
at or after close 2. Interchanging the two summation indices
equates the coefficients of every individual tick. Thus

    (2r−1) Zᵢ ≤ common sum < r D(I,J).

Using J's own book in the same way gives

    D(I,J) > κ max(Zᵢ,Zⱼ),    κ = 2 − 1/r.

For straight travel at one speed with zero endpoint costs,
D is proportional to Euclidean distance. For any three vectors
from O, the sum of squared pair separations is three times the
sum of squared radii minus the squared norm of the vector sum.
But the measured lower bounds require more than κ² times the
sum of squared radii, since each maximum squared is at least
the mean of the two squares. Already at r=4, κ² = 49/16 > 3.

## Allowing fixed send and receive costs

Use r=5 or 6. Write D(I,J)=L(I,J)+uᵢ+uⱼ where L is Euclidean
distance in round-trip units and uᵢ is the sum of I's two
nonnegative fixed costs. For the nearby station N, sum its
r−1 outer windows of width two. They exactly fill the inner
window for O at k=1. Hence

    (r−1) uᵢ ≤ (r−1) D(I,N) < Zᵢ.

For each pair scale by the larger of Zᵢ and Zⱼ. Call the two
scaled costs x and y. The scaled Euclidean radii are at most
1−x and 1−y. The scaled separation exceeds κ−x−y. Throughout
the box from 0 to 1/(r−1) in each variable,

    κ−x−y > √(3/2) √((1−x)²+(1−y)²).

The difference is concave, so the four corner checks suffice.
At r=5 the smallest difference of the **squares** at the
corners is 1/400, at x=y=1/4. The tests check both sizes using
rationals. Undoing the pairwise scaling and summing the three
squared bounds again contradicts the Euclidean identity.

The argument permits arbitrary zero points, changing clock rates
and fixed station costs. It uses no angles, coplanarity or contact
lengths as measured distances. Link-dependent delays, incomplete
delivery, changing positions and other descriptions of the
observed order lie outside the exclusion.

## How much variation can a missing payment hide?

At r=6 even a limited failure of prompt delivery is insufficient.
Use the same stationary model with baseline directional
thresholds b. A comparison can never arrive earlier than b.
Allow the report to be absent up to a later threshold b+e,
at which it must have arrived. The nonnegative allowance e can
differ by direction. Within this band delivery can vary from
one event to the next. Define E(I,J)=e(I,J)+e(J,I). D and Z
continue to denote **baseline** round trips. Suppose

    E(I,O) ≤ ε Zᵢ,     E(I,J) ≤ ε max(Zᵢ,Zⱼ),     ε = 9/200

for arms I and distinct arms I,J. The outer window still bounds
D from above. Its two positive comparisons cannot arrive early.
The inner window now bounds D+E from below because both missing
comparisons must lie below their respective guarantees.
Thus the same sums require

    D(I,J) > (κ−ε) max(Zᵢ,Zⱼ),
    (r−1) uᵢ < (1+ε) Zᵢ.

Only the no-early-arrival condition enters for the short link.
Replace κ by κ−ε in the corner test and raise the maximum cost
to (1+ε)/5=209/1000. All four differences of squares remain
positive. Therefore at least one of the proposed guarantees
must fail if the baseline model and no-early-arrival condition
hold. The 4.5% is a sufficient exclusion bound in units of
a baseline **radial round trip**. No clock here measures that
latency in seconds.

There is a simple alternative for the queried comparisons alone.
Place O at the centre, the arms at radius r, and each N one
unit inward on its ray. Give all closes date k at index k.
Pass every arm-to-arm signal through O, taking 2r units, and
allow direct travel on the radial and short links. These
thresholds realize all the queried brackets. They need no
curvature. This example does not model the rest of the books
or identify the route that any particular payment used.

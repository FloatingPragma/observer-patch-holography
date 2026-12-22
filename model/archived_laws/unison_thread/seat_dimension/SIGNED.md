# Where the 3+1 description works and where it breaks

**Each observer 0 can fit all its active closes, a selected
set of sharp readings and one moving path in a 3+1 chart.**
Those comparisons require three spatial coordinates in this
class. The fit fails two extension tests on both histories.
The moving hand cannot keep unit proper time on the selected
journey, and a larger set consisting entirely of sharp detector
events cannot have exact flat 3+1 contact cones at any clock rates.

[Plan](SIGNED_PLAN.md) · [Order and charts](signed.json)
· [Seven-source certificate](seven.json) · [Independent checks](test_signed.py)
· [Lean](../clock_past/Dimension.lean)

## 1 · Which measurements?

Use the [two complete ordinary Thread histories](../seat_clock/README.md).
Receiver 0 has the verified active records at its seal, including
the reports of other homes. Receiver 1279 agrees. Use active
closes at 0 from 1 through 125 or 652. The first label measures
the end of the first active interval on that reference, with
$\pi/(6\ln 3)$ per interval. Equating the rate of this clock
with proper time on an inertial axis is a hypothesis.

For the distant sample require an actual sharp read at each
source and query. Compare their **events**, allowing paths
through all recorded appointments between them. The polarity
of the outcome is withheld. As in the [all-close comparison](README.md),
each bit records whether either event can reach the other
through those contacts. The comparisons test a proposed
physical meaning of that order. They do not require a plus
answer to cause another plus.

## 2b · The six-source check

Use the [earlier search](../clock_past/hill.py) initialized
192 times, with its seed 166307. The table gives the label
and home of each sharp measurement in bit order. These are
retrospective witnesses. No maximality is claimed.

| L3 | Sharp readings searched | Six sources (label, home) | Missing mask |
|---|---:|---|---:|
| 1963001 | 6,764 through 65 | (19,94), (19,613), (20,1275), (21,367), (17,911), (25,756) | 37 |
| 1973001 | 7,272 through 63 | (6,1030), (9,868), (6,493), (4,965), (12,168), (13,100) | 38 |

All other masks occur. An exact common flat 3+1 description
would forbid that last pattern by the [six-point theorem](../clock_past/SIX.md).
Neither missing mask occurs among the remaining closes through 97.
At 97 all six sources can reach every home and therefore all later
active closes. Neither test refutes the chart. They are checks
on two particular extensions. Passing them does not give an embedding.

### Constructive fit with the moving path

Take the first five sources and the earliest other sharp query
for each of their 32 patterns. The [finite bound](../clock_past/Dimension.lean)
requires at least three spatial coordinates. Include every
active close of 0, counting home 0 on write 1 only once on
1963001. Then extend the sample by the actual close positions
from the two-interval [moving clock](../seat_radar/README.md)
to its first sharp read. The intermediate positions are
reported contact closes, with no requirement of a sharp
measurement at each. Both final detectors read minus.

| L3 | Path of homes through readout | Events including 0 | All pairs | Smallest absolute squared interval in grid units |
|---|---|---:|---:|---:|
| 1963001 | 269, 264, 266, 260, 260, 261, 262 on 3–9 | 168 | 14,028 | 368,139,674 |
| 1973001 | 543, 540, 541, 541 on 20–23 | 693 | 239,778 | 87,095,226 |

The [coordinates](signed.json) are integers in units of
$10^{-5}$ reference intervals at light speed one. Put 0's
closes at $(100000i,0,0,0)$. Assign the remaining coordinates
in `off_axis` order. A numerical search proposes coordinates.
Integer arithmetic verifies every pair, including time
direction for comparable pairs and strict spacelike separation
for the others. Tests reconstruct each relationship from
both endpoints' peer orders. Every selected event reaches
0 by 97, so comparison to 0 for the whole suffix follows.
A separate fit also succeeds before adding the path.

This establishes **exactly three spatial coordinates for
those finite order panels in the specified class**. The
coordinates are fitted. They supply no action, signal speed
in SI units or prediction of the measured sign values. A
follow-up search with one sharp representative of all 63
six-source patterns and the path did not find a chart in
12 starts per history. That numerical failure gives no
exclusion.

### The moving clock check

In either chart the same hand travels through three consecutive
closes at the start of the added path. The [brackets](../seat_radar/README.md)
require every flat chart with this central clock to give at most
$\sqrt 2$ proper units from 3 to 5 on 1963001 and one from 20
to 22 on 1973001. Both journeys would require two if a free
turn were one unit of proper time. This contradiction applies
even to coordinates different from the displayed ones. The
[statistical test](../seat_clock/README.md) separately tests
how much the records allow two common clock rates to change.

## A stronger exclusion using only sharp events

This follow-up uses the six-source result. For each other
sharp event test it as a seventh source. Use every remaining
sharp reading from that prefix as a possible query. Pair
each mask m with its bitwise complement $127-m$. Require
a witness for **at least one** member of every pair. Eight
seventh sources qualify on 1963001, two on 1973001. Take
the first by label then home. The [table](seven.json)
lists an actual signed query per pair.

| L3 | Seventh (label, home) | Eligible queries | Distinct masks of 128 | Pairs covered of 64 |
|---|---|---:|---:|---:|
| 1963001 | (35,388) | 6,757 | 81 | 64 |
| 1973001 | (26,1003) | 7,265 | 82 | 64 |

**Why this suffices.** Write $Q(p)=t^2-|\mathbf x|^2$.
The seven vectors $(1,p_i,Q(p_i))$ in six dimensions have
a nonzero linear dependence w. The constant component forces
positive and negative weights. Expanding the squares gives

$$
\sum_i w_i Q(p_i-q)=0
$$

for every test event q. Consider the mask with set bits for
all nonnegative weights. At a query with this mask, set bits
require nonnegative intervals. All negative weights multiply
strictly negative intervals, making the sum strictly positive.
At a query with its complement, all positive weights multiply
strictly negative intervals, making the sum strictly negative.
Either query contradicts the identity. Null comparable pairs
are allowed. The [Lean proof](../clock_past/Dimension.lean)
`Thread.OrderDimension.half_obstruction` proves this implication.
The mask tables supplying its premise are checked in Python.

**Sensitivity.** At 1963001 the pair 42 and 85 depends on two
queries at the same local label as one anchor, at different
homes. Excluding every query sharing any anchor label leaves
63 pairs there and 64 on 1973001. Restricting to earlier
or later labels alone loses the exclusion on both. The
[all-close test](README.md) separately excludes exact cones
without any same-label queries.

These exclusions concern exact preservation and reflection of
the proposed contact paths by one common flat cone chart. The
same obstruction applies if a conformal chart preserves the same
criterion throughout. It leaves open measured signal orders,
additional causal access, delays, coarser descriptions and more
general curvature. No inference of a fourth spatial dimension
or a source of gravity follows.

## Reproduce

Use the [verified reports](../seat_clock/REPLAY.md) and the
[Lean command](README.md#reproduce). The tests use the stored
integer coordinates. A new numerical search can find other
valid coordinates.

~~~sh
p=model.candidate_laws.unison_thread.seat_dimension
d=model/candidate_laws/unison_thread/seat_dimension
python -m "$p.signed" --search
python -m "$p.seven" --search
python -m "$p.signed"
python -m "$p.signed" --wide
python -m "$p.seven" | cmp - "$d/seven.json"
python -m pytest -q "$d"
~~~

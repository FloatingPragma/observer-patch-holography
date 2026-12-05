# Four Level 1 readers agree on an order, not a metric

Observers **0, 16, 3 and 4** compare the supplying records behind
their own journals. The last three are the three enrolled neighbours
of observer 0, in its slot order. This is the complete Level 1
`20261203-electric-seams-v1` run, with manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The replay checks all 978 native snapshot events against the
independently decoded archive.

## Shared history and a held prediction

Take a tip on each observer's own book. Trace its previous home
entry and the supplying records that carried new origin facts. Follow
those witnesses back recursively. Event identity is **writer plus
local version**, not a common timestamp. Compare the relative orders
of events with the same identities in two such histories. Each
credited-past view is predecessor-closed. Its reconstruction uses
retained supplier identities from the checked journals or literal
kernel replay, not a claim that each original book stored the
entire expanded causal history.

At the four version-3 tips there are 13 common events. At the
version-11 tips each observer reconstructs a different number of
events, respectively **396, 370, 387 and 419**, but there are
**326 events common to all four**. The 52,975 possible unordered
pairs of those shared event IDs get the same precedence or
nonrelation labels under all four reconstructions. The six
pairwise overlaps each pass as well. Including all consulted
predecessors can enlarge the histories but does not change the order
labels on these already common credited IDs. These are matched
orders from archived records, not multiple independent preparations.

Test stationary flat effective geometries only on shared events
**written by one of the four named observers**. The version-3
subset has nine such events and 36 pair labels. The version-11
subset has 31 and supplies **429 additional held pair labels**,
of which 390 are comparable. Three explicit exact-coordinate
models fit every early and held label. None assigns coordinates to
the other 295 shared events. The coordinates are determined only
by the stated early inequalities, but this archived comparison was
exploratory, not a blind preregistered experiment.
[Exact data, chart coordinates and held comparison](shared-order.json)

## A conditional lower bound on spatial dimension

Here the geometric hypothesis is that the four named clocks are
stationary in one flat frame, have equally paced ticks, and record
the prompt causal order sampled at those ticks. Distances in the
comparison use unit signal speed and one tick as the length unit.
This is a test of the hypothesis, not a claim of a calibrated
native speed, equal clock rates, or measured stationarity.

For receivers separated by distance (d), let (s) be their
unknown clock-zero offset difference. A forward match at tick
difference 1 requires (dle 1+s); the reverse match requires
(dle 1-s). Thus the early records on each centre-to-neighbour
line imply (dle 1), without needing to fix the zero difference.
For each leaf pair neither lag-one orientation is a causal relation,
so (d>1), since at least one of their two elapsed differences
(1+s) and (1-s) is at least 1. Three leaf positions cannot all
lie at pairwise distance greater than 1 within distance 1 of the
centre on a line: two would occupy the same half of that interval.
**Stationary 1+1D with equal clock pace is excluded under this
specific order-reading hypothesis.** Moving markers, unequal
clock gains or non-prompt delays are not covered by that inference.

Both planar and nonplanar charts survive. For example, for the
two nonplanar charts the three leaves can be placed on orthogonal
axes at distances (3/4) or (7/8) from the centre. Their spatial
tetrahedra have volumes (9/128) and (343/3072), respectively,
in chart units. They both pass the complete held order test on the
named writers. These are model tetrahedron values, **not measurements
of the proper four-volume of an observer's causal interval**.

The smallest independent range check separating these three
particular charts is a calibrated range between observers 16 and 3.
The three predictions for squared separation are (53/32),
(9/8) and (49/32). For instance, a resolved prompt signal with an
independently controlled return delay could test that comparison.
No such range is supplied by the journal, and separating these
three examples would not establish a general 3+1D geometry. Establish
the calibrated geometry on the same causal domain before assigning
volumes to its growth.

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.shared.replay --verify
```

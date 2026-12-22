# How many spatial directions does a finite order require?

**Two selected sets of 35 recorded closes admit exact charts
with three spatial dimensions and one time dimension.** Both
contain home 0. Under the stated rule for interpreting missing
paths, fewer spatial dimensions fail. This result depends on
which readings transmit information. In the same histories,
taking contacts alone and demanding that their paths give the
exact causal order of a flat chart leads to a contradiction
even in three spatial dimensions.

[Reader](order.py) · [Probe addresses and counts](order.json)
· [Second delivery and geometric checks](test_transit_order.py)
· [Finite separation theorem](Separation.lean)

## 1 · Which records enter?

Take two ordinary, completely settled Shuttle spheres. Receiver
0 opens its own delivered reports at its seal. Receiver 1279
repeats the analysis from its separate delivery. The reference
clock counts $\pi/(6\log 3)$ per active write at each origin.
Labels below are indices on those clocks. A common label does
not assign simultaneous events in the chart.

| L3 start | Writes | Receiver 0 seal | Receiver 1279 seal |
|---|---:|---:|---:|
| [818010](../circulation/level3_repeat/receipts.json) | 514 | 562 | 558 |
| [919006](../propagation/held_l3/receipts.json) | 1,717 | 1,765 | 1,761 |

Use the actual order of all three contacts at each home on
each write. Under **contacts**, each party's output at a
meeting can depend on both inputs. A close follows its
three contacts. The next write starts from that close.
Under **contacts and rings**, keep those paths and also
allow a direct path from a previous close to the current
close of any home sharing a corner. This extra dependence
advances one write. It cannot relay again within that write.
Both rules are hypotheses about causal access. The archive
records the comparisons and the meter copies. It does not
record a separate light pulse on every path.

The geometric test assumes that **exactly** the comparable
pairs in the chosen order can be related by causal curves
in the chart. In particular each failed connection in both
directions must imply spacelike separation. A detector
that ignores a received signal, a slow relay or an extra
unreported route could violate this condition. This
hypothesis is stronger than requiring every reported
influence to be causal.

## 2b · A 35-event chart including the receiver

Use **contacts and rings**. Select five anchors at close
100. For every other close at label 93 or 107 record a
five-bit word. Bit $j$ is one when the earlier probe at
93 can reach anchor $j$ at 100, or the later probe at 107
is reachable from that anchor. Each route increases
the close label, so reverse reach is impossible. Use bit
value $2^j$ with $j$ starting at zero in the given list.

| Start | Anchor homes in order | Earlier probes | Later probes | Earlier to later comparisons |
|---|---|---:|---:|---:|
| 818010 | 0, 654, 572, 1204, 1019 | 22 | 8 | 176 |
| 919006 | 0, 1244, 565, 1204, 1019 | 21 | 9 | 189 |

The two layers of 1,280 probes each realize all 30
nonempty proper subsets in their union on each history.
Take one probe per subset in increasing bit order, using
the least unused address, preferring the earlier layer
except for word 28. Exclude the five anchor homes from
this selection. For instance word 3 on 818010 occurs
just once, at 93 on home 461. The [receipts](order.json)
give both counts for every word under `patch`. Each
earlier probe reaches **every** selected later probe,
including pairs whose words have no common bit. This was
checked by replaying all fourteen writes without limiting
paths to the anchors. Distinct closes at a single label
are unrelated. These tests cover all 595 distinct unordered
pairs on each panel.

The anchors and time windows were found by searching the
known contact records for many different words. A search
changed one address at a time to increase coverage. The two
panels use different addresses. These are finite existence
examples. There was no selection for particle content or
a successful forecast. The names `short` and `held` in the
files identify earlier archives. Neither was held out here.

### Lower bound with arbitrary timing

For an anchor $A_i=(t_i,x_i)$ and probe $q=(u,y)$ let
$g_i(q)=\|x_i-y\|^2-(t_i-u)^2$. The required causal
comparisons have $g_i\le 0$, and the misses have $g_i>0$.
Suppose the anchors are affinely dependent as **spacetime**
vectors. Then some nonzero coefficients $c_i$ sum to zero
and satisfy $\sum c_i A_i=0$. Hence

$$
\sum_i c_i g_i(q)=\sum_i c_i(\|x_i\|^2-t_i^2)
$$

is independent of the probe. A probe comparable to just
the positive coefficients forces a negative sum. A probe
comparable to just the negative ones forces a positive sum.
Both exist. This is impossible, even if each probe gets
its own common threshold on the squared intervals. Five
anchors therefore need at least four spacetime coordinates.
If all five anchor times are the same, their **spatial**
positions alone must be affinely independent, which would
require four spatial coordinates.

[Shuttle.Separation.bound](Separation.lean) checks the
affine argument allowing arbitrary fixed anchor biases.
`no_slice` gives the simultaneous case in 3+1. This test
extends the [earlier Loom comparison](../../unison_loom/DIAMOND_PLAN.md#algebraic-check-in-both-time-directions)
by using all subsets in the union of the two probe layers.

### A positive construction

Use light speed one. Place the first two anchors at the unit
vectors along one axis with opposite signs, both at time
$1/32$. Place the other three on a unit equilateral triangle
centred at zero in the perpendicular plane at time $-1/32$.
One can move the spatial origin to home 0 by translation.
For a selected subset $S$ let $u$ be the indicator that
one group is empty in $S$, minus the indicator that a
group is full. Place its probe at

$$
 y=\left(\tfrac12+\tfrac{u}{8}\right)\sum_{i\in S}x_i,\qquad
 t=\pm\sqrt{1+\|y\|^2-1/1024-u/8}
$$

with the negative sign for the earlier layer. Word 3 has
the negative sign and word 28 the positive sign.
[The exact check](test_transit_order.py) uses spatial units
$(1,1,\sqrt3)/32$ and integer squared times in units of
$1/1024$. After removing a single radical by a signed
comparison of integers, all 595 squared separations have
the required strict signs on both panels. Every timelike
comparison has its required time orientation. This proves
existence on these events without a numerical fit.
The assigned times give no calibration of elapsed time
between writes at a home. Each home occurs only once.

## 2b · A constraint from six anchors

Use **contacts alone**. Five anchors suffice to test a plane.
Six allow a test of the full flat 3+1 interpretation. Use
the same anchor label 100 and all closes one to 21 writes
in either direction. This gives 53,760 probes per history.
Both of the following separately selected panels realize
all 62 nonempty proper subsets.

| Start | Six homes in bit order | Nontrivial probe words counting repeats | Words witnessed only once |
|---|---|---:|---|
| 818010 | 387, 655, 676, 994, 985, 226 | 20,255 | 19 and 49 |
| 919006 | 473, 565, 1076, 1204, 1019, 227 | 20,698 | 9 |

For example on 818010, word 19 occurs only at home 986
at label 95 and word 49 only at home 531 at label 113.
`rows` in the [report](order.json) gives counts in both
directions and one probe address per word, with label
first. It selects the least gap, breaking ties by earlier
label and then lower address. Thus a few missed links can
matter. Repeating the calculation from the second
delivery verifies both presences and absences. No sampling
probability or noise tolerance is being inferred.

The same affine argument now demands five spacetime
coordinates. [Shuttle.Separation.no_flat](Separation.lean)
rules out one flat 3+1 chart even allowing different times,
moving stations and a different squared threshold for
each probe. The exclusion also applies when one conformal
chart preserves these exact causal relations with Minkowski
space. It says nothing about a general curved geometry,
including charts with an intervening boundary that removes
some causal paths.

For a sensitivity control, the reduced anchor-to-probe
incidences alone have a realization in four space dimensions
with unequal times. Use two regular unit triangles in
orthogonal planes. Put the first three anchors at $1/32$,
the other three at $-1/32$. Use the same probe time formula
with $y=\sum_{i\in S}x_i/4$. Words 7 and 56 occur only in
the earlier and later direction respectively. All 372
anchor-to-probe signs are checked. With simultaneous anchors
the six vertices of a regular simplex in the hyperplane
$\sum x_i=1$ of $\mathbb R^6$ work. Place the probe at the
mean of the selected basis vectors at time $\pm1$ relative
to the anchors. The two squared distances are $1\mp1/|S|$.
These last two controls concern only the reduced incidence
tables. No match of all probe-to-probe relations is claimed.

### Which dependencies change the result?

Keep those **six** anchors at each start. Count distinct
nonempty proper words in the same windows.

| Route rule | 818010 | 919006 |
|---|---:|---:|
| Contacts | 62 | 62 |
| Contacts and one parallel corner hop | 49 | 55 |
| Previous own and adjacent versions only | 36 | 31 |
| Local order and only nonzero transfers across homes | 6 | 6 |
| Every preceding close available to every home | 0 | 0 |
| Contacts at the other history's chosen addresses | 46 | 47 |

The first two rows test different orders on the same
reports. Extra paths can remove a separation by making
an earlier miss reachable. Incomplete coverage leaves
the six-anchor exclusion undecided. No row identifies
the physical cone by itself. The [second delivery](test_transit_order.py)
uses sets of source addresses, first-ready contacts from the
two local words and loops from triangle membership. It
checks the counts and selected witnesses independently
of the bit propagation and latest-first layer construction.

The charts supply neither a measured radial ruler nor a
gravitational law. The causal data are compatible with many
length scales. A clock comparison, independent signal
propagation, motion of the same localized excitation and its
source response are separate tests on the same history.
The result is a constraint on exact interpretation of a
selected order. It gives no exclusion of an approximate
field description of the full records.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
x=../runs/shuttle-L3-818010
y=../runs/shuttle-L3-919006
python -m "$p.order" "$x" "$y"
python -m "$p.test_transit_order" "$x" "$y"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_transit_order.py
~~~

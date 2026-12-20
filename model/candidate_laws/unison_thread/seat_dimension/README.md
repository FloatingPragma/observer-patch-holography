# Six closes rule out exact flat 3+1 contact cones on each sphere

**2b · Agreement on order.** On each of two ordinary L3 deliveries,
six closing records admit all 64 patterns of comparison with other
closing records. No common flat 3+1 chart can reproduce those
comparisons exactly. Changing clock rates or moving the observers
cannot fix the conflict. The question is whether the chart must
also reproduce every **absence** of a contact path.

[Sharp measurements and moving clocks](SIGNED.md) show the
boundary of the result. Smaller panels fit exactly in 3+1,
including every central tick. Seven selected sharp readings
per sphere with 64 sharp queries exclude the full exact
interpretation even when every tested event has a hand sign.

[Reader](read.py) · [Witnesses and counts](results.json) ·
[Independent sweep](test_read.py) · [Finite proof](../clock_past/Dimension.lean)

## What 0 and 1279 can compare

Read the same [first](../seat_wave/LAUNCH.md) and
[repeat](../seat_wave/STAY.md) settlements as the
[moving hand study](../seat_radar/README.md). Use 0's delivered
appointment lists. The full active reports agree with 1279's at
their respective seals 173 and 169, then 700 and 696 on the
second sphere. The complete runs have 125 and 652 active writes.
The observer reads the reports at seal. Each home counts
$\pi/(6\log 3)$ per active write on its local reference clock.
The proof uses only the order of its records.

As in the [contact test](../radial/RADAR.md), both incoming
histories can continue on either output of every appointment.
Include slots with no load transfer. Each home closes after
its third slot and before its next opening. Use only these
closing records as events. No slot, initialization, seal or
hand-sign selection supplies an event here. A contact path
describes an opportunity for influence. A detector might never
register a signal along it.

| Start | Anchor label | Homes, in bit order 0 through 5 | Query labels, omitting anchor label | Earlier patterns | Later patterns | Union |
|---|---:|---|---|---:|---:|---:|
| 1963001 | 39 | 1233, 1088, 613, 1142, 763, 468 | 1–65 except 39 | 49 | 45 | 64 |
| 1973001 | 40 | 972, 1067, 460, 312, 1052, 622 | 1–63 except 40 | 47 | 48 | 64 |

The choice of anchors is retrospective. We varied their common
label and replaced one home at a time to find more patterns.
Equal local labels impose no simultaneity in any proposed chart.
No same-label query enters. Each witness records a mask, local
query label and home, then frequencies among earlier and later
queries. Set bit $i$ if a path runs between anchor $i$ and the
query **in either direction**. For example, on 1973001 home 344
at close 32 reaches exactly anchors 0, 2, 3 and 4 among the six,
giving mask 29. No other query in the panel gives 29.

The reader starts at the six closes. Moving forward from label
$t$ to $t+1$ uses the slots of $t+1$. Moving backward to $t-1$
uses the slots of $t$ in reverse order. Merging the two input
bit sets at each contact gives exactly the reachable anchors by
induction. Paths cannot leave the label interval and return.
One calculation uses groups of disjoint appointments. The tests
recheck every query by taking mutually exposed slots one pair
at a time with independent flags. Each archive supplies its own
six anchors and 64 witnesses.

## Finite implication

Let $Q(t,x)=t^2-\|x\|^2$. Suppose a single chart sends each
anchor to $p_i$ and each query to $q$ with $Q(q-p_i)\ge0$
exactly on the set bits. This allows null contacts, arbitrary
coordinates and either time orientation. With three spatial
coordinates the six vectors $(1,p_i)$ in five dimensions have
a nonzero linear dependence with coefficients $w_i$. Then

$$
\sum_i w_i Q(q-p_i)=\sum_i w_i Q(p_i)
$$

is independent of $q$. The query containing exactly the
positive coefficients makes the sum strictly positive.
The complementary query makes it strictly negative. Both
signs of coefficient occur since $\sum_i w_i=0$. The two
queries exist for every possible dependence by the mask table.
This contradicts constancy. In Lean, the table supplies
`Thread.OrderDimension.Pattern` for the recorded paths and
`Thread.OrderDimension.obstruction` rules out
`Exact` for $d=3$. The proof needs no assumption on
query-to-query comparisons. The table is checked in Python.

## Resolution and scope

Of 81,920 and 79,360 query events respectively, the rarest
patterns occur twice and once. Any flat 3+1 chart disagrees on
at least that many query events on each sphere, since it must
omit some pattern. If every positive path remains causal, a
disagreement must add a causal comparison. There is no claim
that this lower bound suffices. Requiring a query's mask to
repeat on both adjacent local closes leaves just 37 and 27
patterns. Neither this stricter selection nor either direction
alone gives the six-anchor exclusion. That does not establish a
fit for those selections.

This answers the [earlier 63-pattern question](../clock_past/SIX.md)
for different records and a wider event selection, leaving the
earlier predictions on signed readings intact. The exclusion
also covers a conformal chart wherever the same exact cone
criterion holds across the entire comparison. Curved descriptions
without such a chart, detector delays, additional causal links
and coarse descriptions remain open. No physical extra spatial
dimension or gravitational response follows. A decisive next
comparison is to calibrate which absent paths an actual signal
detector can exclude at these closes.

## Reproduce

The [archive reader](../seat_radar/read.py) checks the digests of
the portable reports and original receipts. See the
[full replay](../seat_wave/REPLAY.md) for the actual settlements.

~~~sh
d=model/candidate_laws/unison_thread/seat_dimension
python -m model.candidate_laws.unison_thread.seat_dimension.read | cmp - "$d/results.json"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/../clock_past/Dimension.lean")
~~~

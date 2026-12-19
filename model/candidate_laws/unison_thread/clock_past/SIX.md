# A prediction about one missing comparison

**2b.** If six sources realize 63 of their 64 comparison patterns,
the [dimension theorem](Dimension.lean) forbids **the specific
remaining pattern** in any extension using three spatial coordinates
and one time in a common flat cone chart. This follows without a
fit, a length scale or a choice of orientation. If a 64th pattern
appears, the chart fails. A curved metric without such a chart or
an interpretation allowing extra causal pairs can escape the test.

[Mixed labels](MIXED_PLAN.md) · [First prediction](LAST_PLAN.md)
· [Second prediction](repeat/LAST_PLAN.md) · [Fresh settlement](fresh/README.md)

## Two earlier settlements

Number the six sources from zero in the order shown. Set bit $i$
if the test event precedes source $i$ or follows it. A close is
named by home at local active write. The two selections are
independent of sign polarity.

| Delivery | Six source readings in bit order | Missing | Would compare with |
|---|---|---:|---|
| [397 and 440](last.json) | 199 at 7, 950 at 12, 437 at 9, 737 at 13, 671 at 11, 592 at 16 | 25 | 199, 737, 671 |
| [0 and 1279](repeat/last.json) | 1263 at 8, 263 at 13, 1101 at 8, 1082 at 11, 959 at 12, 184 at 14 | 45 | 1263, 1101, 1082, 184 |

The [search](hill.py) scored one replacement source at a time,
considering every available hand close as its replacement. The
panel contained 6,363 and 6,339 hand readings respectively through
label 75. Take one reading for each observed pattern, choosing the
earliest label then lowest home index. That leaves six sources and
63 tests. Every projection onto five of the six sources contains
all 32 patterns. Hence the spatial lower bound is three on both
sets of 69 events.

| Comparison | First | Second |
|---|---:|---:|
| Active closes other than the six sources | 1,087,994 | 796,154 |
| Active appointments | 1,632,000 | 1,194,240 |
| Occurrences of the missing pattern in either class | 0 | 0 |
| Ordered pairs in the 69-event panel | 1,098 | 1,114 |
| All 2,346 pairs in one 3+1D chart | [Yes, start 14](last-chart.json) | [Unresolved](repeat/chart.json) |

The second numerical search failed in the scheduled 20 starts.
An exploratory 45 more starts with a longer iteration limit
also failed. A failed fit supplies no lower bound. The separate
[37-event fit on the second archive](repeat/README.md) remains
valid on those events.

## Could the order alone have forbidden those answers?

The [independent traversal](test_census.py) checks both histograms
from reciprocal slots in each direction. Once every close descends
from all selected events, later slots and closes do too. Thus a
long suffix supplies no new discrimination. The counts above are
a census, not millions of independent trials.

For each **other** event through 75, keep its exact directed
comparisons with the 63 tests. An extension of a finite order by
one point needs a downward closed past and an upward closed future,
disjoint, with every predecessor already preceding every successor.
Enumerate all placements relative to the six sources satisfying
this condition. Now ask how often changing a **single** binary
comparison to a source could create the missing pattern while
preserving the other 68 directed comparisons.

| Events with a transitive one-comparison alternative | First | Second |
|---|---:|---:|
| Other hand readings | 14 | 5 |
| Other closes without a reading | 159 | 93 |
| Appointments | 253 | 143 |

For example the hand reading at 520 on write 20 has pattern 9.
Adding the relation from 671 on write 11 would give 25. With the
other 68 relations fixed, this is a legal partial order on 70
events. It is forbidden by the chart hypothesis. The actual
record has no such contact path. The corresponding second example
at 220 on write 17 has pattern 37. Adding 1082 on write 11
would give 45.

The graph of **all** appointments already decides the answer.
This test withholds comparisons in an induced order. It makes no
claim that a single relation can be changed while retaining the
physical appointments. Selection used the panel of hand readings
and the unmarked contacts mediate paths between those readings.
No independent sample or statistical significance follows.
[Reusing just the addresses](addresses.json) on L3-1573003,
without requiring a sign at those sources, yields 15 closes and
25 appointments with pattern 45. Eight other patterns are absent
there. None of the six source addresses is a hand reading in
that run. No such positive control for 25 occurred on the four
runs examined.

## Search history and alternative orders

The first [mixed search](mixed.py) chose five candidate sources
at random and then checked every one-source extension using sets
of queries. The search for six on the first sphere found none in
two million five-source draws on [contacts](contacts6.json) or
[previous versions](versions6.json). The first 100 starts of
coordinate replacement found [63 patterns](hill-contacts.json)
and [62 patterns](hill-versions.json), respectively.
The first start of each had 62 patterns. Both of those initial
68-event relations fit in [three spatial coordinates for contacts](contacts-chart.json)
and [three for previous versions](versions-chart.json).
The projected order for the [version-only five-source example](versions5.json)
also has an exact 37-event chart, 230 directed and 436 incomparable
pairs. Prefix comparisons use the actual [journal references](../../unison/versions.py)
even when the transmission of a particular contact's contents
within a write is in doubt. These charts are separate fits.

At the original source label 20 the [restricted exhaustive search](control.py)
among 98 candidate hand readings with 3,736 other-label tests
found [no six](six.json). It extends a prefix only if every
current query class is nonempty and enough source choices remain.
The counts are visited prefixes. They do not count every possible
set of five. No search failure here establishes an upper bound on
the full history.

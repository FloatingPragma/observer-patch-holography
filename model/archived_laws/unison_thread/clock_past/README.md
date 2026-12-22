# How many spatial coordinates does observer 397 need?

**Three for one finite question.** Observer 397 can put all 850
of its active closes on the time axis of a 3+1D chart and include
145 other events, including eight recorded transfers. All 494,515
pairs agree with the selected order in both directions. Two spatial
coordinates are mathematically insufficient for just 37 of those
events. The result is about **which events could be linked through
the recorded appointments**. It leaves the metric scale away from
397, the prediction of sign values and the cause of gravity open.

[New settlement](fresh/README.md) · [Second archive](repeat/README.md)
· [One missing comparison](SIX.md) · [Gravity and motion](CURVATURE.md)
· [Clock measurements](CLOCK.md) · [Replay](REPLAY.md)

## 1 · What the observer had

Use the ordinary [L3-1643001 settlement](../one_write/LARGE.md)
under the unchanged [Thread law](../law.py). It began with random
loads at 1,280 homes. The native run and legal replay reached
consent after 850 active writes with 183 strict repairs.
Observers 397 and 440 sealed at their own journal versions 894
and 892. Their [common delivery](order_source.json) contains
1,632,000 appointments and 18,042 active hand signs. The two
receivers can make these comparisons **at seal**. The analysis
uses their matched active histories. It excludes the later delivery
and seal events from the geometric fit.

Each close follows three local slots. At an appointment join the
two endpoints and allow either past to continue on either line.
Do this even if the loads stay unchanged. Between successive
appointments follow the local journal. Use a directed path in
this graph as the definition of a contact opportunity. All
intermediate slots count, including those at homes outside the
fitted sample. The [reverse reader](certify.py) follows reciprocal
slot addresses without using the fitted order or a global sweep.

This is a relation both receivers can compute. It need not be the
complete graph of physical influence. A path need not transmit
the sign at its source. The [previous-version graph](SIX.md)
answers a different question about record imports. Neither graph
alone certifies reachability for all gauge and measurement operations.

## 2b · The minimum in a specified class

Ask for one chart in which each comparable pair satisfies
$Q(p,q)=(t_p-t_q)^2-|\mathbf x_p-\mathbf x_q|^2\ge0$, oriented
from earlier to later. Every unmatched pair must have $Q<0$.
This includes a common causally convex conformally flat domain.
It requires **reflection** of opportunities as well as preservation.
Allowing additional causal pairs, a missing transmission, arbitrary
delays or other geometry changes the question. In particular a
2+1D field on the screen need not identify its light cones with
this relation.

The [direction-free search](DIMENSION_PLAN.md) uses when a hand
was actually read. At label 20 choose the five readings at 1275,
707, 316, 674 and 696. Another 32 real readings distinguish every
subset of those five by comparability, allowing either direction.
The [selection](dimension.json) used 7,020 draws of five from 98
sources with seed 166020. Sign polarity appears in the figure but
does no work in the argument. Flipping all signs leaves the
selection unchanged.

![All 32 contact-order patterns among 37 signed events](patterns.svg)

**Why this forces a third spatial coordinate.** In $d$ spatial
coordinates attach the vector $(1,t,\mathbf x)$ to each source.
If these vectors were dependent there would be nonzero weights
$w_i$ summing to zero with $\sum_i w_i p_i=0$. Expanding the
squares makes $\sum_i w_i Q(p_i,q)$ independent of $q$.
Choose the two tests for nonnegative and negative weights.
Subtracting their sums gives a strictly positive term at every
nonzero weight, a contradiction. This also works if some
comparable pairs are null. The vectors are independent, so
five sources require $5\le d+2$.

[Lean](Dimension.lean) proves the implication for arbitrary
finite patterns given the chart hypothesis. The [data check](verified.json)
supplies the patterns. An [integer chart](dimension.json)
realizes all 666 pairs of the 37 readings, including the tests
among themselves. This supplies a matching upper bound on
the same events. A [second settlement](repeat/README.md)
replicates the test with different readings and observers.

## 2a · 2b · A clock and a return in the same chart

Use the [local reference increment](../../unison/versions.py)
$\pi/(6\log 3)$ as one time unit on 397's axis. Put its active
close $j$ at $(j,0,0,0)$. This uses neither a common time
origin nor equal physical rates at other homes. Identifying these
units with freely falling proper time is a separate hypothesis.

| Exact fit | Events | Pairs | Ordered | Unordered |
|---|---:|---:|---:|---:|
| [First hand readings](dimension.json) | 37 | 666 | 254 | 412 |
| [With central clock](main.json) | 887 | 392,941 | 391,967 | 974 |
| [With seven trip closes](trip.json) | 894 | 399,171 | 398,172 | 999 |
| [With all 98 source-label readings and central clock](wide.json) | 980 | 479,710 | 470,468 | 9,242 |
| [With wider set, trip closes and actual transfers](route.json) | 995 | 494,515 | 485,228 | 9,287 |

The [centre test](CENTRE_PLAN.md) bounds $t-r$ between the
last reaching central close and the next, and $t+r$ between the
first reachable central close and the preceding one. A missing
lower endpoint gives only an upper bound. Two fitted times
precede coordinate zero. These are extrapolations, with no
claim about 397's existence then. The [wider fit](extend.py)
starts the numerical search with projected screen bearings
and a random component. The positions are free in the fit.
The proof of necessity uses no such directions. An independent
[integer check](certify.py) tests all final inequalities.

The [route extension](route.py) keeps the 980-event fit fixed.
The resulting chart covers 150 hand readings including all 14 at
397. The vacancy follows the eight reciprocal words 12 and 28
through 394, 441, 443, 440, 392, 395 and 394 back to 397.
The first and last contacts fit at 397's origin at chart times
53.05111 and 54.73220. These decimals are fitted positions within
local intervals. The actual readings do not resolve those times.
This history identifies the same moving vacancy by the exchange
rule. The [free return test](CURVATURE.md) explains why that alone
cannot identify a freely moving massive particle.

## Prediction is harder than representation

Hide the 93 added source readings' comparisons to the 32 tests.
Use the [masked fit](holdout.json) with the other relations and
all central comparisons. Of 2,976 hidden comparisons, 695 follow
from order constraints and all match. Of the 2,281 others, the
chart gets **1,651 right**. Always answering incomparable gives
1,304. Only 418 of 977 actual links are recovered. This is a
retrospective diagnostic on a studied history. The full 980-event
fit uses those answers. [Mask checks](test_charts.py) verify the
held comparisons do not affect the masked objective or gradient.

| Actual option | Predicted incomparable | Source first | Test first |
|---|---:|---:|---:|
| Incomparable | 1,233 | 6 | 65 |
| Source first | 126 | 119 | 0 |
| Test first | 433 | 0 | 299 |

A different [six-source prediction](SIX.md) is forced across
every compatible chart and so avoids choosing a particular fit.
The [fresh trial](fresh/README.md) fixes its selection and test
before the random settlement.

## Which reading needs work?

* **Placement.** Prescribing a common round shell for all homes
  fails a [four-reading comparison](SHARP.md) for three orders.
  With 397 fixed as both endpoints the [first search](order.json)
  found positive chord gaps on general closes and none on signs
  alone. Allowing different endpoints produced the sign examples.
* **Clocks.** [Early signs](CLOCK.md) distinguish activity from
  a stopped free hand. [Extra turns](ALIAS.md) complicate proper
  calibration. A [common rate at 55](../switch55/README.md) still
  fails to time the actual traveller.
* **Gravity.** The [comparisons on the same 995 events](CURVATURE.md)
  allow expanding examples with opposite tidal accelerations at
  the same central expansion rate and density. The examples share
  the recorded order. They make different predictions for free
  bodies. No fixed-volume area or stress measurement selects one.

The useful constraint for law design is to require the same
interaction to predict a **separately readable travelling clock
or relative acceleration**. A geometric fit to an agreed order
can survive without this. Compare the role of order and volume
in [causal set theory](https://arxiv.org/abs/1903.11544).
A count of appointments has no calibrated proper volume here.

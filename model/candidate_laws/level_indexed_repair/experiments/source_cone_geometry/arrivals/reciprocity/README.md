# Can first signals set the observers’ clocks?

**Three observers can refute a reciprocal travel time just by comparing
which mark came first.** On a complete Level 3 sphere of level-indexed
repair v0.1, the three receivers agree on a cycle. Each received the
mark from its predecessor before the one from its successor. A change
of local clock preserves that order. Changing the starting payment
directions can remove the cycle.

## 2b · One settlement, three comparisons

A is 492, B is 1838 and C is 1026. Each register starts with its own
mark. Two more marks start at 2374 and 898. Keep the [opening](PLAN.md)
of seed 1477 with these five sources. Each entry gives the first
receipt credit and the number of the intake containing it. An intake
is a run of consecutive receipts closed by an issue in the same book.

| Receiver | From A | From B | From C |
|---|---:|---:|---:|
| A | — | 43 / 15 | 42 / 14 |
| B | 42 / 14 | — | 43 / 15 |
| C | 43 / 15 | 41 / 14 | — |

Suppose each receiver i can assign strictly increasing dates
\(f_i(T)\) to the observed arrivals. Give each source j an arbitrary
launch date \(t_j\). Allow any positive delays \(D_{ij}=D_{ji}\),
including handling. Then \(f_i(T_{ij})=t_j+D_{ij}\), with receiver
first. Hence

\[
 [f_A(T_{AB})-f_A(T_{AC})]+
 [f_B(T_{BC})-f_B(T_{BA})]+
 [f_C(T_{CA})-f_C(T_{CB})]=0 .
\]

Every bracket is positive. This excludes the model for any clock
preserving these orders, even if its rate varies. It also excludes
arrival at arbitrary points in disjoint, ordered intake windows.
If the marks only date later processing and the underlying arrival
windows overlap, the strict comparisons need independent verification.

In intake units with positive affine rates of mean one the sum is
exactly three. Six additive corrections of magnitude less than half
a unit cannot erase it. Half a unit suffices for the three-station
table at equal rates by replacing all six dates by 14.5.

Each direction spans 28 contacts on a shortest path. Matching actual
issues to receipts by directed ordinal on the unmarked books predicts
all six receipt credits. A shortest path need not be ready to carry a
mark. Reversing receiving priority preserves the intake cycle. With
starting directions from seed 31091 all six arrive at intake 14.
Starting every hand at door zero leaves one intake 15 and five 14s.
All three receivers have three payers at each of their first 15
intakes in all four trials. The traffic between them matters.

## 2a · Calibrating five reference stations

This separate test uses the [original five sources](../README.md)
as receivers. Allow a positive affine rate \(a_i\), clock origin
\(b_i\) and repeatable source epoch \(t_i\) at each station.
Reciprocity requires

\[
 a_i T_{ij}-a_j T_{ji}=\theta_j-\theta_i,\qquad
 \theta_i=t_i+b_i.
\]

The left sides must sum to zero around every triangle. Conversely,
given rates passing those tests on a complete graph, integrate the
differences from any one station to recover the offsets. Taking all
\(t_i=-M\) and \(b_i=\theta_i+M\) for sufficiently large M gives
positive symmetric delays. This construction establishes consistency
only. The separate epochs and origins remain unknown.

On all four original openings the triangle equations have rank five
for individual credits, excluding even nonzero rates. For intake
numbers the matrices are symmetric and the rank is four. Thus all
five rates must agree, up to scale, and all offsets agree.

Fix this common rate to one and offset to zero. At each additional
listener h, take \(x_j=T_{hj}\) from the original run and \(y_j=T_{jh}\)
from a run with a mark at h. Fit \(y_j=a_h x_j+\theta_h\) to just
the first four links. Predict the fifth original date as
\((y_5-\theta_h)/a_h\). The [plan](PLAN.md) withheld that date from
the fit. The original books were already public.

| Result on the first four | Listeners | Fifth exact | Fifth missed |
|---|---:|---:|---:|
| Rate 1, offset 0 | 2,399 | 2,261 | 138 |
| Rate 4/3, offset −3 | 2 | 0 | 2 |
| No positive fit | 143 | — | — |
| Undetermined | 1 | — | — |

Even among the 2,261 exact matches, 44,712 unordered listener pairs
disagree by one intake and 239 by two. The other 2,509,979 agree.
The matching subset alone exhibits all 32 patterns and full rank
210 in the [flat geometry tests](../PROOF.md). For each choice of a
fifth source the three distinct relative readings have minimum
separations of 2, 4, 2, 6 and 5 respectively. Thus fitting separate
station rates under the stated reciprocity and repeatability assumptions
still excludes the exact stationary direct flat 3+1 chart. The
single-settlement triangle above needs neither the rate fit nor
repeatability across runs.

## 1 · Acquisition and checks

The [510 settlements](manifest.json) move five native marks at a time
among 2,550 working registers, retaining the control contacts, grants,
collectors, reader placement and starting hands. Both lanes participate.
The analysis assumes that changing which marks are present preserves the
relevant dates and delays after aligning preparations. Acquisition
checks every operation and door against the unmarked part of the
control journal. A payload or a seal can change. Each row of the
decompressed [table](credits.xz) contains one byte per receiver in
ascending register order. Sources follow that same order, with zero
on the diagonal. The manifest identifies the control, each settlement
and the SHA-256 of the decompressed bytes.

The [independent check](compare.py) strips every payload from the
original prefixes. It queues issues until the matching receipts and
tracks all possible source bits in parallel, checking 6,499,950 first
remote credits. The three stations were chosen after inspecting the
table. The [four extra runs](triangle.json) put their marks together
in each settlement and repeat each settlement in reverse traversal.
They test a specific counterexample. These correlated comparisons
give no population frequency.

Run here with assertions enabled. The first command uses only Python.
The other two require NumPy, Linux and a C11 compiler.

~~~sh
python3 -IBS compare.py
python3 -IB triangle.py
python3 -IB acquire.py
~~~

## What could fix the physical scale?

There is an exact ambiguity even with the [supplied three-sector
dial](../../../../../../../paper/executable_observer_construction.tex).
For any positive c take a different reference
\(\sigma_c=\sigma^c/\operatorname{tr}(\sigma^c)\) and increment
\(\Delta u_c=\Delta u/c\). Then
\(\sigma_c^{\mathrm{i}j\Delta u_c}\) equals \(\sigma^{\mathrm{i}j\Delta u}\) up to
a scalar phase at every integer credit j. Every conjugation and probe
sector agrees, as do the laps counted from credits. The payment rule
does not consult this dial. For example, weights proportional to
1, 3, 9 and to 1, 9, 81 give identical turns with increments differing
by a factor of two. This compares possible calibrations of the same
books. The specification fixes one by design.

A measurement of the reference weight ratios independent of the turns
could separate these examples. An independent duration standard on
matched events would still be needed to convert that modular increment
to physical time. The order cycle survives either reference. It tests
the travel assumption separately. The physical clock, gravity and the
final law remain open.

[Four timed replies](replies/README.md) test a different question.
Can two receivers recover the same wait at one sender? A single payment
can carry two replies together on one route. Redistributing the same
opening budget keeps them apart and allows a two-way range test.

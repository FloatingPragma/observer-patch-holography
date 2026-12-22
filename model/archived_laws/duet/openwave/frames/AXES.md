# Which way does the sign turn?

**The same detector can distinguish turning a sign at its home,
moving it to a neighbour and returning it around a pentagon.** On
each edge, a stay followed by a move cancels the rotation of the
travelling polarization. Replacing just one stay by a ready tick
with a waiting partner leaves a visible rotation after the return.

[Native comparisons](survey.py) · [Tables](survey.json) ·
[Free journeys](FREE.md) · [Test of a geometric reading](CHART.md)

## 2a · Local records

Use the [Duet rule](../../SPEC.md) on L0. Test the two signs separately.
Put a double or vacancy at the starting home and its opposite at 13.
Use singles elsewhere, blank edges, reserve 8.5 and the upper ray
$e_4$ everywhere. The pentagon is 0→1→2→3→4→0.

* **Preparation column.** At the start choose any one of the three
  neighbours in increasing order. Ask twice on that contact with the
  fair setting that keeps the sign at home. Call this a hold.
* **Test.** Do nothing, hold once on a specified contact, move to
  the next home, or go all the way round. For a move select the other
  fair setting. A double moves from a lower label to a higher one
  on setting 0. Reverse the setting on reversing either the direction
  or the sign.
* **Analysis row.** At the destination choose any one of its three
  neighbours in increasing order and hold three times there.
* **Read.** Bring the opposite sign from 13 to the listed partner.
  Cancel across the final contact, with the setting that would move
  the tested sign into a single there. The partner records phase
  tag 4 or its complement. The cancellation exchanges the two
  hands, so this tag reads the sign under test.

| Destination | Partners for holds | Opposite sign's approach to the reader |
|---|---|---|
| 0 | 1, 4, 6 | 13→12→11→16→6 |
| 1 | 0, 2, 5 | 13→14→19→5 |
| 2 | 1, 3, 9 | 13→18→9 |
| 3 | 2, 4, 8 | 13→18→8 |
| 4 | 0, 3, 7 | 13→12→17→7 |

Keep both ready throughout, except in the stated control. Require
work 3 and phase 4 at each new single before the cancellation.
At cancellation sum both work outputs and the unused phase.
The sign's current holder counts every ready reply through departure.
The new holder starts with its next question. The terminal contact
is shared by the last holder and the reader. Everyone can match
their own ordered encounters. A path does not specify elapsed time
between disjoint reports.

These are 540 calculated conditional probabilities on selected
branches, 30 tables of nine per sign including a separate
[single-step check](CHART.md#the-second-direction). The receipt gives the bills,
first table entry's local counts and finishing face releases for
each table. One exact ordering of offers per entry has probability
between $10^{-48}$ and $10^{-18}$ through the last ready answers.
These positive weights only lower-bound the probability of matching
the local lists, since disjoint questions can interleave.
No estimate by sampling those rare branches is used.

## 1 · Why the tables can be compared

In the upper two levels, readiness and the link multiply a hand by
scalars. Both work effects on a given pair of upper inputs multiply
each branch by a scalar as well. The joint minus on cancellation then
acts on the entire product. The terminal hands remain a product,
so evaluating the marginal of tag 4 on one branch of the other
answers gives the work-summed probability. The other hand is never
used to orient the tested one. Probabilities of reaching a prescribed
prefix can differ across words.

Use real three-component polarization coordinates within this
two-level sector. They describe detector statistics. No spatial
axes are inputs to this inference. Each table gives a matrix
$C_{rc}=2P(4\mid r,c)-1$. For home $i$ write the baseline as
$C_i=B_i A_i$, with three prepared columns and three analysis rows.
Neither factor is separately needed. The smallest singular value
of a baseline exceeds .205, and the largest condition number is 7.52
to two decimals. The following matrices act in readout coordinates.

$$
H_{ij}=C_{\rm hold\ at\ i\ with\ j}\,C_i^{-1},\qquad
T_{ij}=C_{\rm move\ from\ i\ to\ j}\,C_i^{-1}.
$$

The hold acts at $i$ and the transfer maps $i$'s coordinates to
$j$'s. The same preparation and analysis at the relevant ends
factor out because the sector filters are scalar. For a hold let

$$
\cos\alpha=(\operatorname{tr}H-1)/2,\qquad
L=(H-H^{-1})/(2\sin\alpha),\qquad 0<\alpha<\pi .
$$

In an orthonormal polarization frame $L$ is cross product with a unit
axis. In the measured coordinates it is similar to that operator.
The cosine of two oriented axes is $-\operatorname{tr}(L_aL_b)/2$.
Compare a transported axis by replacing $L_a$ with
$T_{ij}L_aT_{ij}^{-1}$. Each comparison is independent of arbitrary
invertible readout coordinates at either end.

| Test on each sign | Inferred value |
|---|---:|
| All 15 holds, cosine of turn | $\sqrt3/2$ |
| Three pairs per home, cosine between axes | $-1/\sqrt5$ |
| Five comparisons with the corresponding axis after a move | $+1$ |

The equalities are also consequences of the native upper turns.
The three port projectors have the [conjugate icosahedral directions](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L290).
At the moving end the two settings use inverse turns on the same
axis. The side of the contact and the setting both reverse on a
return, so a move by the same sign turns the same way on retracing.
These statements use the common port dictionary. The detector
reconstruction verifies the three quantities to $10^{-10}$ without
entering the numerical port matrices.

## A withheld return and a sensitivity control

Insert one hold on each edge just before moving on it. Multiply
$T_{ij}H_{ij}$ in travel order to forecast the full return. At 0
compare with the separate loop table times $C_0^{-1}$. Both give
the identity. On a third route omit all five holds. On a fourth
replace only the first inserted hold by the **same** setting with
0 ready and 1 waiting. That keeps the holder's ticks and every
payment, but costs 1 a local tick.

| Loop | Vacancy trace | Double trace |
|---|---:|---:|
| Five moves alone | 2.630289 | 2.394902 |
| Hold before each move | 3 | 3 |
| First partner waits | 2.732051 | 2.732051 |

For the double, choosing 4 for both preparation and analysis
changes the reading at 6 from .533305 to .303805 on the wait control.
For the vacancy, preparation 4 and analysis 1 change it from
.601524 to .816054. These are the largest differences in the two
tables, selected after reading them. The trace uses all nine entries.

This is a polarization test. A scalar minus sign leaves all these
probabilities unchanged. The [relative phase experiment](../ROTATION.md)
uses a separate reference to address that question.

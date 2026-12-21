# Locating a released sign through third-party payments

**A detector can distinguish all 40 signed positions and a blank
using reserve receipts alone.** It can then reconstruct every
stabilized edge reading with the same sign. The test interrupts
free evolution for a controlled measurement. It preserves the
position at interruption and can erase earlier circulation.

[Calculation](locator.py) · [Binary tests](locator_code.py)
· [Receipts](locator.json) · [Free releases](row_04/MOBILE.md).
From the repository root run
`python -B -m model.candidate_laws.duet.openwave.locator`.

## 2a · What the receivers find

Take the [two archived releases](row_04/mobile.json) D and T
with one double at 0 and reserve 19 everywhere. Use the prefix
through home 0's 256th ready answer in each recorded order.
A lab controller suspends further ordinary offers at that cut.
Another ordering of distant events could give a different cut.
The choice of stop is supplied. No distant clock is set to 256.

The follow-up observers know the graph, the available questions
and the price unit. They receive a schedule and can count half-unit
payments from neighbours. The position decoder receives only these
counts from completed offers. Withhold all earlier transfers,
trigger outcomes, load values, seam labels and hand answers.
The observer holding the sign is inferred before its use as a
probe of the thirty contacts.

| Free prefix or control | Decoded sign | Face payout in halves | Nonzero readings after stabilization |
| --- | --- | ---: | --- |
| D | Double at 1 | 12 | −1 at 0–1 |
| T | Double at 0 | 16 | None |
| All singles | None | 0 | None |
| Vacancy around a pentagon, either direction | Vacancy at 0 | 10 | None |

**Cross-check from the withheld prefix.** Starting with the double
at 0, count load contacts with a new single's work and phase
answers. The other endpoint receives the double. D has 24 such
transfers and ends at 1. T has 19 and ends at 0. Independently
add the signed passages from those transfers and, at every fully
ready face, take the least cost among leaving the trail unchanged
and adding or subtracting that pentagon. The costs at interruption
are 7 and 8. Final face sweeps reduce them to 1 and 0 respectively
and give the same thirty readings in each case as the payment scan.

These are calculated follow-ups on the archived prefixes. For each
earlier question, apply the recorded action if all participants
answered ready. The archive hash is checked against the release
receipt. After interruption, ask the specified question again on
a wait, keeping each answer and its local ready tick. Every
completed offer, including an empty payment, is counted once.
The program evaluates the outcomes at these completions through
[the same classical action](../candidate.py#L153) used by the full
instrument. Every participating group has a strictly positive
probability to complete at fixed budget, uniformly over the
hands. Every finite list therefore completes almost surely.
Readiness can be very low at the bank. There is no practical
deadline or claim about spontaneous execution of the schedule.

## 1 · Why each stabilized reading is at most one

Allow any finite free history starting with blank edges and a
single double or vacancy on the L0 graph. A free move transfers the
one sign to a single. There is no second sign to cancel against.
Once ordinary offers stop, ask all twelve pentagons in index order,
paying their first participant, and repeat up to a sweep without
payment. A positive payout lowers an integer edge cost initially
at most 320. The sweep leaves the sign exactly where it was.

Write $D$ for the signed vertex incidence and $C$ for Duet's
oriented face columns. In the opening convention a positive edge
reading means gain at the lower numbered end. By the
[continuity identity](CUT.md) the vector $De$ is zero or the
difference of two unit vectors. At stability each component of
$C^\top e$ is at most two in absolute value. The executable checks
integer matrices $A,B$ satisfying

$$
 AD + BC^\top=60I,\qquad
 \max_\ell(\max_i A_{\ell i}-\min_i A_{\ell i})=38,\qquad
 \max_\ell\sum_f|B_{\ell f}|=36 .
$$

Rounded pseudoinverses propose the matrices. All three identities
are checked in integer arithmetic. Consequently

$$60|e_\ell|\le 38+2\cdot36=110<120.$$

Integrality gives $e_\ell\in\{-1,0,1\}$. This bound applies after
face stabilization. A later movement can write a larger value.
The total cost of the thirty edges is at most 30, leaving at
least 290 reserve units above the floor. The proof also covers
an all-single blank opening. A fixed matching of many opposite
signs has a different divergence bound.

## 2a · One movement bit from a third home

Use [reserve transfers](../SPEC.md) on a tree rooted at 0.
Beginning at the leaves, pay each parent's receiver until one
completed offer is empty. Now pay out three halves along the tree
to each non-root home. These homes have $Q=4.5$ and 0 holds the
remaining surplus. The transfers need no knowledge of the earlier
reserve distribution. Save each successful payment for reversal.

For a directed test $i\to j$, ask the load question whose higher
share goes to $j$. The sign can move only if there is a double
at $i$ or a vacancy at $j$. In either case movement is affordable.
With signed gain $f=\pm1$ at the lower numbered end, the cost
across both participants is

$$
 W=(e+f)^2-e^2=1+2fe\in\{-1,1,3\}.
$$

The carried prices exchange ends and each pays $W$ **halves**.
Otherwise the loads and prices are unchanged.

* When 0 is absent, ask for four payments from $i$ to a neighbour
  outside the test pair. This third observer receives three halves
  on a hold or quiet result, and four, two or zero on a move.
* When 0 participates, use it as donor regardless of direction.
  Ask for five payments. All five arrive without motion. On motion
  the price received at 0 came from the non-root peer. At most
  four arrive.

Repay precisely the halves received, then reverse the load
setting if the count indicated motion. This restores both prices,
the edge and the position. The hold alternative is affordable on
the return, and the inverse movement restores legal prices. Hands
and clocks continue to change. Group each list by matching actual
contacts at the donor and receiver. No equality of their clocks
is assumed.

### How many tests?

Take the forty signed locations as vertices. A directed question
$i\to j$ is an edge between the hypotheses $(i,+)$ and $(j,-)$.
Each hypothesis has the binary word of the tests incident on it.
A blank has all zeros. The [code](locator_code.py) checks adjacency
and uniqueness for the entire table.

* **27 fixed tests with a blank.** Every vertex needs a nonempty
  word. No component can have just two vertices, since they would
  give identical words. At most thirteen components fit, so at
  least $40-13=27$ edges are needed. Thirteen two-edge stars cover
  39 vertices. Add one edge from the remaining positive 0.
* **26 fixed tests with one sign promised.** One isolated vertex
  may now use the zero word. Covering the other 39 needs 26 edges
  and the same stars attain it.
* **20 adaptive tests with one sign promised.** Pair the homes by
  a perfect matching. Both directions of each pair partition the
  forty hypotheses into twenty groups of two. Test up to nineteen
  groups, then resolve the remaining pair by changing the neighbour.
  Eighteen negative answers leave at least four hypotheses. A
  nineteenth bit alone cannot distinguish them.

These minima count binary movement tests that restore the ledger.
They do not count individual reserve questions, or bound richer
instruments. The follow-ups use the 27 fixed tests. The calibration
checks all forty starting locations and signs on blank edges with
the post-distribution prices supplied directly.

## 2b · Predicting the cut readings

Undo the redistribution. Repeat it with the bank now at the
decoded holder. For each target contact, walk the sign along a
shortest path to the nearer endpoint $i$, then across to $j$.
The shortest approach cannot contain $j$. At most six movements
are required, including the tested crossing. Every new endpoint
starts at 4.5 and the travelling sign has enough to pay 1.5 per
step. The price coming back to $i$ on the final crossing is
$4.5-W/2$.

Request four half payments from $i$ to a third neighbour. Its count
$N$ gives $W=3-N$, hence the original reading

$$e=(2-N)/(2f).$$

The known movement direction and decoded sign determine $f$.
Restore the payments and retrace every move before testing the
next edge. The final reversal of the tree payments restores the
entire stabilized inventory. A separate audit checks every load,
edge and price. The probe uses the chosen sign and its location,
so this is a conditional test of the field response.

The two follow-ups agree on all sixty reconstructed edge values
with the withheld readings. Let $s$ be the sign and $h$ its
decoded holder. On **every** region $R$ with opening home 0 the
prediction for the sum of signed inward crossings is

$$\sum_{i\in R}(De)_i=s(1_{h\in R}-1_{0\in R}).$$

Summing the recovered contacts gives this answer. Restoring the
opening contribution $s1_{0\in R}$ gives a whole sign or zero
on every region, including each member of any disjoint pair.
Thus this calibrated reading cannot break into two simultaneous
halves on the stated domain. A zero crossing sum can describe a
return, a stationary sign or an empty opening. The separate
movement tests distinguish presence from absence.

**Erasure control.** Move an initial vacancy around 0–1–2–3–4–0
or in reverse. The first pentagon releases five units in either
case. The post-release payment tests agree even though the two
earlier circulations were opposite. The recovery procedure loses
that distinction. An observer with the earlier signed records
can retain it.

**OW-01, OW-04 and OW-20.** This discharges a position and
unsplit regional response for the one-sign experiment, including
arbitrary free delays before the intervention. It uses the
specified load rule, [price grid](CHARGE_UNIT.md) and opening
reference. The [two-gate control](SPLIT.md) distinguishes a pair
of fixed half responses from a mixture of whole passages. The
identification of this response with electric charge, a physical
range law and a calibrated field strength remain open.

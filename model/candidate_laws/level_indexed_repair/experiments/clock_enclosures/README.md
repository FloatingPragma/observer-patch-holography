# How closely can two observers compare their clocks?

On complete Level 4, observer 0 counts **512 intervals**.
Inside them observer 531 counts **507**. Inside those, 0 counts
**502**. The two observers obtain these three counts from reports
they receive through ordinary payments.

Suppose 0 keeps a steady proper period and the two enclosing
paths maximize elapsed time between their endpoints. Then 531's
**average** period over the indicated span is within one percent
of 0's, even if its own periods vary. The [exact test](DURATION.md)
also tells when the two clocks cannot both keep steady periods
on maximizing paths. All four primary runs fail that test over
their whole books.

This is Level-Indexed Repair 0.1. The final law remains open.
The measured enclosures leave the physical calibration of the
reference and the motion of the readers open.

[How much of a book does a clock need?](memory/README.md) tests
whether a fixed local rule for receipt intervals survives new
preparations on bounded Level 202.

## 2a · What the observers report

A is register 0. B is a separate reader three or five working
contacts away. At each end choose a payer outside the shortest
paths between A and B. Use the first issue after each group of
receipts containing that payer as a tick mark. Start at index
zero. A mark gives the last local receipt count in that group
and the greatest count learned from the other reader. The
readers share traffic. They use different payers.

Write Aᵢ < Bⱼ when there is a path of local entries and matched
payments from Aᵢ to Bⱼ. B can read this comparison. Its foreign
count at Bⱼ must reach the credit at Aᵢ. Indeed, every payment
carries the greatest counts learned so far. Conversely A cannot
send news of that credit until the first issue after the group,
which is precisely Aᵢ. The same test applies in reverse.
[Service rule](../../SPEC.md)

For example, B = 531 is home 265, lane 1. Its local credits
at B₃ and B₅₁₀ are 12 and 1533, with foreign counts 3 and 1524.
A's credits at A₀, A₅, A₅₀₇ and A₅₁₂ are 3, 18, 1524 and 1539.
A₅ and A₅₁₂ carry reports of 12 and 1533. Thus

    A₀ < B₃ < A₅ < A₅₀₇ < B₅₁₀ < A₅₁₂.

The [ticket check](../../test_clock_enclosures.py) rematches
individual issues to receipts by sender, recipient and ordinal,
without the reported counts. Paths within the retained routes
give every forecast comparison on the primary windows. Later
reports can travel outside those routes.

## 1 · Why the forecast can work

Use the [prepared panel](PLAN.md) and write d for the odd number
of contacts. With f = (d+1)/2 the forecast is

* At Bⱼ the latest known A index is max(−1, j−f).
* At Aᵢ the latest known B index is max(−1, i−f+1).

Here −1 means there is no such mark. These are indices in
separate books. The number of contacts describes the preparation.

To see a sufficient condition, suppose each station on one
shortest path pays all three doors at every relevant visit, and
both clock payers supply every intake. From the opening, lane
zero issues first. B receives before its first issue, A after
its first issues. In the service order counted from zero, Aᵢ
therefore issues at 2i+2 and Bⱼ at 2j+1. A report goes one
contact per service along the path and needs one further service
at the receiving end to reach its next issue. It can reach no
earlier issue since every path needs at least d transfers.
Solving 2i+2+d ≤ 2j+1 and its reverse gives the two forecasts.
This calculation proves a statement about local marks. No
service index enters either detector as elapsed time.

## 2b · From marks to duration

Take indices 0 through N with the forecast verified in both
directions. Suppose a payment extends a causal path and local
handling takes positive proper time. Write T for the reader's
own elapsed time on a span. Let G bound the ratio of the
greatest possible elapsed time between the same events to T
on the two enclosing spans. The marks give

    A₀ < B_f < A_d < A_(N−d) < B_(N−f+1) < A_N.

Follow the reports, then the inner reader, then the return
reports. This path lasts longer than the inner reader's span.
Consequently

    T_A(d,N−d) / G < T_B(f,N−f+1) < G T_A(0,N).

This requires no steady clock. If A has period P, then B's mean
period on the indicated N−d intervals divided by P is between
(N−2d)/(G(N−d)) and GN/(N−d). At G = 1, N = 512 and d = 5
these limits are 502/507 and 512/507. No assumption of equal
one-way transit times enters.

When **both** periods are steady and all marked spans maximize
elapsed time, the sharp open interval for B's period divided by
A's is ((N−d)/N, N/(N−d)). Each clock fits N−d of the other's
ticks inside its N. For any shorter enclosing span of m ticks,
the forecast allows at most m−d inner ticks if an interval fits.
The [two-clock theorem](DURATION.md) proves sufficiency as well.

## Where the forecast fails

The table gives the number of consecutive matching pairs of
reports from the start. Each pair requires both directions.
The next pair fails. The alternative counts every nonempty
intake at its next issue. It uses the same books.

| Level | B at d=3, d=5 | Stock four | Stock three | All intakes, stock four |
| --- | --- | --- | --- | --- |
| 2 | 37, 51 | 149, 149 | 73, 73 | 264, 264 |
| 3 | 133, 147 | 82, 82 | 1, 47 | 201, 199 |
| 4 | 517, 531 | 779, 750 | 1, 357 | 872, 815 |
| 5 | 2053, 2067 | 574, 576 | 1, 260 | 622, 632 |
| Bounded 202 | 25, 65 | 342, 342 | 148, 148 | 411, 367 |

The four primary settings give 4,104 of 4,104 predicted reports
through index 512. Levels 2 and 3 and the bounded patch miss
the same target. In particular on the patch with d = 3, taking
N = 341 after inspection gives a conditional mean ratio between
335/338 and 341/338 at G = 1. That shorter interval was selected
from the readings.

In every setting a selected payer misses a group before or at
the first discrepancy. Changing to all nonempty intakes restores
both comparisons there. Later even that choice fails. A change
in report spacing can therefore reflect the choice of payer.

## A local test that needs no geometry

Use the same detector on **each** incoming door of one
observer. For each pair of payers keep the issues that mark
both. Between consecutive shared issues count how many ticks
each payer supplied. This is a follow-up check.

For instance, on the bounded Level 202 patch at stock four,
observer 0 sees these readings. The endpoints are identified
by 0's own receipt count at the issue.

| From | To | Ticks from 3 | Ticks from 5 |
| --- | --- | --- | --- |
| 771 | 776 | 2 | 1 |
| 1049 | 1053 | 1 | 2 |

On the first span, one tick from 5 lasts as long as two from
3. The second span gives the reverse. Write L and S for the
longest and shortest ticks of each payer in any assignment
of positive elapsed times to the consecutive issues. Then

    L₅ ≥ 2 S₃,     L₃ ≥ 2 S₅,     (L₃/S₃)(L₅/S₅) ≥ 4.

Thus at least one stream varies in period by a factor of two
or more. The argument uses additivity on a single path. No
choice of motion, curvature or distant synchronization changes
the two counts. It tests the arrival marks. A steady sender
with missed payments or variable delays remains possible.

Repeat at 0 and both B registrations for each of the five
levels and two stocks. Count 0 once, since its intake book is
identical for both registrations. **86 of 90** payer pairs
give both comparisons. The four misses are at Level 5, reader
2067, pairing 12 with 2070 or 2076 at either stock. At 0 all
three pairs give both comparisons in each opening. At most
one of its three periods can vary by less than a factor of
two. These pairs share data. The count describes this panel.

## What survives over the complete books

For the whole primary books, the [test](DURATION.md) gives these
two maxima of enclosed ticks per enclosing tick. The product
exceeds one in every row, excluding two steady clocks on paths
that maximize all marked spans.

| Level | d | A inside B | B inside A |
| --- | --- | --- | --- |
| 4 | 3 | 153/151 | 776/779 |
| 4 | 5 | 74/69 | 746/751 |
| 5 | 3 | 1 | 57/55 |
| 5 | 5 | 579/583 | 146/143 |

A separate check keeps the ordinary adjacent reporters and
counts every nonempty intake. On complete Level 4 the first
941 marks at each end admit steady periods on maximizing
paths. Including the 942nd mark at both ends excludes them. In
the full record B₁₀₅₉ to B₁₀₆₁ encloses A₁₀₈₀ to A₁₀₈₄. Conversely A₁₂₂₁ to A₁₂₂₂ encloses
B₁₂₀₆ to B₁₂₀₈. The maxima are both two. With positive
handling the product of the span bound G and the within-reader
period variation H must exceed two.

Count single ticks enclosing at least two ticks of the other
reader. At Level 4 both readers have ten. The [motion bounds](DURATION.md#repeated-enclosures)
give a test of a proposed Minkowski description. With steady
periods, the reader with the shorter period must exceed √3/2
of light speed in each of its ten enclosing ticks, in every
inertial frame. Its accumulated rapidity change must exceed
\(20\operatorname{arcosh}2\). Equal periods require this of
both readers. [Curvature](DURATION.md#how-curvature-can-change-the-conclusion)
can change the conclusion.
This is a cost of that interpretation. The records alone
give neither speed nor a preference for flat geometry.
Even [straight motion within each tick](DURATION.md#why-a-single-tick-does-not-suffice)
can hide arbitrary period ratios in the early separated marks.

| Complete level | B ticks enclosing at least two A ticks | A ticks enclosing at least two B ticks |
| --- | --- | --- |
| 0 | 1 | 1 |
| 1 | 0 | 0 |
| 2 | 19 | 8 |
| 3 | 12 | 23 |
| 4 | 10 | 10 |
| 5 | 18 | 11 |

There is a direct explanation for the irregular spacing in
the service rule. Going from a marked issue to one at the
other reader needs at least one change of lane. The two
enclosed ticks take at least four more changes and the return
takes at least one. Thus the enclosing reader has at least
three chances to receive a group after its start. At stock
four each nonempty group is followed by an issue, since a
station keeps its last unit. At least two of these intakes
must be empty. This follows from the reported comparisons
and service rule. It gives no duration for an empty visit.

As a substrate check, [step through the original openings](acquire.py)
one half-service at a time after selecting those ticks from
the books. All 113 enclosing ticks have at least two empty
intakes. On Level 4 the ten at 0 skip two to three intakes
each. The ten at 7 skip two to 313 each. The replay matches
the original fingerprints. Only the audit uses service
indices. The observers infer the lower bound without them.

## Can an independent dial supply the missing clock?

[Four readers on a separate preparation](phase/README.md) show how
correlations in the opening can imitate a phase change. The
[test at thirds of a step](phase/THIRDS.md) gives a way to distinguish
the proposed dial from that alternative, with explicit tolerances.
Its timing would need independent calibration.

## Replay

Use Python 3.11 or later with assertions enabled.
Run `python -IBS read.py` here for the reported counts, including
wrong forecasts and how many dates were available. Run
`python -IB acquire.py` with NumPy and a C11 compiler to settle
all openings twice and compare the decompressed bytes with
[adjacent](plain.json.gz) and [separated](separated.json.gz)
records. The [reader](read.py) checks their SHA-256 digests.
The bounded patch uses the 3,226 names and absorbing boundary
in the [opening](../../opening.py). The archive gives full
home names and lanes. Each setting is a separate settlement.

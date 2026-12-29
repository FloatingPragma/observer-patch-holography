# Can one flat chart explain all five first arrivals?

**No stationary, direct, common-rate flat 3+1 chart gives these exact
dates.** On the [published Level 3 opening](../README.md), five source
marks occur in all 32 combinations. A flat chart can reproduce that
incidence table. Requiring it to reproduce the times when the marks first
arrive changes the answer. Here is one example in local return units.

| Receiver | 1078 | 104 | 1716 | 2374 | 898 |
|---|---:|---:|---:|---:|---:|
| 146 | 0 | −8 | 1 | 5 | −6 |
| 688 | 0 | −8 | 2 | 5 | −6 |
| 1015 | 0 | −8 | 3 | 5 | −6 |

Each row sets its own first reception of 1078 to zero. Four relative
dates agree. The fifth takes three values. A similar triple exists for
every choice of four references. The [two proofs](PROOF.md) also give
a construction that fits any four of the five sources.

These are pooled readings from level-indexed repair v0.1. The conclusion
tests a point-source interpretation of the native marks. They can travel
by indirect routes through traffic. The result establishes neither
curvature nor a fourth physical spatial direction. Free motion, clock
calibration, the physical signal and the final law remain open.

The [reverse signals](reciprocity/README.md) test whether the
stations can set their rates by exchanging marks. Three observers
can exclude reciprocal first arrivals from the order alone.

## 1 · What was recorded

Settle a complete Level 3 sphere with stock four. The five native bits
are present from the opening at their source stations. Each payment
carries the sender's retained union. Keep up to the first 270 local
entries at every working register and identify the first receipt of
each bit at each non-source register. Every one of the 2,545 such
registers receives all five in the retained prefix. The observer group
compares books after settlement. No simulator dates enter.

The first row below uses the original seed and placement. The remaining
rows change receiving priority, starting directions or source placement
after the [plan](PLAN.md) was set. The [acquisition](acquire.py) repeats
the full settlements with reversed traversal of independent work and
separately with the fifth mark muted.

## 2a · What the two clocks measure

The first clock dates each arrival at the credit of its individual
receipt. The second dates it at completion of an intake, a block of
consecutive receipts followed by an issue. Use only full intakes
of three payments. The [reader](read.py) checks matching ordinals
and payloads at both ends of each timing contact.

On the [same service](../../../RULE.md), a full intake makes the next
three payments possible immediately. The first door after it is visible
in the payer's own book. Look for an issue from u to v and a reply
from v's resulting full intake to u's next full intake. Use the same
first door at both ends of u's interval. Classify a return by the
undirected contact and the two first doors.

Assume a repeatable positive **total** duration on each such class
within one settlement, including the same duration for a return from
the opposite end with those settings. This follows, for example, if
the two directed delays on that contact are repeatable functions of
the end settings. Their sum is then independent of which comes first.
All three payers are present at each end. The marks can still change.
No equality between different contacts is supplied. When two routes span the very same pair of
intakes in u's book their durations agree. Take the largest connected
set of these equalities as one unit. Include a station if its five
dates are at full intakes and every intervening gap has such a return.
This is a new calibration on each sphere. The separate
[Level 0 delay experiment](../../collective_current/flight_clocks/contact_clocks/widths/README.md)
explains why endpoint traffic matters.

| Seed | Placement | Priority | Linked return types | Receivers with full comparison | Subsets seen | Rank on credits | Rank on returns |
|---|---:|---|---:|---:|---:|---:|---:|
| 1477 | 1 | ordinary | 5,181 | 2,336 | 32 | 210 | 210 |
| 1477 | 1 | reversed | 5,181 | 2,336 | 32 | 210 | 210 |
| 31091 | 1 | ordinary | 5,138 | 2,328 | 32 | 210 | 210 |
| 31091 | 2 | ordinary | 5,138 | 2,339 | 30 | 210 | 210 |

On the original run the result survives independent errors up to
**1/78 of a return** in every date, or **1/24 of a credit** for
the individual receipt clock. Each is a sufficient exclusion bound
in its own units. [Proof with finite errors](PROOF.md#how-much-timing-error-does-the-exclusion-allow)

The subset column counts cuts after whole intakes on the selected
clocks, including the empty opening. The individual credit counts give
the same number of subsets on all receivers in each case.
Rank 210 excludes exact direct propagation on stationary receivers in
flat 3+1 with one rate. Each receiver may have its own origin. Emission
dates are free. The first three runs also admit the shorter proof from
32 subsets. With only 30, the rank test still decides the question.

## 2b · What predicts the fifth mark?

The [route check](route.py) is a follow-up on these records. It uses
the contact lists and the booked order, with **every mark removed**.
The fifth-source control confirms that turning off that bit leaves all
the other bits, payment entries and destinations unchanged. Match each
door's issues to the payee's receipts by ordinal. At the source start
before entry one. On hearing earlier news of a source, offer it on the
first subsequent issue through each door. Iterate until no first receipt
moves earlier. Every update has an actual chain of paid contacts behind
it. Conversely induction on a chain shows that no earlier delivery was
missed. A later issue through the same door cannot arrive first.

The first and fifth predicted receipt credits agree with all 2,545
receivers on each opening. This uses the ordered traffic after the run.
For comparison, predict the fifth date relative to the first by half
the difference of the two minimum contact distances. The sources occupy
the same register lane so this is integral.

| Opening in table order | One return early | Exact | One return late |
|---|---:|---:|---:|
| 1 | 36 | 2,289 | 11 |
| 2 | 36 | 2,289 | 11 |
| 3 | 3 | 2,264 | 61 |
| 4 | 57 | 2,275 | 7 |

Early and late describe the observed fifth date relative to the distance
prediction. The contacts explain much of this signal. The payment order
resolves the remaining differences. A clock whose rate depends on
unexamined apparatus details could still give other durations.

## Replay

Run `python3 -IBS check.py` for both proofs and controls. Run
`python3 -IB acquire.py` with NumPy and a C compiler for the native
comparison. The [four sets of records](books.json.gz) have decompressed
SHA-256 `53b01c2a2f5e2eacd8921e7a3be8d62cdb8cf660eb9949572d0cf08cb6632589`.

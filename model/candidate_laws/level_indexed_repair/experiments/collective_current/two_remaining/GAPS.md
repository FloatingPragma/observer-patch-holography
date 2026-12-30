# When one payment is missing, where does the next one go?

**A gap in ordinary traffic can predict a chain of real payments.**
On a bounded Level 202 opening, a gap recurred at 40 successive
intakes. The next 39 matching payments went through the same
registers in the same order. Nothing was added to the opening.
[One passage on the complete sphere](PASSAGE.md) also tests
what changes when we change the level.

This is level-indexed repair v0.1. The final law remains open.
The observations here use each opening once. Repeating settlement
checks the records. The detector never compares two worlds.

## 2a · Find the appointment before asking the payee

[Plan](GAPS_PLAN.md) · [Reader](gap_reader.py) · [Tracks](gap_tracks.py)

Consider a station with three working neighbours. Its book alternates
between blocks of receipts and blocks of issues. With stock four
every receipt guarantees at least one issue on the next visit.
So a block of receipts comes from exactly one intake. Take the
first three issues of the following block, or the whole block if
shorter. These are precisely the immediate dispatch. A dispatch
of fewer than three empties the reserve. Further issues require
another receipt.
[Service rule](../../../SPEC.md)

Take a block of two receipts. Call this one gap. Before the block,
the reserve is three plus earlier receipts minus earlier issues.
With a positive reserve the sender can still pay everyone. With
zero reserve it pays the two sides following its last paid side.
**The neighbour on that last side will lack a payment.** More
generally a deficit of d receipts from three with reserve r
leaves max(0, d − r) unpaid sides, starting with the previous
last side and working backwards. The new reserve is max(0, r − d).

How can the neighbour identify the occasion? There is no ticket
for an omission. Before opening the neighbour's book, find a
different payment that must arrive at the same intake. Match
the nth issue and nth receipt on each directed contact.
A matched immediate payment advances one link from the sender's
intake to the receiver's. Walking it backwards subtracts one.
The service rule proves this difference even across silent visits.
No duration is assigned to a link.

Start at the triggering intake. Search up to twelve matched links,
keeping the signed total at or below zero. An intake reached at
zero whose immediate issue pays the neighbour gives an appointment,
specified by payer and ticket number. The search omits the payee
entirely and reads the sender only through its triggering intake.
It can use contemporaneous records of other payers. Finally open
the payee's book. Two appointments must name the same intake.
Score the predicted presence or absence there. Abstain without
a witness. This is a separate withheld reading at each link.
Later forecasts may use earlier answers.

| Stock four, seeds 83101 to 83108 | Starts | Present | Absent | Unlocated | Followed at least one gap | Longest chain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Whole Level 1, station 0 | 388 | 434 | 222 | 508 | 83 | 13 |
| Whole Level 2, station 0 | 2,755 | 4,053 | 2,027 | 2,185 | 1,165 | 34 |
| Bounded Level 202, station 0 | 1,238 | 1,723 | 839 | 1,152 | 385 | 39 |
| Bounded Level 202, station 3038 | 710 | 757 | 388 | 985 | 159 | 10 |
| Bounded Level 202, station 3039 | 732 | 830 | 394 | 972 | 176 | 13 |

Each start asks about all three neighbours. **11,667 answers
matched and 5,802 were unlocated.** Two other payers agreed on
5,766 appointments. Predicting three payments throughout misses
3,870 absences. Ignoring the reserve misses 24 payments.
To follow a single gap, require exactly two receipts at its next
stop. End on absorption, another gap, an unlocated appointment or
the panel edge. Overlapping stretches count separately.

## 2b · A second passage on paid contacts

The missing payment leaves no direct link in the paid history.
Between those consecutive intakes there is room for only one
transfer. A longer paid path cannot connect them either.

Suppose x passes the gap to y. Then the next door at x points
to y and the reserve is empty. If x gets any payment at its next
opportunity, the first new issue goes to y. This is the earliest
possible next intake at y after its gap. If y passed the gap
on to z, the very same argument obliges y to pay z first.
Induction gives one chain of positive tickets following the
entire route, one local opportunity behind. Each payment joins
the next intake. We do not assign a unique incoming unit to
an outgoing payment.

Three sufficient checks for that first renewed intake are useful.

* One of the two actual payees of x immediately pays x back.
* On receiving the gap, y immediately pays x.
* A second isolated step is visible. Either y paid x or the gap
  returned directly to x, where two other payments arrived.

In the 1,968 followed stretches the first check sufficed in 1,829.
The three together covered 1,953. Checking every ticket found the
chain in all 1,968, including the remaining 15. We developed this
second test after seeing the gap routes. The 39-link example begins
at credit 1094 of 0 on seed 83106 and ends at credit 1161 of 65.
The numbers are on different clocks. The positive tickets establish
a causal route, without proving that the gap itself carries a
substance, a phase or an independent message.

## 2a · Can a larger object keep its sign?

Use the [previously fixed ternary meter](../../particle_identification/families/face_returns/bounded_charge/README.md)
on the bounded chart only. Its stock weights q at 3038 and 3039
are −1 and +1 respectively. At 0 all three neighbours have zero
weight on **every** grounded ternary meter of this class. The
weights at 0 itself can vary.

Subtract a locally complete intake of three and its complete
dispatch. This is an accounting convention. Each missing input
at x contributes −q(x) modulo three. If x passes the gap to y,
its two actual paid sides have combined weight −q(y) by the
[conservation rule](../../particle_identification/charge/CLASSIFICATION.md).
The reading left at x is therefore q(y) − q(x). The moving
shortfall at y contributes −q(y). These add to −q(x).
Keep adding earlier changes at each site when the route returns.
We isolate the contributions of this route. Other traffic can
also change the same stations' readings.

Require every nonzero contribution to stay at the current station,
then allow its three neighbours too. Check at every step through
the last isolated intake. Among 335 followed starts at 3038 and
3039, the first test succeeds throughout 256 stretches and the
second throughout 299. The extra room lengthens 79 prefixes.
Of these, 65 gain one step and 14 gain two. The longest signed
route starts at 3039 on credit 453 of seed 83104 and reaches 2864
at credit 481 after 13 transfers. It revisits several stations.
Maximum separation from the start on the two signed panels is
three working contacts for the first test and four for the second.

**Two extra steps is an upper bound.** At the first change of
weight on x to y, a nonzero contribution stays at x. The next
step must return to x to keep it within one contact. All other
neighbours of y lie on x's lane, with no direct door to x.
The return leaves an opposite contribution at y. At x there
has been no intervening dispatch opportunity. Its last two
issues rotated the skipped side, so its next single gap cannot
go back to y. Any continuation now leaves y out of range.
This proof needs a single uninterrupted gap with no reserve,
reciprocal distinct working doors and opposite lanes. It does
not exclude a larger composite or an interaction at a meeting.

**Two gaps together.** In an exploratory extension take every
intake of one with zero reserve at the same centres. Follow both
omissions by the [joint rule](PASSAGE.md). Of 10,730 starts,
103 had a resolved split. This detector missed the
[reunion later confirmed at 37](JOINT.md).
10,499 tracks ended without a locating ticket, 228 at a third
gap and three with reserve. None confirmed a reunion under
the original rule. This sample leaves binding open.
Neither the ternary price nor the paired tickets establish
electric charge, spin, proper time or rest energy.

## Replay

[Panel books](gaps.jsonl.gz) · [Acquisition](gap_books.py)

Run `python -IBS gap_tracks.py` and `python -IBS gap_transfer.py --pairs`
here with Python 3.11 or later. To reproduce all 24 full settlements
in both work orders, use `python -IB gap_books.py` with NumPy and a
C compiler. The archive includes the opening settings and the
fingerprint of each settled bank.

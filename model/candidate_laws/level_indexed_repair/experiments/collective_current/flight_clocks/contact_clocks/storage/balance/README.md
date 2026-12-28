# Can another route time the work held at 7?

**Observers 33 and 7 can read the number of extra round trips from
one packet each.** There are five answers, from zero to four. They
agree with the paid trips in all 72 enrolled exposures. A missing
launch mimics four trips in all 72 blanks. The first two entries at
7 distinguish these preparations. The count measures the return
signal. The stored unit has no measured oscillation.

This is Level Indexed Repair v0.1 with a supplied opening. The final
law remains open. The [earlier storage test](../README.md) traced
one free path. Here a separate reference reaches the same payee
during the same settlement. The [plan and apparatus](PLAN.md) give
the roles, openings and controls.

## 2a · What the payee sees

Source 18 pays the empty 7 twice. Station 7 pays 0, retains one
unit and waits for 0's return. The return enables 7 to pay 16. The
route through 12 can make zero, one or two extra round trips at
each of 25 and 27. Call their sum \(k\). The first measurement
uses one reference from 18 through 9 to 33 and on to 16. Five
switches on this line each enable one extra round trip. Set any
subset and call its size \(j\).

With one resident at 16, group consecutive receipts into an intake.
A debit separates intakes. Across 6,912 source exposures, 7 reached
16 first in 3,456, joined 33 in 1,584 and came later in 1,872.
In every case these outcomes correspond to \(k<j\), \(k=j\) and
\(k>j\), respectively. With 16 initially empty a lone first
arrival can cause no debit. Comparing the two receipt priorities
then identifies a joint arrival by reversal of the payer order.
The counts include both priorities and both openings at 16.

With one resident already at 7 and one fewer unit at 18, replace
\(k\) by \(k-1\). With the same reduced launch and 7 empty only
33 reaches 16. At fixed priority on Levels 2 through 5 and bounded
Level 202, the compact payment words of **0, 5, 7 and 12** stay
identical across all full source settings of this comparison.
Level 1 gives two words at each of these sites. Identical local
words cannot distinguish those waits.

## 2b · A single exposure with two references

Route one reference through 35 to 33 and the other through 9 to 29.
Give 16 one resident and aim its doors at 33, then 7, then 29.
The first two intakes at 16 suffice. The second is unnecessary if
7 appears in the first. All 1,476 comparisons on the 82 eligible
placements return the correct sum. These counts describe the
tested menu, including reversed priorities.

For the packet test select placements where three distinct labels
already mark the storage arm (S) and the two references (A and B).
Use the union on the first ticket **from 16** received by 33 and
by 7. A juxtaposition denotes union. Neither observer reads the
other’s book until they compare their answers.

| Extra trips | Intakes at 16 used for the call | Packet at 33 | Packet at 7 | Bounded Level 202 pair |
| ---: | --- | --- | --- | --- |
| 0 | 7 | S | SA | 2, 10 |
| 1 | 7 and 33 together | SA | SA | 10, 10 |
| 2 | 33 then 7 | A | SA | 8, 10 |
| 3 | 33 then 7 and 29 together | A | SAB | 8, 11 |
| 4 | 33 then 29 | A | AB | 8, 9 |

The table follows from the first two issues of 16. A joint first
intake puts both marks on both issues. Otherwise the first issue
carries the first intake and the second carries the union so far.
Each observer alone gets three possible packets. Together they
distinguish all five. They cannot in general tell how 25 and 27
shared the trips.

**Why check the launch?** The detector can pay back into the
experiment. With four trips, 16 can pay 7 before 7 pays 16. In the
blank, 7 receives only one payment from 18. The payment from 16
then enables 7 to start a late journey. Even the later appearance
of a payment from 7 at 16 is insufficient. Require the two initial
receipts from 18 at 7, the prepared 16, funded reference entrances
and the three channel labels. All 648 controls fail at least one
check. Muting a label preserves the intake comparison. With B
unfunded the raw packet call never exceeds two.

## What can be calibrated?

The comparison identifies a common **counting** unit. Every subset
of \(k\) reference switches ties the return with \(k\) extra trips,
for every allowed division between 25 and 27. This tests the
replacement of a trip by one at a different station.

For a duration interpretation, suppose each joint intake means
equal arrival dates to within \(\epsilon\). Suppose also that the
return has duration \(D_k\) and the reference has duration
\(B+\sum_{i\in I}d_i\), with each switch adding a fixed positive
delay independent of the others. Each singleton tie bounds
\(|d_i-(D_1-B)|\) by \(\epsilon\). A tie with \(k\) switches thus
bounds \(|D_k-B-k(D_1-B)|\) by \((k+1)\epsilon\). At zero error
the increments agree exactly.

Neither assumption follows from the order test. Replacing both
scales by the same strictly increasing nonlinear function preserves
all decisions, including the advance of the resident control.
Joint intake can also conceal a range of arrival dates. A separate
clock must test these alternatives. The experiment establishes no
proper duration, internal phase or rest energy.

## Replay

Run `python3 -IBS read.py` for the scores and an independent
reconstruction of all 1,832,130 compact entries. Run `python3 -IB acquire.py`
with NumPy and a Linux C compiler for the native comparison. Both
check the [archive](readings.json.gz). Uncompressed SHA-256
`ca961f2671ca4b8f8fc296d433e941f9e633966ded53c51ef7e6d2d51ba0a77b`.

# A receipt clock can miss a whole return

On level-indexed repair v0.1, observer 2302 sees the same compact
journal through six receipts on two complete Level 3 openings.
At 2284, 2292 and 2290 the number of completed returns between
the corresponding payments doubles. With a credit report already
carried by the law, 2302 can tell which happened and predict a
later signal. Observer 1338 does the same on the bounded Level 202
chart. The final law and a physical proper-time standard remain open.

## 1 · How the gap occurs

On the [registered opening](SILENCE_PLAN.md), even stations begin
with four units and odd stations with one. A full turn pays each
neighbour once. Remove one unit at C. The last payment of its first
turn goes missing. The chosen hands lead the missing payment
through B, A and P to O. The three routes have no other common
station. There is no change to service.

| Opening | O | P at its three doors | Side observers S | Reporting observers W |
| --- | ---: | --- | --- | --- |
| Complete Level 3 | 2302 | 2297, 2299, 2301 | 2284, 2292, 2290 | 2219, 2251, 2197 |
| Bounded Level 202 | 1338 | 1225, 1229, 1457 | 1334, 1342, 1580 | 1221, 1231, 1461 |

If all three payments go missing together, O has nothing to record
and no extra unit to pay back. Each P then lacks one payment, but its
next door points at O. All three pay O again. With fewer than three
withdrawals, at least one receipt remains at O on the second turn.
The minimum of three refers to this mechanism in the alternating
interior before any influence from a collector. It follows from
conservation of the number of missed payments on a full layer.
It says nothing about sparse openings.

## 2a · Measure an interval elsewhere

Consider 2297's first two payments to 2302. Before each, find the
latest receipt at 2297 from 2284. Match these two payments in
2284's own book. There, count the replies from 2297 between the
matched issues. Require a reply after every issue before the next.
This procedure uses neither 2302's book nor a beacon range or bound
on delivery delay. It compares actual exchanges. It does not trace
a distinguished unit of inventory through them.

Repeat across all eight subsets of missing payments and both
panels, with seed 1477 and again with seed 2411 and intake order
reversed. The [reader](silence.py) compares both ends of each
relevant payment in the [saved books](silence.json.gz).

| Situation | Contacts tested | Returns at S | Incoming blocks elapsed at O |
| --- | ---: | ---: | ---: |
| The arm pays normally | 48 | 1 | 1 |
| The arm misses while at least one other pays | 36 | 2 | 2 |
| All three miss | 12 | 2 | 1 |

Without and with all three withdrawals the compact prefixes agree
through the sixth receipt on each of the four paired openings.
They contain the same doors, directions, masks, ordinals and local
credits. No function of that prefix alone distinguishes one return
from two in both runs. A mark placed six contacts out on the S side
first reaches O in block three or two respectively. All 24 such
probes agree. These probes are new preparations.

## 2b · Let O predict the next signal

The [second plan](REPORT_PLAN.md) uses the law's two clock slots.
The first takes O, the second takes an odd register W one contact
beyond S. Swap whole homes to register O as the first reader.
Undoing that permutation gives identical compact books at every
working station to the copy without this registration. The second
slot can take one W per run. These are matched copies, not three
simultaneous observations. [Native runs](reported_acquire.py) ·
[Delivered reports](reported.json.gz) · [Reader](reported.py)

At credit six O reads the largest credit from W it has learned
through paid contacts. W receives three payments before its first
issue. Its report needs at least three contacts to reach O. It
gets there through S and P. The report advances by three for each
observed return at S on these arms. We also reconstruct all six
reports from the actual earlier payments, without the clock slots.

A new mark starts eight contacts away. On this preparation S's
first door points to P so S can forward it even if one payment is
missing. When P failed to pay O, its next door pointed at O. Of
its other neighbours, A points back to P after missing its own
payment to P and S starts towards P. Thus P gets all three payments
on the fourth turn. The mark reaches O along a shortest path.
O's compact prefix again agrees through receipt six, including
absence of the new mark.

| O's delivered credit from W by receipt six | Predicted first block carrying the distant mark | Correct |
| ---: | ---: | ---: |
| 3 | 4 | 36 of 36 |
| 6 | 3 | 36 of 36 |

Each of the 24 source placements and openings was read with three
different reporting stations. The selected P contact carries the
mark in the predicted block even when a different payer delivers
it first. Counts describe the complete enrolled menu.

Replace W with B on the withdrawal arm. B loses its first receipt
on the affected opening, giving a report of 5 instead of 6 in all
12 affected cases. The decoder rejects it. The 12 ordinary controls
still report 3. All 24 controls seven contacts away report zero at
the cut. The decoder rejects them too. Reporting a credit alone
does not supply the calibration.

The comparison separates a local pause from a longer signal path
on these records. It establishes a useful prediction from a second
observer's delivered reading. We have no proof of a universal period
for these returns under changed funding, motion or gravity. See the
[independent 57 and 34 comparison](CALENDARS.md) for a transfer test.

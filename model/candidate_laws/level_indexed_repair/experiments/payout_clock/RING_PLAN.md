# Can the receiver price a second visit?

**2a and 2b · level-indexed repair v0.1 · complete Level 4.**
Forecast before running these openings. The final law remains open.

The [single releases](LOOPS.md) order receipts along a chain.
Any positive cost per payment preserves that order. Instead
ask 4468 which of two payments returns first, using the
[four postings](NESTED.md) of its own book. One answer means
both came in before the next issue. It need not mean equal
durations.

## Supplied apparatus

Use placement zero, seed 1477, stock one except at 4468.
The five lists in `doors.json.gz` specify station and initial
door. SHA-256 of the decompressed bytes is
`65c38ea42a6c959c1d6c21e94b675a39d78d76110e9528bbed8ce30452a1e0a2`.
The first list sets the reference through 4427. Choose one
of the next two loops and one of the last two trees through
4471. Superpose these three lists. Only at 4466 do the last
two settings disagree. Run both choices there, 2 for the
loop and 0 for the tree. Change nothing else within a pair.

We designed the doors on the contact list. Grow simple
cycles by replacing short arcs around a face with their
complements. On unused stations grow trees that favour
adding a first or a second child respectively. Take children
in the order that lets the next door point back to the
parent. These are deliberately prepared routes.

## Predictions and controls

For each of the eight settings start with two units at 4468.
Read both trips in turn from signed payments, stopping with
the second return. Expect disjoint interiors. Count stations
with one, two or three receipts in the interior of each trip.

| Route | Payments | Once | Twice | Three times |
|---|---:|---:|---:|---:|
| Reference | 1536 | 1533 | 1 | 0 |
| Short loop | 1534 | 1531 | 1 | 0 |
| Long loop | 1538 | 1535 | 1 | 0 |
| First tree | 1536 | 226 | 317 | 225 |
| Second tree | 1536 | 330 | 109 | 329 |

With three units at 4468, predict **4471 then issue** on
the short loop, **4427 then issue** on the long loop and
**both before issue** on each tree. Predict every paid
word up to first intake by advancing along both serial
trips to the shorter length. Test both priorities and
both traversals through settlement. Retain all failures.

For a proposed score on the variable trip give one price
to each multiplicity. Allow a different monotone response
from score to ordered answer in each pair. Require it to
stay fixed when only 4466 changes. If the predictions hold,
each tree must cost strictly more than the short loop and
less than the long one. Test the resulting bounds on the
prices, including a different cost for the first receipt
at a station and for later ones. Keep this inference apart
from the serial path comparison. No transfer of calibration
from Level 202 and no elapsed time assumed.

# A clock comparison that survives a change of route

**Change the order of two tours at 2302. One ends on receipt
27, the other on 25. Account for the intervening groups in which
a sender pays someone else first and both take six turns.**
On new releases we can also [date a payment with the entire
contact hidden](GAPS.md). These are experiments on
[level-indexed repair v0.1](../../../SPEC.md). The final law
and the identification of this clock with proper time remain open.

## 2a · Why the order matters

Use the [circulating opening](../README.md) at whole Level 3,
phase zero, forward preparation. A turn marks a group of
consecutive issues at one station. Date it by the last receipt
before the group. To pass a date to the next neighbour, read
the first receipt reporting that date or higher, then take the
date of the next issue group there. Use six such transfers in
increasing ring order for F and six in decreasing order for G.
Each transfer is a comparison of the two stations' books.

Start on credit 7 at 2302. Going G then F gives 7 → 19 → 27.
Going F then G gives 7 → 15 → 25. A strictly increasing clock
conversion with a constant elapsed cost per tour would make
both answers the same by addition, even with different costs
in the two directions. It fails on those events. Starting at
the triple on credit 6 gives 24 either way.

At 2302, 2274 and 2276 choose a local mark out of three and
repeat one lap later. Require both transfers via the intervening
neighbour to land on the chosen marks, with the same shifts
and six more receipts on repetition. Try all 27 choices. On
the larger domains the [forecast](CIRCUIT_PLAN.md) gave all
1,296 four-reading comparisons. Blank admits only 111, forward
only 000 and backward both 000 and 111. Here 0 selects the first
of the three marks, 1 the second. Every surviving choice gives
one lap for a two-way comparison. A complete F takes one lap
and G two. Changing any clock origin cancels on a complete circuit.
Neither the difference nor the choice of marks identifies a force.
None of the four individual changes admits any complete choice.

The larger domains are whole Levels 3 and 4 and the bounded
Level 202 chart, including the second Level 4 opening. On whole
Level 2 the forecast missed 152 of 324 comparisons. Forward
retained choice 000 on all six preparations. Two blanks lost
their only choice and two backward openings lost choice 111.

## 2b · Separating forwarding time from time on a contact

At a station count turns from zero. For each directed ticket
join its issue group k to the first group l after its receipt.
On the first payments in opposite directions between two
stations require the two shifts l−k to sum to one. Use five
ring contacts and all six outward contacts for calibration.
Set the origin at the first ring station and choose offsets
along this tree so that each measured shift is half a turn
after the offsets. This splits a measured return equally by
convention. It makes predictions for the unused edge and later
payments. No service timestamps enter the reader.

On the first payment both ways on the sixth edge, all 480
predictions held. On later tickets test sender indices 3 through
15. On a tour, count the groups from the requested sending
mark until the first actual payment to that neighbour. That
is the wait. Check that the direct ticket was indeed the first
confirmation. If each ticket has the calibrated shift, the
offsets cancel on return. Subtracting the measured waits must
leave three turns per six contacts. The [wait test](WAIT_PLAN.md)
also includes the two orders of the double tour.

| Opening | Later tickets | Misses | Wrong returns out of 2,160 |
| --- | ---: | ---: | ---: |
| Blank | 6,232 | 0 | 0 |
| Forward | 6,220 | 0 | 0 |
| Backward | 6,232 | 0 | 0 |
| Combined | 6,232 | 0 | 0 |
| Load + | 6,206 | 32 | 0 |
| Hand + | 6,262 | 0 | 0 |
| Load − | 6,306 | 564 | 74 |
| Hand − | 6,482 | 1,800 | 712 |

All first confirmations in these comparisons used the predicted
ticket. Often they reported a later date. Counting an earlier
date as confirmed would be a poor way to identify a specific
emission. On blank, forward and backward the outside stations'
paired receipts matched 3,424 of 3,510 turn readings. The first
shift misses in the saved prefixes for these three arms occur
on Level 2 at index 24 in four settings and 45 in two. On the
other domains no shift failed in those prefixes. An empty
turn can leave no issue in a local book. The [other observers'
dates](GAPS.md) can resolve such gaps.

## What this tells us about a mass measurement

[Three outside receivers](READINGS.md) exclude one or two of the
tested stationary origins on the larger domains. Their simultaneous
reports also put a lower bound on delay variation in a direct,
symmetric distance interpretation. The waits above concern the
inside circuit. They do not calibrate the one-way delays of a
[recoiling body](../../particle_identification/joint/motion_clocks/mass_ratio/README.md).
The repeating pattern transfers timing information without
additional recoverable work at settlement. There is no identified
electron or isolated recoil in these preparations.

## Reproduce

From this directory run the readers with standard Python.
The acquisitions need NumPy and the candidate's C compiler
environment. They check the archived samples. We retain the
first 192 entries per station and 48 native reports per
instrument direction. There are only two native reader slots
at once. The repeated placements reproduce the twelve complete
paid books and agree with a separate trace through one settled
set of journals. Reversing the traversal of independent stations
is a replay control. Changing the priority of incoming contacts
is a different preparation.

```sh
python3 -IBS read.py
python3 -IBS circuit.py
python3 -IBS waits.py
python3 -IBS gaps.py
python3 -IB native.py
python3 -IB pairs.py
python3 -IB fresh.py
```

[Outside reports](panels.json.gz) · [Inside reports](inside.json.gz)

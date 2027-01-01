# Later payments constrain the first reply

**2a and 2b · Same bounded Level 202 sources and first reply.**
The [short experiment](../README.md) admitted a clock giving
16 one silent extra turn while the active witnesses kept time.
We extended the active records **after the reply**. The new
comparisons rule out that clock even if all three observers refit
their rates. A separate argument for clocks valid on arbitrarily
long finite continuations removes the choice of a six-phase grid.

## What was measured

On both short-return preparations follow the [original programme](../PLAN.md)
through 7's third new receipt from 18. The earlier reply and the
full interval that encloses it have already ended. The local cuts
at 7, 16 and 18 are operations 11, 8 and 17. Fork the same bank.
One copy clears with all its original words unchanged. On the other
give 6,156 additional units each to 0, 7, 9, 16, 18, 29, 33 and 35,
as [specified before the run](PLAN.md).

Each extended copy settled with 29,381,514 issues and 29,338,125
working receipts after the initial cut before the pilot. The
difference went to the collector. Both sender orders agree.
The routed replacement repeats the signal comparison.
The first part of each book remains the one in the shorter run.
Only the later payments differ.

The observers match each payment by sender, door and ordinal.
Here 7.5 means operation 5 at 7, counted from before the pilot.
Add 6j to every operation number in these lines. They hold for
j from 0 through N = 2,048 inclusive.

    7.5 < 7.7 → 16.3 < 16.8 → 7.10 < 7.11
    7.5 < 7.8 → 18.12 < 18.15 < 18.16 → 7.11

Use 7.5, 16.3 and 18.15 and their repetitions as marks. Each
neighbour's mark lies strictly between consecutive marks at 7.
If consecutive marks on the fully occupied words cost a steady
period for that observer, then

    (N−1)P₇ < N Pᵢ < (N+1)P₇,     i = 16 or 18.

Thus both period ratios lie strictly between 2047/2048 and
2049/2048. No position inside a turn, constant flight time or
synchronized origin enters this bound. The [earlier example](../README.md#what-still-permits-a-hidden-turn)
uses 9,980/10,000 at 16, outside this interval.

## Why changing the rates cannot save the extra turn

The initial payments give the enclosure

    18.4 → 7.1 < 7.2 → 16.1 < 16.2 → 7.4 < 7.5 < 7.8 → 18.12.

Use local periods for each duration. Assume the occupied marks at
18.3, 18.9 and 18.15 are also one period apart. Assume 7 hears the
first two payments from 18 at the same position in its own cycle.
An unknown positive integer m turns may pass between them.

| Reading | Definition in the named observer's periods |
|---|---|
| m | 7.1 to 7.5 |
| ε | 7.5 to 7.8 |
| α | 7.1 to 7.2 plus 7.4 to 7.5 |
| β | 18.3 to 18.4 plus 18.12 to 18.15 |
| w | 16.1 to 16.2, the turnaround in question |

Enclosure, positive delivery times and the period bounds imply

    m + ε < (2−β)(1+1/N)
    w (1−1/N) < m−α.

Consequently ε + (1+1/N)β ≥ 2/N forces m = 1. Then α ≥ 1/N
forces **w < 1**. For the earlier 10,000-slot example, ε and α
are each 6/10,000 and β is 7/10,000. All the inequalities pass.
Its proposed turnaround of 1.0009 periods fails even if the
relative rates are free. Both the 17 and 19 position shapes
also require w < 1.

There are compatible assignments without the skipped turn. In each
of the three shapes the gap from the last issue to the first receipt
exceeds half a period. In the extended occupied words put the two
lanes half a period apart, with the issue labels from the short
test. In each half-service the latest issue then precedes the
earliest receipt. The other observers' operations can be inserted
in their local order within the corresponding issue and receipt
intervals. After the measured window the remaining unpriced events
can follow in any order respecting the contacts. This establishes
compatibility. The lane order itself supplies no elapsed time.

## A result independent of the grid

This next statement concerns a family of preparations. Its extra
premise is that the clock works consistently on every finite
extension below. The recorded run tests one length.

For any positive integer N supply 3(N+4) units per station at the
same late cut. A station can issue at most three units per visit.
The funded stations keep one unit each, so for at least N+4 visits
each pays every neighbour once. All working neighbours of 7, 16
and 18 are among the eight. The first issue hands and incoming
priorities at the cut are fixed. By induction, every further pair
of visits appends the same occupied words in the same order for
that many turns. This gives the two lines of enclosures above
for any finite N. The [service rule][law] proves the implication
for finite integer funding. Machine integer and journal capacity
limit what the executable can run.

Assume durations through an observer's fixed local history in its
own period units cannot change with later funding. Then m, ε, α
at 7 and w at 16 are fixed before this purchase. Choose any finite
N larger than both 2/ε and 1/α. The two inequalities force m = 1
and w < 1 even if β is only known to be positive. There is no need
to choose the intervening phases or assume a numerical clock
energy. The periods may differ and need not retain their ratios
between copies.

The [prefix comparison at 16](../README.md#what-is-identical-at-16)
then carries w < 1 to the ordinary first reply for a clock determined
by that local history. It does not transfer 7's elapsed duration or
the travel time of the two legs. This argument still needs a steady
period on the occupied marks, recurrence of the early receipt phase
at 7 and local determination of normalized durations. A clock
reconstructed using the later history may violate that last premise.
No modular calibration has been derived here.

## Replay

Run `python3 -IBS read.py` to check the [retained prefixes](books.json.gz),
compare the common cut and match all 2,049 pairs of enclosures.
The archive holds the three readers' measured windows, totals and
settlement fingerprints. Run `python3 -IBu acquire.py` with the
native simulator to rebuild both histories, compare the earlier
records before the split, and check both sender orders through
settlement against the independent clearing queue.

[law]: ../../../../../../../../../../../../../../../../../../../../../../../../../../../SPEC.md#opening-and-service

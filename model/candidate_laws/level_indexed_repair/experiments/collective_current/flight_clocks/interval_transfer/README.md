# Which intervals do the neighbours determine?

**Observer 72 receives three payments from 51 at credits 1744,
1747 and 1750. Two releases give every station the same journal.
From the second receipt to the third, the laboratory counts
144 committed half-visits on one release and 146 on the other.** No reader of those journals
can tell which count the laboratory used.

The same records support a positive prediction. With one receiver
absent, its neighbours can often tell which of two payments it
received first. On 36 releases with three held donors the comparison
picked the order on **557 of 576 pairs**. Every call agreed with
the omitted notebook. The other 19 pairs include one common intake.

This tests observer measurements (2a) and agreement between observers
(2b) on level-indexed repair v0.1. The final law remains open.
The measurement concerns the order of specific receipts. Physical
proper time requires an independently calibrated clock.

## The clocks and the flight

Use [the same bounded Level 202 opening](../release_window/README.md)
with absorbing boundary, placement 1, seed 1499, stock four and
reversed priority. The [native replay](enrol.py) checks the initial
settlement against the stored fingerprint. Register numbers below
index the names and lanes in [the calibration](trials.json.gz).
We start the comparison just after 72 pays ticket (72, 2, 581) to
49. This identifies a common cut in the preparation. It supplies
no shared time zero.

Call a block of consecutive receipts before the next payment an
*intake*. A station with q receipts can pay its next q tickets at
its first opportunity. Pair each of those issues with the recipient's
record by payer, door and ordinal. That gives a comparison between
two named intakes. The [derivation](CLOCK.md) shows how the first
three intakes of the initial settlement give a common comparison
unit on 6,396 stations. One unit represents half a reciprocal return.
The ordinary service protocol supplies a competing explanation for
the entire pattern.

The [36 earlier releases](../release_window/grid.json) provide a
test on the same returning excitation. For a fixed grant at 72's
entry 3483, change when the one unit enters 51. The entries below
are differences between intake dates in the comparison, in half
returns. They require the directed comparisons to remain stable.
Parentheses denote strict bounds.

| Grant at 51 | 72 from 1744 to 1747 | 72 from 1747 to 1750 | Observer 0 from 1954 to 1955 | Observer 0 from 1955 to 1956 |
| --- | ---: | ---: | ---: | ---: |
| Entry 3478 | 36 | 1,144 | 2 | 20 |
| Entry 3481 | 38 | (1144, 1151) | 2 | 20 |
| Entry 3483 | 38 | 1,144 | 2 | 20 |
| After clearance | 30 | 74 | 2 | 20 |

The three returns use tickets (51, 2, 582), (51, 2, 583) and
(51, 2, 584). Equal differences of three credits on 72's clock
therefore allow very different comparisons. The equal single-credit
gaps at observer 0 also have different lengths in this description.
[All intervals and scores](readings.json)

## Withhold the receiver

Omit the entire post-cut notebook of 34, 76, 86 or 201, one at a
time. The reader keeps the earlier calibration, the local priorities
and the issue counts at the cut. For each pair of immediate payments
there from different stations, predict which arrives first or whether
both belong to the same intake. All other notebooks through clearance
are available. A call can depend on later records. This is a test of
reconstruction.

The first reader compares the issuing stations' dates. The second
also matches the payments the neighbours receive back. For example,
grant the reference unit at 72's entry 3483 and the extra unit at
103. If admitted at the cut, (158, 2, 627) reaches 201 before
(246, 2, 589). If admitted when observer 0 receives its first
post-cut payment, 201 sees them in the reverse order. The other
journals force neither order of the two issues by causal precedence
alone. Both clock predictions agree with 201.

| Data | Runs | Pairs | Ordered issues | From clocks | With exits | With first payment at the cut |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Donors 51, 103 and 136, excluding repeats of the earlier grid | 26 | 606 | 173 | 338 | 594 | 594 |
| Distinct sets of books in that row | 17 | 395 | 113 | 227 | 391 | 391 |
| Held donors 105, 74 and 55 | 36 | 576 | 194 | 388 | 557 | 558 |
| Distinct sets of books in that row | 24 | 384 | 134 | 262 | 377 | 378 |

All definite calls match. The counts share tickets and are dependent.
The first series had ten additional runs with books matching the
earlier grid. In each series six requests for 49's third post-cut
receipt never fired. [The first predictions](forecast.json) were fixed before scoring the original comparison. We developed the exit comparison
on those examples and fixed it for the [held series](followup-forecast.json).
Five ticket pairs in the held series were correctly ordered both
ways on different preparations. [First design](PLAN.md) ·
[Exit test](EXITS.md) · [Held notebooks](followup.json.gz)

The last column uses a further condition identified after scoring.
Station 49 has the sole spendable unit at the cut and pays 74 at its
first opportunity. Its receipt at 74 cannot follow any other post-cut
intake. Adding this lower bound resolves the common intake at 34
for the immediate grant to 55 and reference at entry 3486. The tickets
are (19, 1, 649) and (53, 1, 642).

## What information is missing?

**A bit at 34.** All remaining ambiguities concern (53, 1, 642)
and (57, 1, 645) at 34. For every one we have a legal release with
the opposite order and identical records outside 34. The laboratory
uses a different trigger. The single differing notebook changes
two receipt words. The grants have the same local entries. The
outgoing labels, clock marks and pages agree ticket by ticket.
The [twelve pairs](twins.json) each cover three choices of trigger
at observer 0. No computation on the outside journals can distinguish
the two cases without learning something else about the preparation.

Reuse the [fifth label](../release_window/REPORTER.md) on a separate
opening. After the cut 34 lights it on receiving through its door 1.
Station 19 reads the bit on ticket (34, 2, 646). It reads zero
when 53 paid first and one when 57 paid first in every pair. A silent
switch gives two zeros. Switching on door 0 gives two ones. The
[twin replay](twins.py) checks every paid word with this bit removed.
One binary report therefore suffices for this choice. The switch
is supplied apparatus.

**A difference even 34 cannot read.** On the two releases triggered
by 201 and 207, even 34's records coincide. No extra memory computed
solely from the same local inputs can recover which trigger fired.
[The proof and the clock comparison](CLOCK.md#the-missing-two-transfers)
give a constraint on any proposed physical clock. Its reading must
agree across these releases unless a further measurement distinguishes
them.

## Can the same clock serve several neighbours?

On fresh settlements a counter built for one neighbour bounds all
162,748 covered clock marks. Two complete Level 2 openings exclude
one fixed counter per station for a class that includes this design.
[The paired counters and the two finite obstructions](partners/README.md)

## Replay

From this directory use Python 3.10 or later. The readers use the
standard library. Run the native acquisitions with the reference
law's NumPy and C11 environment. The commands compare against the
stored evidence.

```sh
python3 -IB enrol.py
python3 -IB enrol.py --more
python3 -IBS predict.py
python3 -IBS predict.py --more
python3 -IBS check.py
python3 -IB twins.py
```

[Clock reader](comparison.py) · [Exit matching](replies.py) ·
[Blind comparisons](predict.py) · [Scoring](check.py)

# Three groups recover a common return interval while traffic changes

On the complete Level 0 sphere, **3, 11 and 5 can each measure the same
interval without sharing any of their timing records**. They compare two
emissions by 0 after reading their own books. Each listener uses six
neighbours. In one comparison 3 counted 38 receipts in 15 intakes and
11 counted 39 receipts in 16 intakes. Both measured **16 reciprocal
returns**. [Test plan](PLAN.md) · [Held records](held.json.gz)

This tests level-indexed repair v0.1. It extends the
[constant contact delay calculation](../CLOCK.md) to a separate delay for
every pair of traffic levels on every directed contact. The clock reads
closed intervals under the repeatability hypothesis below. A reading
depends on both travel and handling. Relating that interval to a physical
proper time and finding the final law remain open.

The [individual payment comparison](wire/README.md) dates repeated
tickets on a directed contact. It tests a different repeatability
condition when the other payers change. With the reporting neighbour
at 3 or 5, station 0 can read a spacing that its journal with 11
misses.

## 1 · What is timed

The [two-arm detector](echo/README.md) applies this calibration to a
single travelling unit. A second unit on another arm lets 0 read
one, two or three return intervals from its first receipt. On busy
openings a [three-phase reader](echo/PHASE.md) recovers the calibrated
interval on every side reached by its pulse.

The openings supply two or more units to each working station. No further
grant enters. Group consecutive incoming tickets in one book into an
intake. Since every station retains at least one unit, any intake forces
at least one payment at the next opportunity. The width is the number of
receipts in the intake, one to three. The first three issues after an
intake, or all if fewer, leave at that next opportunity. Count any further
issues when numbering the tickets but omit them from the timing graph.

The event being dated is completion of an intake. Match a payment by
sender, recipient and ordinal. Suppose the interval between the intake
preceding an issue and the intake receiving it is positive and repeatable
for each directed contact and pair of widths. Allow a different number
\(d_{ab}\) for each possibility, where \(a=(u,i)\) and \(b=(v,j)\)
specify station and width. A width at the receiver can affect the reading.
The assumption includes handling at both ends. It does not impose
equality of individual arrival dates inside an intake.

## 2a · What the clock calibration forces

For each of 160 ordinary whole-sphere settlements, form the graph on
intakes in each private group. A spanning tree in each component gives
paths between events. Each further edge closes a circuit. Signed delay
sums around every circuit vanish because the two paths date the same
event. Combine equations across openings under the stated repeatability
condition. [Input books](calibration.json.gz) · [Exact calculation](clocks.py)

| Listener | Other stations | Delay variables | Independent equations | First prefix reaching the bound |
|---|---|---:|---:|---:|
| 3 | 6, 9, 12, 15, 21, 23 | 108 | 87 | 97 |
| 11 | 13, 14, 17, 18, 29, 31 | 108 | 87 | 152 |
| 5 | 7, 8, 16, 19, 25, 27 | 108 | 87 | 146 |
| Joint check | all three groups and 0 | 378 | 312 | 152 |

Every solution has the form

\[
d_{ab}=\lambda+\phi_b-\phi_a.
\]

Indeed, sums of endpoint differences vanish on every circuit. So does
the signed number of edges. For this last fact one can give each intake
the index of the half-service that delivered it, for the proof only.
Each retained edge then advances once. The reader verifies the same
identity directly by adding one on forward edges and subtracting one on
reverse edges. It uses no service dates.

For \(V\) stations the contact graph expanded by three widths is connected.
All nine transitions on each directed contact are included. Endpoint
differences therefore span \(3V-1\) dimensions. A common shift of all
delays adds one more dimension since a reciprocal pair sums to twice the
shift. Thus the rank is at most the number of variables minus \(3V\).
Eliminating the observed circuit equations modulo two attains that upper
bound. Every independent minor so certified is also nonzero over the
reals. The displayed family exhausts the solutions. The first-prefix
column refers to this certificate. The combined check forces the same
scale on all groups if a common assignment exists. Taking all delays
equal to one always supplies an assignment on these records.

The reciprocal unit is \(2\lambda\). Along any path between intakes at
one station of the same width, the endpoint terms cancel. The reading
in reciprocal units is half the signed path length. It is integral by
the opposite lanes. No path means the group has no comparison from
these equalities.

## 2b · Predictions from separate groups

Use the first paired emission from 0 to a given pair of listeners as
the origin and every subsequent paired emission as a query. Station 0
identifies the two tickets from the same first group of issues following
its intake. Only their identities are needed. The first panel finishes
its readings before the [scorer](predict.py) opens the other panel.
Each side uses its own intervening records. This is a prediction of
another group's measurement after the run. No receiver credits or
intake widths from that group enter the first calculation.

On 256 fresh settlements, 34 of 768 pairs of listeners and preparations
had fewer than two paired emissions. The others gave 17,262 comparisons.

| Outcome | Comparisons |
|---|---:|
| At least one group lacked an internal path | 1,106 |
| Both paths present, at least one endpoint width changed | 5,584 |
| Both intervals closed, readings agreed | 10,572 |
| Both intervals closed, readings disagreed | 0 |

The closed counts for (3, 11), (3, 5) and (11, 5) were 3,510, 3,530
and 3,532. Receipt differences disagreed on 1,888 closed comparisons.
Intake differences disagreed on 26. At least one of the two intake
counts gave the common reading in every closed case. The example above is seed 31000,
stock three, ordinary priority, the first and thirteenth paired emissions.
Substituting the next paired emission on the second side changed the
answer on all 8,930 eligible closed comparisons. Comparisons can share
records and calibration events.

**Where the ambiguity returns.** In 20 of the closed cases the *identity*
of an incoming payer changes at fixed width. On 31001, stock two,
ordinary priority, compare the first two broadcasts to 3 and 5. At 3
the payers change from (0, 12) to (0, 6). At 5 they remain (0, 16).
Both read two returns. Starting with unit delays, shift only the dates at
3 with payers (0, 6) by half a transfer. Every delay remains positive
and the order and records persist. The reading at 3 becomes 2¼ returns
of the original unit. This is allowed if the delay can also depend on
the identities at the endpoints. A change of width alone gives the same
ambiguity for unequal widths within the original model.

The [five-source comparison](../../../../source_cone_geometry/arrivals/README.md)
builds a separate calibration on Level 3 using repeated full intakes.

## Replay

Run `python3 -IBS clocks.py` and `python3 -IBS predict.py` here. With NumPy
and a C compiler, `python3 -IB acquire.py` checks the native records in
both traversal orders against the scalar implementation. The reader
checks the SHA-256 digests of both decompressed archives.

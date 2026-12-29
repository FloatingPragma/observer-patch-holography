# Does the clock slow when the source changes?

**The three observers always recover the source change. Their inferred
clock rates depend on which payments they count.** The [clock in the
spacetime paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1837-L1864)
slows by 20% per accepted pair on the first test. The additional accepted
readings cancel that change exactly per laboratory appointment. On the
same receipts a change of question slows the clock, while a three-state
memory speeds it up.

These statements concern ensemble rates on level-indexed repair v0.1.
Within a single settlement, we can test the
instrument against independent return counts. The experiment leaves
physical proper time, gravity and the final law open.

## 1 · What is paid

On complete Level 0 give two units to every working register and
divide two more between 2 and 30. Write dose for the total at 2.
Stations 1, 7 and 13 are the three neighbours of 2. At each, end
the first observation with its first issue. The station has a spare
unit so this issue must occur. Count X when 2 has paid it by then.
Count Y when a second specified neighbour has done so. At 1, 7 and
13 this neighbour is 10, 8 and 22 respectively. Station 3 watches 6
and 12 as a control. [Plan and openings](PLAN.md) · [Measured
windows](windows.json.gz)

Over all 49,800 complete settlements, the number of the three observers
reporting X is exactly the dose minus one. The native rule spends the
surplus of 2 through distinct doors before these receivers issue.
Each receiver has the original ticket on the corresponding contact,
ordinal one. The [reader](read.py) checks its incoming side and
payload against the payer's book and checks every absent side too.
No controller stamp dates the payment.

## 2a · The two answers and a second bit

Keep an answer when exactly one of X and Y occurred. Read X as plus
and Y as minus. Keep only the first issues through door 0 or 1. This
door supplies the second bit. Independently uniform starting hands
are a preparation assumption. Under that assumption the bit is fair
and independent of the retained answer. The rule supplies the paid
records. The reader supplies the selection and counters.

Each group of 27 openings varies the hands at two payers and one
receiver. The observed joint counts below apply to **each** retained
door separately at each exposed station, at both receiving priorities.
The control always gives the first row.

| Dose | X alone | Y alone | Both | Neither | Admission per appointment | Plus given admission |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 2 | 1 | 4 | 8/27 | 1/2 |
| 3 | 4 | 1 | 2 | 2 | 10/27 | 4/5 |
| 4 | 6 | 0 | 3 | 0 | 12/27 | 1 |

Pair successive retained answers, adding the first and second bits
to separate tallies. Tick and clear when the answers differ or the
tallies agree. With plus probability p and independent fresh draws,
the [rate per pair](RATES.md) is \(\sqrt{2p(1-p)}\). Thus the first
switch gives a rate ratio 4/5. It also supplies 5/4 as many retained
answers per appointment. These factors cancel.

The following totals cover 16,384 fresh preparations per dose at each
of the three receivers. Sum the three separate counters after each
has run through its own stream. Each drops its final unmatched answer
if there is one. Receivers share a payer and doses share starting hands.
These are correlated finite counts. The ratios in the last column
follow from the exact experiment on independent openings.

| Count | Dose 2 | Dose 3 | Dose 4 | Limiting ratio 3 to 2 |
|---|---:|---:|---:|---:|
| Accepted answers | 14,481 | 18,350 | 21,985 | 5/4 |
| Ticks, unrestricted tallies | 5,071 | 5,125 | 158 | 1 |
| Distinct positions between unlike pairs | 5,098 | 5,114 | 257 | 1 |
| Ticks, difference modulo three | 5,120 | 5,370 | 3,659 | 343/332 |
| Ticks, question changed to whether either paid | 11,432 | 9,645 | 240 | \(\sqrt{7/10}\) |

Changing the question keeps all four arrival patterns when the door
supplies a bit. The plus probability changes from 5/9 to 7/9. In the
last dose the unrestricted counters have zero limiting rate. Their
finite readings can still be positive. Observer 3 records the same
4,929 accepted answers and 1,750 unrestricted ticks at every dose.
The counter needs fresh preparations for the rate proof. A change of
appointment frequency multiplies all tick rates per physical duration
by the same factor. It cannot remove the disagreement between these
instruments.

## 2b · One settlement

Read the same counters on the 256 [complete held
spheres](../../collective_current/flight_clocks/contact_clocks/widths/README.md).
Here each nonempty intake is an opportunity. Each of 3, 11 and 5
listens to its two neighbours other than 0. Read the tick count at
completion of the intake, before its next issue supplies a bit. The
counters start empty and run continuously through one receiver's
journal. A paid door advances cyclically. In 8,314 of 8,424 accepted
windows a previous issue already fixes the next door. The independence
from earlier records used on fresh preparations is lost.

In seed 31021, stock six, ordinary priority, 11 and 5 agree on
three broadcasts from 0. The return measurements use disjoint groups
of seven observers, with the repeatable contact and width delays of
the linked calibration. The two sides give the same return intervals.

| Ticket ordinal from 0 to each | 11's credit | 5's credit | Returns since first | Ticks at 5 |
|---|---:|---:|---:|---:|
| 2 | 6 | 6 | 0 | 0 |
| 34 | 101 | 101 | 32 | 0 |
| 51 | 144 | 144 | 50 | 4 |

An affine clock would put the middle reading at \(4(32/50)=64/25\)
ticks by interpolation of the two ends. For any proposed affine
clock, the spread of its three errors is at least 64/25. Even an
unknown initial phase and integer rounding into bins of width one
cannot explain this discrepancy.

The [comparison](within.py) groups broadcasts to two listeners by
the connected component and intake width at each end. Of 4,182 groups,
1,450 contain at least three dates. Give each side of each group
its own rate and origin. Of the 2,900 comparisons, 294 have a
discrepancy above one tick. With the alternative question 338 do.
Groups can reuse tickets. Under the return hypothesis, these
discrepancies exclude a steady affine clock whose rounding errors
all lie in an interval one tick wide. If each reading may err by
up to one tick in either direction, the same test requires a
discrepancy above two ticks. The example above clears that threshold.
Fluctuating clocks and changes of travel or processing time remain
possible. Calibration to a proper duration requires an independent
instrument on the same appointments.

## Replay

Run here with Python 3.10 or later. Acquisition also needs NumPy,
a C11 compiler and Linux.

~~~sh
python3 -IBS read.py
python3 -IBS memory.py
python3 -IBS within.py
python3 -IB acquire.py
~~~

[Acquisition](acquire.py) repeats every settlement in reverse traversal.
It also compares every output of the scalar implementation in 72 cases.
The archive stores the receiver windows, opening issue blocks of
the potential payers and a digest over the ordered native settlement
fingerprints. The [tests](../../../test_written_clock.py) check the
exact rates, finite measurements and largest discrepancies.

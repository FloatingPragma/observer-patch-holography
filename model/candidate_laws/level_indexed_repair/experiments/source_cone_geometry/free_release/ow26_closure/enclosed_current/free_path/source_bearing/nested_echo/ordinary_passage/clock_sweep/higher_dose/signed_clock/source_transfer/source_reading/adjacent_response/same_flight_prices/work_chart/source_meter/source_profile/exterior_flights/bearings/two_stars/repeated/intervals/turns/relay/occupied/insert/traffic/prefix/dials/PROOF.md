# Why the two readings suffice

**2a and 2b · [Two dials at 104](README.md).** Keep the U51
opening and the alternating service of level-indexed repair v0.1.
Allow nonnegative integer grants at 52 and 54 before any of their
visits. Hold every other preparation and priority fixed. For any
finite programme of these grants, the two readings at 104 imply
the reported order and intervening payment at 180.

## What makes the difference

At U51 both buyers hold three units. They can pay two doors or,
with more funding, all three. Write X for a full first visit at
52 and Y for a full first visit at 54. On 54's third visit write Z
for payment to 81. Write W for a full third visit **and** Y = 1.
Each letter is zero or one.

At 54 the first door is 2. The second visit fills all three
doors. At the third visit 54 can pay at least one door. If Y = 1
the third visit begins at door 2 leading to 81. Otherwise it
begins at door 1 and needs a second payment to reach 81. Thus
W ≤ Y ≤ Z. The four possible triples (Y,Z,W) are 000, 010, 110
and 111. These cases are used to prove the relation. The reader
at 104 sees neither buyer's funding instructions.

For each of those four cases and each X, the following limits
coincide in the [integer calculation](bounds.py).

| Payment by 104 to 141 | 104's credit | Last reported credit of 79 |
|---|---:|---:|
| 29 | 87 + Y | 106 + 4Y |
| 30 | 90 + Z − W | 113 + X − 3W |

The change of one full turn in the last column drops out. Hence
P = 1 + X − Y and L = 3 + Z − W − Y. The result uses the
three-sector dial and an actual count of receipts between two
identified events. Neither input uses a common date.

## Bounding every continuation

Index half-services from zero at the cut for this calculation
on the law. Each step uses the paying lane and then the receiving
lane of the [reference rule](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../SPEC.md).
Let N be cumulative issues since the cut at one station. For a
door d turns ahead of the initial hand, with d from zero to two,
the number of new payments through it is

\[
  C_d(N)=\left\lfloor (N+2-d)/3\right\rfloor.
\]

This is increasing in the weak sense. Add the three incoming
counts to the opening surplus above one unit and the cumulative
grants. Call the sum B. At a paying visit the updated N is

\[
  N'=\min(N+3,\max(0,B)).
\]

Indeed the available surplus at that visit is B − N. Previously
issued units stay counted. The upper and lower totals therefore
propagate by integer arithmetic. For 52 after the first visit
use no further grants for the lower limit and fill every visit
for the upper. At 54, even the lower limit fills visit two. With
no carried or further grant one unit is free to pay at visit
three. Condition its count on (Y,Z,W) as follows.

| Triple | Least issues at visit three | Most |
|---|---:|---:|
| 000 | 1 | 1 |
| 010 | 2 | 3 |
| 110 | 1 | 2 |
| 111 | 3 | 3 |

For the lower limit fund just the required issues. Any surplus
left by a larger purchase can only increase later cumulative
counts. For the upper limit fill every subsequent visit. This
covers grants carried from earlier visits and choices based on
earlier records.

For a report to advance, a payment must carry it. A payment is
certain when the lower count on a door after the step exceeds
its upper count before the step. It is possible only when the
upper count after exceeds the lower count before. Take the
maximum of the old lower report and the lower reports on certain
payments. For the upper limit include all potentially paying
senders. At 79 use its own credit. Induction encloses every
latest report. The opening includes the laboratory's accumulated
reports for this bound. The [forecast](read.py) uses only 104's
received reports and its own journal.

The proof needs fourteen steps. Information travels at most one
edge per step, so the calculation discards one outer ring after
each step. It includes a further ring to identify the incoming
doors. Both limits put issue 29 at step 4 and issue 30 at
step 8 − 2W. The cumulative incoming ticket numbers at 180 are

| After step | From 141 | From 227 | From 223 |
|---|---:|---:|---:|
| 7 | 21 + W | 7 | 10 |
| 9 | 22 | 7 | 10 |
| 11 | 22 + Y | 7 + XZ | 10 |
| 13 | 23 | 8 | 10 |

Thus 141 pays its 23rd ticket early if Y = 1. The eighth ticket
from 227 arrives early if XZ = 1. Here early means at step 11
instead of 13 in the proof. The counts at 180 have reached 39
by step 9. With one unit at the cut, no grants and at most
three arrivals in each receiving visit, 180 pays exactly the
size of each intake at the following visit. A single early
ticket therefore gives one intervening issue. When both tickets
come together, priority puts 141 first.

In the [reading table](README.md) use sign −1 when 141 arrives
one visit earlier, +1 when 227 does and zero for a group. The sign is

\[
  XZ-Y=(X-Y)Z=\min(P-1,\mathbf{1}_{L>3}).
\]

For P = 0, Y forces Z. For P = 1 both buyers give the same
first answer. For P = 2, Y and W vanish and L exceeds three
exactly when Z = 1. This proves the claimed implication. Repair
order supplies no unit of elapsed time.

## What the tests can exclude

The [native replay](acquire.py) branches on the affordable number
of issues at each buyer, through 180's credit 41. Any amount
above that needed for three issues can be admitted on a later
visit without changing the present issues or the relayed counts.
Inductively each sequence has a representative using only the
smallest grants at each visit. The buyers' own grant histories
can differ. No forecast reads them. There are 24 representatives
of six visit pairs and 128 of seven. Replay each from the source
with exactly its required budget and continue to settlement.
The integer bounds give a separate check covering all later
purchases.

The comparison was developed on these preparations. Using P
alone to choose among the three outcomes fails on the 16
representatives with P = 2 and L = 3. Using L alone also leaves
ties. Removing the foreign counts from 104's prefix leaves four
different histories, three with conflicting outcomes. The full
series of foreign reports, including its length, separates the
outcomes on this set. The result makes no claim that the pair of
differences is the only possible reader.

As a control, try to predict the next pair at 192. On the four
unit-budget examples a credit of 87 at 104's 29th issue gives
doors 7 then 0 at credits 24 and 25 with two issues between.
A credit of 88 gives doors 0 then 7 with none. This comparison
fails on 69 of the 152 representatives when the grants stop
with the listed sequence. Six of the eight distinct complete
prefixes at 104 through issue 30 admit both answers at 192.

## What one more buyer changes

Give each of 52 and 54 one unit just before its second visit.
Give one more unit at the cut to a single station. Keep the
budget and all other instructions fixed. Each [control](acquire.py)
gives P = 1 and L = 4, for which the original rule predicts a
group. All three answers occur.

| Extra unit at | Credit 40 at 180 | Intervening issues | Credit 41 |
|---|---|---:|---|
| 7 | 141 | 0 | 227 |
| 48 | 141 | 1 | 227 |
| 81 | 227 | 1 | 141 |

At 48 the rest of 104's journal differs. Compare 7 with 81.
Even pooling the following five records gives identical inputs
to any prediction rule in these two cases.

* 104 through its 30th payment to 141
* 79 through credit 113, the latest count reported to 104 there
* 141 through its 23rd payment to 180
* 227 through its eighth payment to 180
* 180 up to but excluding credit 40

The [reader](read.py) checks equality of the complete prefixes.
This pooling is an information bound. It grants the reader all
five inputs without requiring their delivery to one observer.
It gives the same estimate for 141's arrival credit in both
cases. The answers are 40 and 41. By the triangle inequality
the largest absolute error is at least half a receipt, attained
by the common estimate 40.5. An integer estimate must miss by
at least one receipt. This bound uses 180's own count. It
applies even to a nonlinear rule on these inputs. It leaves
open what an additional report about the path could predict.

## Why a fixed clock transfer fails

Return to the original two buyers. Give 54 one extra unit on
its third visit and either zero or one extra unit to 52 on its
first. The journals at 141 and 227 agree across copies through
both launches. The journal at 180 agrees until credit 40.
Suppose dates depend on each observer's journal so far, preserve
receipt order and advance strictly between receipts separated
by an issue. Allow each link and copy its own affine relation
from issue dates to receipt dates.

On 141's tickets 20 and 21 the common receipt dates differ.
On 227's tickets 6 and 7 they also differ. Equal issue dates
within either pair would fail immediately. Otherwise each pair
fixes its link's affine relation identically on the two copies.
The two target dates must then repeat. But the first copy puts
141 no later than 227, allowing a tie in a group. The second
puts 227 strictly earlier. This rules out that joint clock and
transfer assumption on these journals. Different reports at
the senders or a change in transfer after calibration can
evade it.

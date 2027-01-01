# Observer 215 reads a second signal

**2a and 2b · Level-indexed repair v0.1 · Bounded Level 202, q97, seed
1477 at25.** Between receipts 9 and 10 the latest report from 71
at 215 rises **from 57 to 59** on buyer 178. It **stays at 57** on
buyer 174. Both use the same local doors. The result requires an
extra unit bought at 260. Removing that purchase leaves the report
at 57 in both cases. Proper time and the final law remain open.

The [uninterrupted release](FREE.md) now produces the second
signal with only opening purchases. A reference-only control
shows why the first payer matters too.

## What was measured?

Use [the same single purchases](../README.md) on separate copies.
On the active copy buy a second unit at 260 when it first receives
a payment in this trial. It has just heard from 215. It pays 215
and 213 together. Let ordinary service settle. On the other copy
omit the extra purchase.

[The first plan](PLAN.md) used the route explored with reporter 25.
The native second counter requires an odd address. Placement 100
failed at initialization, before any readings. We retained its
prediction for reconstruction and [registered 71](PLAN.md#instrument-correction-before-acquisition)
before measurement. In the [second test](TRANSFER.md) another copy
uses 143 without the second grant. Each run has just one second
counter. Here are the readings at 215.

| Buyers | Payments in the unassisted interval | Latest from 143 at 9, passive | Latest from 71 at 10, active | Who met at 135? |
|---|---:|---:|---:|---|
| 264, 319 | 2 | 22 | 57 | Return already over |
| 219 | 4 | 22 | 57 | Return already over |
| 174 | 12 | 22 | 57 | 170 precedes 100 |
| 143 | 14 | 21 | 57 | 170 precedes 100 |
| 178, 225 | 18 | 18 | 59 | 100 with 170 |
| 102, 104, 106, 137, 139, 73 | 18 | 18 | 59 | 100 with 170 |
| 50, 77 | 20 | 12 | 59 | 100 with 174 before 170 |

The latest from 71 at 9 is always 57. On every unassisted copy
with 71 it stays there at 10. The count from 0 is 156 throughout
receipts 8 to 10. The six local operations at 215 always read
**030204000501** in hex. Matching contacts by ordinal also reconstructs
the proposed column from 100. It rises from 42 to 43 exactly on the
active cases with a rise from 71. This last column is calculated
from the shared books.

The first seven buyers occupy the first five rows. The last eight
were reserved after inspecting their unassisted paths. A passive
reading below 21 from 143 predicted a rise on the matched active
copy in all eight. Always predicting a rise scores equally well on
those eight. The stronger check was the **different meeting** on
50 and 77. All of these results hold separately on retention,
withdrawal and replacement, and under both traversals. Repetitions
share the opening.

## What makes the evidence reach 215?

The extra issue follows this sequence of payments.

    260 213 168 133 98 69 96 71 96 69 44 27 46 71 100 135

At 71 the receipts from 96 and 46 move its own count through 58
and 59. The issue to 100 carries 59. For the four initial buyers
178, 225, 174 and 143, the other route starts from 260 via 215.
It reaches 135 from 174, goes to 170 and returns to 135. The
two routes share only 260 and 135 up to that comparison.

* On 178 and 225, 135 receives from 100 and 170 together, then
  issues to 174 and 100. The issue to 174 carries the new report.
* On 174 and 143, 135 receives from 170 and pays 174 **before**
  learning the new report from 100.
* In both cases the report leaving for 174 reaches 215 via 219
  and 264. At 215 this is receipt 10.

On 50 and 77 the pair of receipts at 135 comes instead from 100
and 174. The two issues to 170 and 174 precede the reply from 170.
The test therefore catches the apparatus shortening the chain of
dependencies despite the identical six operations at 215. These two
cases cannot certify an undisturbed return through 170.

## Which calibration fails?

Take 178 and 174. At each interior reader on the reference route the
local payment prefix through its last required issue agrees. Both
registered columns at each receipt in that prefix agree too. The
same check holds at the split, at 135 through its first issue to
170 and at 170 through the reply. The [reader](read.py) checks this
also across 143 and 225. This limits which changes in a timing
account can be explained by those inputs.

Suppose the delay from the launch at 260 to registration from 100
at 135 transfers across the two trials, including any fixed split
and door offsets. Call it $R$. Write $P_b$ for the corresponding
delay through 215 to registration from 170. Date a joint intake once
and distinct intakes in strict order. The records require

$$P_{174}<R=P_{178}.$$

This sign uses no equality of individual step durations. If each
intake is instead a time window, use a common deterministic cutoff
for whether the report reaches the issue to 174. The two outcomes
still require different inputs to that cutoff. A moving cutoff can
explain the readings without that inference.

For the link to the **unassisted** intervals $E_b$ at 215, require
$E_b-P_b$ to be the same on the two buyers. For example, transfer
each directed turn cost to the assisted probe up to the comparison,
with a fixed first flight and fixed endpoint corrections. The
unassisted tails from 170 through 135, 174, 219 and 264 to 215
are identical. Subtracting the common first flight and adding the
common tail then gives that requirement. Under these premises
$E_{178}>E_{174}$. This excludes the [equal totals at 46](../README.md)
on that pair with transferred turn costs. The comparison needs
neither a fastest trip nor the 513 earlier equalities. It does
not measure the magnitude of the difference.

**A counterexample if transfer fails.** Price each turn at one
unit on the assisted copies. The reference takes 15 payments,
the return from 170 takes 15 on 178 and nine on 174. On the
unassisted copies increase only the price of the turn from 219
through 174 to 135 by six. That turn occurs once on the shorter
interval and never on the longer one. Both then cost 18 and both
unassisted totals at 46 cost 48. Such a preparation-dependent price
leaves the tested orders and columns unchanged. A clock standard
independent of the extra traffic remains necessary. The pilot itself
also visits 46. Its next receipt need not close the original journey.

## Replay

Run **python -IBS read.py** here for the three archived panels,
the independent contact reconstruction and the controls. Run
**python -IB acquire.py** with the native prerequisites of the
[parent experiment](../README.md) to reproduce them. The program
checks each opening against the earlier books and compares the
tickets, words and native readings in both traversals. The branch
comparison uses only the paid contact sequences after the
locally triggered purchase.

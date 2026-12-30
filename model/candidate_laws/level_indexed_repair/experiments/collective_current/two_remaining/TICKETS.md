# Which ticket was it?

**Two groups found 1,625 withheld tickets in 2,781 comparisons.**
They made no wrong calls. They needed a repeatability assumption
to read elapsed intervals. A second reader using the order and
grouping of payments alone located 2,755 tickets. The success of
ticket matching cannot establish a physical clock.

This tests level-indexed repair v0.1. The final law remains open.
[Plan](TICKET_PLAN.md) · [Books](tickets.json.gz) ·
[Acquisition](ticket_books.py) · [Calibration](ticket_delays.py) ·
[Search](ticket_search.py) · [Can the dial run by itself?](DIAL.md)

## 2a · A change of payer at 67

On the [return at 67](CLOCK.md), both endpoints were intakes of
two payments. Allow a separate positive delay on each directed
contact for **each combination of intake widths at its two ends**.
This removes the earlier restriction to additive width corrections.
The earlier interval at 67 still fixes the unit, and the later
interval still measures 82 units. This calculation uses the whole
Level 1 settlement at seed 2942, including the return itself.

Now allow the delay to depend on **exactly who paid** at each end.
At 67 the payers changed from (106, 76) to (106, 70). Give all
intakes at 67 with the second list an extra quarter of a transfer
in a description starting with unit delays. The affected delays
change by the difference of the endpoint shifts. They are positive,
still repeat by payer lists and preserve local order. This changes
the late interval from 82 to 82⅛ reciprocal units. Apply the same
shift on all calibration runs. The early interval stays fixed.

### Ask the neighbours

Station 106 received from 67 and paid back into the two meetings.
Stations 70 and 76 received the two dispatches after those meetings.
At each of the three witnesses, 67 alone paid on both occasions.
Calibrate on five other complete Level 1 settlements with seeds
2966 to 2982 in steps of four. Require each directed delay for a
given pair of payer lists to repeat across these and the test run.
No origins of time are shared. The number of training runs was
chosen after looking at coverage of 2942.

| Observer | Completion credits | Widths on 2942 alone | Payer lists with separate calibration |
| --- | --- | ---: | ---: |
| 67 | 3 to 6 | 1 | 1 |
| 67 | 510 to 513 | 82 | Payers changed |
| 70 | 534 to 537 | 82 | 82 |
| 76 | 510 to 513 | 82 | 82 |
| 106 | 477 to 480 | 82 | 82 |
| 76 | 426 to 429 | 3 | 3 |
| 76 | 513 to 516 | No certificate | 171 |

At 76 the three intervals in this table all give the same seven
bytes `fd f9 fc fa fb f8 fd` from the starting intake to the final
receipt, including the payloads. The same short journal word
can cover 3, 82 or 171 returns. Earlier entries and the credits
themselves distinguish the occurrences. Conversely, 384 to 388
and 426 to 429 at 76 both take three returns. Each interval
starts on sector zero of the supplied dial. One ends on sector
one, the other on zero. A sector and a return count alone cannot
determine the new sector.

## 2b · Locating a delivery without its ordinal

Use eight separate settlements, seeds 2986 through 3014 in steps
of four. The opening settings match the calibration runs. All
use placement one, stock four and reverse priority. Reversing
traversal reproduced every book. The scalar service also agreed.

For each pair of neighbours, divide the workers other than 67
by the shorter contact route to a listener with 67 removed. The
lower address wins a tie. Station 67 pairs tickets among its
first three issues after each intake. Use the first dispatch to
both listeners for each sender payer list as an anchor. Supply
both anchor ordinals. Then give the first panel only its own
later ticket number for another such dispatch. The second panel
gets an interval estimate and its own anchor, with no target
ordinal. It searches **all** its later tickets from 67.

Require the same payer list as at the anchor on each listener and
a calibrated path joining the local endpoints. On each outward
wire the delay repeats, so the two measured intervals agree. The
receiving order is strict. At most one eligible ticket has the
predicted interval. The promise about the sender and the anchor
association are supplied. The receiver checks the local conditions
on its candidates. The scorer opens the actual pairing last.

| Result | Comparisons |
| --- | ---: |
| First listener changed payers | 607 |
| Second listener changed payers after a first prediction | 548 |
| Second listener lacked a path | 1 |
| Located by 70 and 76 | 619 |
| Located by 70 and 106 | 526 |
| Located by 76 and 106 | 480 |

In all 1,625 matches the second reader had at least two connected
candidates with the right payer list. There were no false matches
in the remaining cases. This last result is empirical. On the
1,625 matches, looking for the same credit increment gave 882
correct answers, 631 abstentions and 112 wrong answers. On seed
2986, starting on tickets 33 and 33 at 70 and 76, query 68 at 70
gave 37 returns and 109 credits. Ticket 69 at 76 gave the same
37 returns in 106 credits. The credit rule selected ticket 70.

### How much does contact order already explain?

After scoring, keep the same panels and anchors. On every immediate
transfer add one going forward and subtract one going back. This
integer labels the relative position of intakes within a connected
component. In the alternating service each retained issue advances
one such step. This fact proves consistency. The reader uses only
the matched issues and receipts. These integers have no time unit.

At a given listener successive intakes advance at least two steps.
Divide by two locally. For a disconnected intake k and connected
intake j at position x, the bound is x + k − j, a lower bound if
j precedes k and an upper bound otherwise. Intersect the bounds
from the anchor component. The correct ticket must have an interval
overlapping the other panel's interval because the dispatches are
paired. A single candidate survived in 2,755 comparisons. All were
correct. In 26 comparisons this rule left multiple candidates.
Using the same wire ordinal scored 2,171 and copying the ordinal
increment scored 2,241. The [order bit](../flight_clocks/contact_clocks/README.md)
would give a further comparison if disclosed. It was withheld.

The order control uses all immediate payments and can cross changes
of payer. Its score measures a different question from the number
of intervals with a physical interpretation. Comparisons reuse
anchors and books. They are not independent samples.

## Why the delay calculation works

Number tickets on each wire, including initial issues. Match the
payloads at both ends. Date an intake at completion and retain
only the [immediate issues](CLOCK.md) for delay equations. An
endpoint type comprises the station and either its intake width
or its payer list. Let H be the signed contact count above, with
an arbitrary zero in each component. For an edge from intake i of
type a to intake j of type b write

$$
 T_j-T_i=d_{ab},\qquad H_j-H_i=1.
$$

Choose a measured outward and return pair (67 to 70 and back).
Call half its total delay λ. Use a spanning tree on endpoint
types containing the outward edge. Choose offsets b(a) recursively
so that the tree delays equal λ plus the change of offset. The
return edge then has this form too. This is a choice of coordinates
for any solution. It imposes no relations between other delays.

Define the residual for intake i as
$R_i=T_i-\lambda H_i-b(a)$.
On each directed type the difference of residuals is constant.
It is zero on the chosen tree and return. Join those endpoints.
For repeated occurrences of a type, equal starting residuals force
equal ending residuals and conversely. A single occurrence with
equal residuals fixes zero difference on all occurrences. Repeat
until no further joins follow. Every step is an equality valid in
every solution. Failure to join gives no exclusion.

Within one run compare two intakes of the same type with equal
residuals. Their interval in reciprocal units is half their signed
count difference. For separate test runs retain only the directed
types proved to have zero residual difference on the calibration
books. Paths using these types certify the same formula. Calibration
on 197,046 intakes with 1,082 endpoint types certified 12,220 of
12,229 observed directed types in the chosen coordinates. Equal
positive delays always give one witness. The repetitions are a
hypothesis about the candidate dates, beyond the contact matches.

## Replay

Run here with Python 3.11 or later. Native acquisition also requires
NumPy and a C compiler.

```sh
python -IBS ticket_delays.py
python -IBS ticket_search.py
python -IB ticket_books.py
```

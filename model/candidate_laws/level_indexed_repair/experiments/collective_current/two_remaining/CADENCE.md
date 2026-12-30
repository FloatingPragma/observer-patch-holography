# Six readers can recover missed appointments

**In 3,281 new tests the six stations located every delivery
with the tested contact hidden in both directions.** Counting
local intakes alone would have misplaced 43. The agreement
concerns which payments arrived together. Proper time remains
open.

Level-indexed repair v0.1. The final law remains open.
[Local test](CADENCE_PLAN.md) · [Second test](BYPASS_PLAN.md) ·
[Acquisition](cadence_run.py) · [Local reader](cadence.py) ·
[Six books](bypass.py)

## 2a · Four tickets that rule out a clock

Take two neighbours on the [two-arm passage](JOINT.md), X
at 123594 and A at 123599. On the ordinary opening 83405,
each knows its incoming payments by sender and its outgoing
payments by recipient. Number each direction separately from
one. Group consecutive receipts with no issue between them
into an intake. Date its completion, before any of the issues
it funds.

| Direction | Ticket | Last intake credit before dispatch | Intake credit on receipt |
| --- | ---: | ---: | ---: |
| X to A | 24 | 70 | 75 |
| X to A | 27 | 79 | 84 |
| A to X | 14 | 40 | 37 |
| A to X | 41 | 119 | 111 |

The final entry at X is the single receipt at which the two
branches split. Try to give X and A comparable dates, with an
arbitrary origin at each station and its own fixed positive
increment for each of its three payers. Allow any nonnegative
waiting and travel times. On every line the sending date must
be at most the receiving date.

Sum the four left dates and subtract the four right dates.
Both origins drop out. At X the two outgoing rows have total
cumulative payer counts (58, 55, 36) and the two incoming rows
(58, 55, 35), in door order 123611, 123599, 123637. At A the
two totals are both (51, 60, 48). The difference is exactly
one positive tick at X from 123637. It had to be nonpositive.
Even giving every incoming contact its own price fails. On
fresh seed 83502 the same obstruction occurs with tickets
19 and 32 going out and 22 and 32 coming back.

For a simpler check use tickets 27 and 32 from A and 27 from X
on 83405. Six credits at X from 73 to 79 fit inside six at A
from 78 to 84. Then eight at A from 84 to 92 fit inside seven
at X from 79 to 86. No fixed positive rate ratio works.
This excludes a class of common dates on these records.
Clocks with variable relative rates remain possible.

## 2a · Counting intakes

Use X, A, 123596, 123609, 123614 and 123611 in ring order.
On each directed contact use the first payment immediately
following an intake to learn the difference between the two
intake numbers. Advance the receiver by as many intakes as
the sender advances after that. The credit control advances
it by the sender's change in credits and takes the first
intake reaching that number.

On the original 83405 window all 549 later payments matched
the intake prediction. The credit control missed 332. On the
[branch comparisons](CROSSING.md), using their own six readers,
the same intake rule matched 8,126 later payments. Most of
those records precede the grants. We count repeated records
on the copies separately. The credit control missed 1,394.

The [first fresh readings](cadence.json.gz) broke the intake
prediction. On seed 83501 at 123599 one fewer intake was
recorded than at the other five stations. On 83502 at X there
were two fewer by the end of the window. No receipt appears
in an empty interval. Offsets learned at the beginning still
fit together around the ring, yet 28 and 13 later deliveries
respectively moved out of their predicted blocks.

## 2b · Using the other five contacts

Withhold all matches in both directions on one contact. Supply
only the number of ordered intakes in each book and the other
five contacts' immediate payment matches. For a test payment
give its sending station and sending intake, and ask which
intake at its neighbour received it. This is reconstruction
from completed records. It can use later entries. The reader
receives no dates, sides, widths or ordinal of the missing
ticket.

Assign integer comparison numbers to intake completions.
A payment immediately following one intake advances by one
to the receiving intake. Consecutive intakes at one station
advance by at least two. These constraints have a witness
under [ordinary service](../../../DETAILS.md#05--one-ordinary-service-step).
Every intake gives its recipient at least one issue on the
next visit. Up to the first three issues before another
intake take place on that visit. A station can receive only
on alternate half-services. The service order proves that
the true answer is included. The calculation uses only
the reported matches and local order.

Follow the retained matches forward by one and backward by
one. Each connected group now has a fixed difference between
any two of its entries. Write each comparison number as
$H_a+g$ with one unknown shift per group. If two successive
entries at one station have numbers $H_a+g$ and $H_b+h$,
then $H_b-H_a$ is at least $2+g-h$. Add these bounds along
paths and keep the strongest lower bound $L(a,b)$, with
no bound for an unreachable group. A proposed delivery from
the first group at offset $g$ to the second at offset $h$
is possible in these constraints precisely when

$$
L(a,b) \le g+1-h \le -L(b,a).
$$

Indeed the proposed equality adds two opposite bounds.
The inequalities exclude every new positive cycle. With
no positive cycle, longest paths from an extra origin linked
by zero to all groups give integer shifts satisfying every
bound. Other details of service could restrict the answers
further.

## Two batches

The first batch suggested the correction. We froze it before
opening the [second batch](bypass.json.gz). Each batch uses
72 first tickets as local anchors and leaves out 36 opening
payments with no preceding intake. The pooled reader does
not need those anchors. The score below uses the same later
payments for every reader.

| Seeds | Later payments | Credit misses | Local intake misses | Unique pooled answers | Wrong | Ties |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 83501–83506 | 3,271 | 2,068 | 41 | 3,269 | 0 | 2 |
| 83507–83512 | 3,281 | 2,046 | 43 | 3,281 | 0 | 0 |

All 84 local intake misses had a unique correct answer.
Both ties on 83506 were between intakes 52 and 53 on the
contact between 123614 and 123611. As a control, retain just
precedence on the five contacts and the local orders. For
each individual query neither of the final two receiving
intakes is forced to precede its sender. Either can follow
it. This weaker comparison never gives a unique answer.

These exact finite counts include overlapping records. They
test how much of a missing comparison the other records fix.
They give no statistical error rate for a new sphere.

**What is still free?** Give each step one unit of duration.
Alternatively add a quarter unit to the date of each short
intake and leave full intakes alone. Every transfer still
goes forward and all comparison numbers and answers stay
the same. An independent duration measurement must distinguish
such alternatives before the count can set a rest frequency.

## Replay

Run `python -IBS cadence.py` and `python -IBS bypass.py` here
with Python 3.11 or later. Each checks its uncompressed archive
against the digest in the local reader. With NumPy and a C
compiler run `python -IB cadence_run.py` for both batches.
We kept 106 half-services on the same stock-four placement
as the [branch openings](CROSSING.md). Every register is within
three contacts of the centre. Both exteriors settled and gave
identical retained records. The same locality proof applies
since $106+3<110$. It covers matching hands from Level 9 through
202. It cannot decide what appears only over larger regions.

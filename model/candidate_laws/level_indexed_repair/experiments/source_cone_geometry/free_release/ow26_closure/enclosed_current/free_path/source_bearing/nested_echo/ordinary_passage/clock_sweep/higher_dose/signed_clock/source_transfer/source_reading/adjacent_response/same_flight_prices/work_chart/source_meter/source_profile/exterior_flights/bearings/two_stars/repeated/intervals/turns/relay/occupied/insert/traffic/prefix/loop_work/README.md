# Can 16 tell how long 29 took to reply?

**2b · Level-indexed repair v0.1, bounded Level 202, q97, seed 1477.** Observer 16 sends the
same payment and receives the same report two receipts later.
Its entire journal through the end of that intake agrees across
two trials. Yet 29 records **one more receipt** between getting
the payment and replying in just one trial. Comparing their books
settles the difference in counts. Turning it into a duration
still depends on the clock calibration.

## The two records

Start with the [third recipient experiment](../THIRD.md). Uj is
the closing receipt from 33 in group j at 16. In each of the two
short preparations (3,3,0,0,0 and 4,0,1,0,1) use Early and Late.
Give 52 one unit after U51 and 54 one after U52. At U57 give
14 and 48 one unit each, independently postponing either grant
until after U58. These grants let 14 pay just before 16 or 48
pay just after it in 29's intake. The [predictions](EARLIER.md)
use the previously read preparation and order of the doors.

| Paid at U57 | Payers that 29 records in order | 29 receives 16 at tick | 29 replies at tick | Report read at 16 |
|---|---|---:|---:|---:|
| Neither | 16 | 240 | 240 | 240 |
| 48 | 16, 48 | 240 | 241 | 241 |
| 14 | 14, 16 | 241 | 241 | 241 |
| Both | 14, 16, 48 | 241 | 242 | 242 |

The final physical law is still open. These are local credit ticks. Several operations can share a
tick. In all 16 cases, the 86th payment out of door 0 at 16
carries 256 Late or 257 Early. The 92nd issue from door 1 at
29 reaches 16 at 258 or 259 respectively. The two middle rows
agree throughout 16's journal through U58. At 29 all four books
agree through the preceding group. Both sender enumerations
reproduce the results. The two sources give identical copies.

Suppose repeated local records give the same elapsed time at 16.
Subtract the outward and return travel from that round trip.
If their sum stays fixed, the time from receipt to reply at 29
must agree in the middle rows. A fixed positive time per actual
receipt and a common delay after the final receipt cannot do
this. A zero count alone says nothing about whether the reply
was immediate.

There is also a one-way test. Match 16's previous payment on the
same door, number 85. From 85 to 86, 16 advances three credits
in both cases. Observer 29 advances from 238 to 240 or 241.
Price each actual receipt at 29 at h and keep the issue interval
and flight fixed. Then the change in recording delay from 85 to
86 must differ by h between trials. Thus the four delays span
at least h/2, or h if the earlier delay agrees. This uses only
differences on each book.

## A timing account that survives

Keep the [four local schedules](../issue_pair/RECEIVER.md),
including an empty slot for a silent payer. On that proposal
29 dates the payment at offset 4 + τ and the issue at 9 within
its own group, with τ = 1/1536. The difference **5 − τ** is
the same in both cases. The [order check](slots.py) retains
every flight cost and spacing from the earlier test. It passes
through clearance on **304,232** matched deliveries in the
eight settings, including 576 triples of issues at 18.
The settings share prefixes. This checks the consistency of a
proposed conversion between observers. No observer measures a
slot length independently here.

The final work bills agree at every fixed purchase size across
these four schedules with the same budgets. At six extra units
the buyers 16 and 29 give extra issues (22,16) and (16,22) at
those two homes. Their squared work length is 12/18. It cannot
distinguish the middle rows either.

## Can final work supply the missing ruler?

On the [separate U52 copies](PLAN.md) we measured how many
additional payments a fixed purchase causes at each end of six
links. We compared the resulting lengths with three gaps between
receipts and two round trips. **No fixed positive integer
purchase** gives a common travel scale across both continuations
with stable additive delays at the endpoints and the proposed
receipt prices. The nominal receipt gap is one twelfth of the
group period. The two corrections give a signed sum of 1 − 1/1536
in a period of 12. A different gap sum changes the necessary
inequality.
[The proof and sensitivity bounds](BOUND.md) allow the clock
origins to differ. Four units alone survive the first inequality.
Two checks exclude four.

* On the original continuation, the proposed intervals at 18
  and 7 leave too little time for their round trip.
* Even without these two extra intervals, a [later grant to 7](FOUR.md)
  leaves the earlier six operation lists unchanged and reverses
  the sign of the work comparison.

[A test without clock prices](LATER.md) checks just the return
from 7. For each purchase of 1 to 4,095 units, some later grant
of at most seven times that size changes the earlier work
estimate. Taking the large-purchase limit removes the variation
but also removes all dependence on the source funding.

The six-link incompatibility concerns the proposed gaps and the use of
**final** work as an earlier length. A different local duration
or a work reading available before the grant remains possible.
A useful next measurement would price 7's receipt-to-reply
interval on the same records independently of the door schedule.
Neither a physical propagation speed nor a gravitational delay
has been established.

[A measurement before clearance](local/README.md) now predicts
the next payer at 16 and a return at 75. An extra payment
at 104 lets 75 read two independent choices from that answer.

## Reproduce the comparisons

In the reference law's Python environment, with NumPy and
assertions enabled, run the following here.

```
python3 -IB read.py
python3 -IB slots.py
python3 -IB work.py
python3 -IB test_loop_work.py
```

The [record reader](read.py) checks the three archives by digest.
The [work calculation](work.py) uses the bounded opening. To
repeat native acquisition and compare to the archives, run
`python3 -IB acquire.py`, `python3 -IB priority.py` and
`python3 -IB four.py`. They replay both sender enumerations.

* [U52 payments](payments.json.gz) include reports at 29, the
  purchased books and the cleared stock and next door used to
  count further purchases. [Acquisition](acquire.py) passively
  registers 16 and 29 by relabelling whole homes and checks the
  ordinary books through clearance. On all 16 settings the
  payment after U53 reaches 29 at tick 230 carrying the predicted
  244 Late or 245 Early.
* [U57 books](earlier.json.gz) contain the two registered journals
  through the comparison, the ordinary operation lists through
  clearance and the six-unit bills. [Acquisition](priority.py).
* [Four-unit books](four.json.gz) contain the two blank prefixes
  and each continuation from U52. [Acquisition](four.py).

The operation codes 0 to 2 are issues by door. Codes 3 to 5
are receipts by payer position. Match each directed payment by
ordinal. The preparation cuts tell the laboratory when to pay.
Neither cut numbers nor the service order supply elapsed time.

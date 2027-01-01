# The same payment at tick 111 carries two possible reports

**2a and 2b · Bounded Level 202, seed 1477, q97.** At observer
79's tick **111**, the 46th payment from 52 since the preparation
cut carries **171 or 173**. In each matched pair the whole preceding
journal at 79 agrees. Even at this receipt the sole difference is
the latest count from 52. All [16 forecasts](THIRD_PLAN.md)
passed. They repeat the two answers under controls.

## What 79 can learn at that receipt

After the closing receipt U51 at 16, pay 52 one extra unit
immediately or at U52. Independently do the same for 54.
Take both short sources, Early and Late. Register 52 and 79
on a passive copy by relabelling whole homes. Both sender
orders give the same records. The [native acquisition](third_capture.py)
checks the operation words and balances against ordinary copies
through settlement.

| 52 receives the unit | At 79, local ticks | Counts from 52 | 52's two issue operations after the cut | Runs of issues at 52 |
|---|---|---|---|---|
| Immediately | 109 → 111 | 169 → 171 | 270 → 275 | 50 → 51 |
| Later | 109 → 111 | 169 → 173 | 270 → 277 | 50 → 52 |

The two receipts use door 0 at 52, lifetime ordinals 57 and 58.
The second is receipt 92 since the cut at 79. The payment to
54 does not change either result. With the extra unit 52 can
use doors 1, 2 and 0 in one run. Without it the run stops after
door 2. Two further receipts at 52 precede the issue through
door 0. The local count at 79 alone cannot tell which happened.

### A rule using just the received reports

Start with run −1 at the first direct post-cut payment to 79.
Between consecutive such payments add the change in 52's
reported count divided by three, rounded **up**. Through run
85, each intervening intake at 52 has two or three receipts.
The [reader](third.py) verifies that premise on the same books.
Three more issues reach the next door 0. A run has at most
three issues here. Each intervening intake funds at least two
issues in the next run. Thus one or two intakes intervene.
One contributes two or three counts, two contribute four to
six. The intervals do not overlap. The rule requires this
service pattern and an identified first payment.

On the eight different purchase settings the native marks
give the right run on **600 of 600** successive comparisons.
On the 54 earlier lists the same calculation on reconstructed
direct stamps gives **4,048 of 4,048**. Numbering 79's own
intakes from −1 instead misses 124 of 608 and 432 of 4,102 marks
respectively. These counts include repeated prefixes.

## Which prices can coexist?

Let b number consecutive runs of issues at 52 starting at −2
and z its individual issues starting at one. Try these dates
using only information available at dispatch on 52's own book.

    12b + 4½ + (z − 2) ε/3         ε = 1/512

Keep the [four receiver formulas](PAYER.md) with one third in
place of one half at 35. With equal flights from 52 the change
has a reason. At 52 the order 1,2 pays 35 then 33 in one issue
gap. Order 2,0,1 pays 33 then 35 in two gaps. If the offset at
35 is c in units of ε, the respective spans are cε and (1−c)ε.
Equal spacing within a run therefore gives c = 1/3. Unequal
flights could absorb a change in the offset.

At 52 the door sequence is 1,2,0. On the next payment to a
given receiver after N earlier ones, z is 3N+1 at 35, 3N+2
at 33 and 3N+3 at 79. Thus the corrections at the three
receivers follow from one issue count. At 79 the run inferred
from the reports supplies b. Add two for the proposed flight.
At 33 and 35 the earlier intake formulas independently agree
on all 8,556 overlapping marks.

All 62 lists admit this comparison through clearance, covering
2,784,198 matched deliveries. As before, the same receipt dates
admit both 3¾ and 4¼ for reciprocal flights between 16 and 33.
Other flights cost two. The run price, flight prices and ε are
supplied. The order check extends a partial assignment of
dates. It does not give every observer a way to date its own
issues as they happen.

## Can 16 distinguish the earlier purchases in time?

Compare the [previous forks](PLAN.md) after U8, U14 and U60.
Pay 52 only or pay 54 its full budget only. On each copy
16 gets the same report from 33 and issues again to 33 and 7.
With the proposed prices, 33's next intake shifts by ε between
copies because of the extra payment from 52. The date at 7
stays fixed. Constant directed flights would require the gap
between those issues at 16 to change. Could another report
tell 16 which case occurred by then?

| Cut | Report from 75, pay 52 / pay 54 | Report from 79 | Reporters with different counts in the causal past |
|---|---|---|---|
| U8 | 50 / 51 | 30 / 30 | 52, 54, 75 |
| U14 | 61 / 61 | 40 / 40 | 52, 54 |
| U60 | 145 / 145 | 123 / 123 | 52, 54 |

The [native copies](via.py) register 16 with either 75 or 79.
The table gives the latest report received at 16 on the return
from 33. Each registration is a separate experiment.

For each of the three new arrivals at 16 the [backward trace](via_read.py)
follows every incoming payment through the last contributing
issue at each sender. By the maximum update in the
[service](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../service.c), an earlier count can matter only
if it is larger than every later one on those paths. Both
forks include the same set of opening records. At the first
two arrivals all reachable receipt counts agree. At the third
only the listed counts differ. The next two issues at 16 have
no intervening receipt. On the first pair a report from 75
distinguishes the alternatives. On the other two **no available
passive foreign receipt count** can do it. With 16 registered
in the even lane the [engine](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../engine.py) allows only odd
partners. The two differing even counts remain available for
a later comparison of books. A different detector or a different
timing rule could change this conclusion.

Run `python3 -IBS third.py` and `python3 -IBS via_read.py`
here. To reproduce the native archives use `python3 -IB third_capture.py`,
`python3 -IB via.py 75` and `python3 -IB via.py 79` in the
settlement environment.

### What if 7 reads the report instead?

Register 7 with 52 on separate copies of those same trials.
At the receipt of 16's second issue the record at 7 changes in
one field only, the count from 52. The preceding journal agrees
in each pair. Both sources, arms and sender orders reproduce the
[readings](seven.json.gz). The predicted counts came from tracing
the earlier books before this registration.

| Purchase after | Tick at 7 | Pay 52 | Pay 54 |
|---|---:|---:|---:|
| U8 | 127 | 59 | 57 |
| U14 | 145 | 74 | 72 |
| U60 | 283 | 194 | 192 |

The [native replay](seven.py) checks all operation words through
clearance. The [comparison](seven_read.py) matches the two issues
from 16 by door and ordinal. A receiver can distinguish all twelve
pairs at arrival. This leaves a useful distinction between two
intervals on 16's book.

* **From the first issue to the second.** At the listed tick only,
  add ε to 7's proposed date for the higher report and zero for the
  lower one. This is a supplied test using the three pairs of
  numbers above. Both the first receipt at 33 and the second at 7
  now shift by ε. Their difference stays fixed. With constant
  flights the two issues at 16 can therefore keep the same gap.
  The full order test passes across 452,716 matched deliveries,
  with both travel prices.
* **From the preceding receipt to the first issue.** The proposed
  date of 16's closing receipt stays fixed. Its first issue must
  move by ε to explain the shift at 33 with fixed flight. For the
  last two pairs 16 still has no distinguishing passive count.
  Correcting 7 alone cannot give 16 a rule for dating every
  dispatch as it happens.

Run `python3 -IBS seven_read.py` and, in the native environment,
`python3 -IB seven.py`. The reconstruction uses the marks on
separate registrations. No joint access to all pairs is assumed.

[At 29](loop_work/README.md) two trials give 16 the same reply
while 29 counts zero or one intervening receipt. A separate
[six-payment comparison](loop_work/BOUND.md) tests the work
ruler without aligning the observers’ clock origins.

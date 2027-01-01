# Can observer 33 date a receipt before the next one arrives?

**2a and 2b · Bounded Level 202 q97, seed 1477.** At 16's own
tick 185 on Early it has heard 33 report 134. Three ticks later
16 hears **136 or 137**. Which mark arrives depends on whether
54 paid one extra unit into 33's intake. At 33 the entire local
history through receipt 136 is identical in both cases.

This separates the date of a receipt fixed when it is recorded
from a date reconstructed after the intake ends. Neither
[previous comparison](../FLIGHT.md) transfers unchanged as
a strict clock of the first kind. Both remain possible as
retrospective accounts of the earlier histories.

## The held-out reading

The [plan](PLAN.md#hold-out-the-middle-comparison-at-v33) used
the original record through U33, the closing receipt at 16.
At this cut, after its operation 131, observer 54 holds two
units and points to door 2. It keeps one unit. With the other
it can pay door 2. One more lets it pay door 0 to 33. Observer
52 already has four units and can pay every door.

Give 54 and 52 one unit each, independently choosing whether
to pay now or just after 16 receives 33's reply at U34.
The command is a laboratory preparation. Neither 16 nor 33
receives any new grant here. All 16 reserved answers passed on
both short sources and both arms. The four settings on each
history give the following comparison.

| Extra unit now | Arrivals at 33, in order | Mark from 33 at U34 | Elapsed ticks at 16 |
|---|---|---:|---:|
| Neither | 16, 52 | 136 | 3 |
| 52 alone | 16, 52 | 136 | 3 |
| 54 alone | 16, 52, 54 | 137 | 3 |
| Both | 16, 52, 54 | 137 | 3 |

On Late the comparison at 16 runs from 184 to 187. On Early
it runs from 185 to 188. Observer 33 receives 16's mark and
responds from its own clock. Waiting to give the same unit
leaves every final count through every door unchanged. The
order and the intermediate report carry the distinction.

## A second check with four possible intakes

Apply the same timing choice at U8, U14 or U60 on separate
copies. In these cases 52 needs a unit to reach 33. At U60
54 needs two. Giving it just one provides a negative control.
The three slots at 33 have codes 3, 4, 5 for arrivals from
16, 52, 54 respectively. Here are the marks 16 receives.

| Cut | Previous mark | 3 | 34 | 35 | 345 |
|---|---:|---:|---:|---:|---:|
| U8 | 71 | 72 | 73 | 73 | 74 |
| U14 | 86 | 87 | 88 | 88 | 89 |
| U60 | 205 | 206 | 207 | 207 | 208 |

All 56 comparisons passed. The [first plan](PLAN.md) used a
preliminary replay to select these settings. The middle test at
U33 was reserved separately. In both experiments we registered
16 and 33 from opening on passive copies and checked that the
ordinary books agreed. Reversing the sender enumeration gives
the same results. These counts describe deterministic checks.

## The consequence for a local clock

Assume a strict date for each receipt is fixed from the
observer's local history through that receipt. Identical local
histories must give the same date under one calibration. One
may first choose an origin and unit from two common earlier
marks. No assumption about a stable flight or another
observer's rate enters this argument.

The [reader](read.py) compares the whole journal of 33 from
opening through each shared receipt, including local grants,
door ordinals, labels, clock marks and the latest reported
credit from 16. At U8 the journal for 3 is a strict initial
segment of that for 34, which is a strict initial segment of
that for 345. Stop each journal at its last receipt, before
any following issue. The same holds at U14 and U60. Hence
the dates T of the respective last receipts must satisfy

    T(3) < T(34) < T(345),     T(3) < T(35).

The order between T(34) and T(35) is undetermined by this test.
The rule counting only issued triples puts all four closes at
one date. The alternative that moves only a lone receipt ties
34 and 345. The held-out U33 comparison alone excludes that
tie on the stated domain. A local date depending on the number
of receipts since the last issue could preserve these strict
orders. Its physical scale and agreement with other observers
remain to be tested.

Only the clocks of the observers are given. In particular,
inference after seeing the next issue can identify which receipt
ended the intake. A comparison allowed to use that later record
can evade the prefix test. Neither the amount of extra travel
nor a gravitational delay follows from the 136 versus 137 reading.

## Replay

Run `python3 -IBS read.py` for the [first set](replies.json.gz)
and the [held-out set](middle.json.gz). The replay checks
1,358,148 deliveries across the distinct lists, sharing computation
only after checking that the two sources give identical answers
and matching inputs for this registration. Earlier counters at
other observers may differ. Run `python3 -IB acquire.py` and
`python3 -IB acquire.py --middle` for the native checks.

[Date each arrival from the records so far](COMMON.md) at 7, 16
and 33. [Add observer 35](FOURTH.md) and a pair of equal counts
requires either unequal durations or a change in relative flight.

[Freeze both records and predict the next reply](PAYER.md).
The same test uses a separate count of arrivals from 52 to
compare four observers.

[Two readings at 104](dials/README.md) predict the order of two
payments at 180 for every later funding choice at 52 and 54
after U51. The same record can give two answers at 192.

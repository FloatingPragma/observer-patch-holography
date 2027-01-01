# What 29 can test on its own clock

[The six returns](reverse/README.md) test the comparison in the other direction and show which arrival intervals can still vary.

**2b · Follow-up on the [62 histories](README.md).** A missing receipt gives two ways of reading the same clock. Does a later payment move forward to fill the gap?

At 29 count a new intake when a receipt follows a send. Use the first 72 complete intakes after the opening one. The [comparison at 29](receiver.py) was chosen after inspecting the two original lists. It matches each third send at 16 by door and ordinal. On all 62 lists the first three matched payments occupy **second, first and second place** in consecutive intakes at 29.

Suppose 29 starts its intakes a fixed period $P$ apart and adds $h>0$ per earlier receipt in the same intake. This gives intervals $P-h$ and $P+h$. But 16 sends these payments one period apart on its own proposed clock. Any constant rate conversion and constant flight predict **equal intervals** at 29. This disagreement survives every choice of origins, rates and positive $h$.

If the dates at 29 include waits $w_0,w_1,w_2$ after equally spaced arrivals, then

$$
w_0-2w_1+w_2=2h.
$$

The largest and smallest waits must differ by at least $h$, since the average of the outer two exceeds the middle by $h$. Independent errors of at most $\delta$ per date reduce the bound to $h-2\delta$. With the proposed unit gap and period 12, the observed positions would give the following counts.

| Interval on the receipt count convention | 11 | 12 | 13 |
|---|---:|---:|---:|
| Consecutive payments from 16 | 1,116 | 2,232 | 1,054 |

Across the 4,402 intervals, 16 is always first or second in an intake. Waiting $h$ when second and zero when first exactly reproduces this sequence locally if the periods match. The bound is sharp for these readings alone. We have no independent bound on such waits.

There is another way for 29 to date the records. Assign the three doors from 14, 16 and 48 their own slots at $12j+3+\tau$, $12j+4+\tau$ and $12j+5+\tau$ in intake $j+1$. Skip the slot of an absent sender. Observer 29 can do this when each receipt arrives. The middle slot was chosen to match the prediction from 16. The test is whether the other two slots fit the rest of the record as well.

This choice passes the strict order check on all **10,912 receipts** in the 4,464 intakes at 29. Of those intakes 2,238 have all three senders, 1,110 have 14 and 16, 862 have 16 and 48, and 254 have only 16. We kept the two senders' dates and every flight in the [earlier comparison](README.md) fixed. This supplies a local rule for dating these arrivals. It leaves the actual elapsed time per slot open.

## A third sender tests the common spacing

The [six-contact proposal](../loop_work/PLAN.md) suggests checking 18's payments to 7 and 35. Keep the same receiver dates. For all **4,464** uninterrupted pairs in that order with both readings available, the arrival at 35 is half a comparison unit later. With equal flights this requires a gap 768 times the proposed $\tau=1/1536$. Thus the spacing at 16 and 52 cannot simply be extended to 18 while keeping those flights.

If all three use $\tau$, the required difference in flights from 18 is $f_{18,35}-f_{18,7}=0.5-\tau$. Add the previously required differences from 16 and 52. For the matched orders of the six-contact test,

$$
(f_{16,33}-f_{16,7})+(f_{18,7}-f_{18,35})+(f_{52,35}-f_{52,33})
=(1.5+\tau)+(-0.5+\tau)+0=1+2\tau.
$$

The sign at 18 comes from taking the first recipient minus the second at every sender. At j = 53 on the eight later lists, the gaps within the intakes at 7, 35 and 33 are $1$, $1+140\tau$ and $1+141\tau$. The first two gaps minus the third, plus three send spacings, give the same $1+2\tau$ directly. These orders need checking on each preparation. On the original Late list at j = 53, 52 sends to 33 before 35 with another issue between them.

Adding any fixed sender and receiver offsets to the flights cancels in the sum. If a common conversion takes independently measured lengths to flight times up to these offsets, it must take their signed sum to **769/768**. This is a necessary test under those clock assumptions. A different pace at 18, variable delays or other intake clocks remain possible.

## Keep the spacing and change one flight

Fix the flight both ways between 18 and 35 at $2.5-\tau$. Keep all the other flights, including $3.5+\tau$ between 16 and 33. At 18 each measured pair of issues is immediately preceded by one to 9. Put this third contact one spacing earlier too. The [full order test](three.py) passes on the same 62 lists with 4,464 triples at 18 and all the receipt slots at 29 fixed. This is a second explanation of the same order. Both the pace and the flight cannot be inferred from those two arrivals alone.

We then fixed **both incoming and outgoing slots** across the following four journals. Each observer counts its own groups. Each row gives offsets from $12j$ on the proposed comparison. Each sender uses spacing $\tau$ after the first issue. The incoming entries stay in their slots even if another door is silent.

| Observer | Local j | Incoming doors in order | Arrival offsets | Outgoing doors in order | First send |
|---|---|---|---|---|---|
| 16 | 0 to 71 | 7, 29, 33 | −2, −1, 0 | 33, 7, 29 | $2-\tau$ |
| 29 | 0 to 71 | 14, 16, 48 | $3+\tau,4+\tau,5+\tau$ | 16, 14, 48 | 9 |
| 7 | −1 to 70 | 0, 16, 18 | 3, 4, 5 | 16, 18, 0 | 8 |
| 18 | −1 to 70 | 7, 9, 35 | $-2+\tau,-1+\tau,\tau$ | 9, 7, 35 | $3-\tau$ |

The first check at 18 assumed three receipts every time. In 124 intakes there were only two. Reserving the middle slot when 9 is absent gives a strict fit through all 2,784,198 matched deliveries, keeping the earlier rule for 52. The common period, slot sizes, reciprocal flights and origins are assumptions of this comparison. Different observer clocks can still fit this record. A comparison with independent work or phase readings would have to select between them.

Run `python3 -IBS receiver.py` for the comparison at 29 including all order constraints and `python3 -IBS sender18.py` for the arrival differences and the signed sum. Run `python3 -IBS three.py` for the four journals together. All use the original payment lists and count shared prefixes on each copy.

# Can the observers bound both intervals on their own?

**Yes, under repeatable passage delays.** Without timing a launch the clocks at 52 and 215 give sharp bounds on the sum of their two intervals. On the lowest work setting the sum is above 22 and below 47 shared increments. Using the separate controller orders reduces the upper limit to 27. The time outside the two clocks on the full trip can still be arbitrarily long.

This is level-indexed repair v0.1, the [settled bounded Level 202 account](source_race.py) q97, seed 1477. We supply the opening, paid turns and the unit at 266. All durations include handling. The counts cover this preparation under the two tested orders of service. Proper time, rest mass and the final law remain open.

## 1 · What changed in the repeat?

Both [grants](PEER_RING_PLAN.md) precede service. Observer 168 hears 131 and 133, then pays 131 and 133. The payment back to 131 can go through 215 on A, through 71 on B, or through both in either order. The other payment takes the guide through 133. Keep the two paths separate up to the listener.

On the [first series](peer_ring.json.gz), turning 172 paid 133 during preparation on the long clock setting alone among the meetings. Its grant moved from page 26 to page 27. This changed two descriptions on the guide, into and out of 133. On the [repeat](PEER_RING_REPEAT_PLAN.md) we paid for that turn throughout. Every grant at 133 used page 27. Only AA changed its release books. We keep the failed comparison and use the [matched records](peer_ring_match.json.gz) below.

## 2a · What the listeners heard

All seven predictions held on both series. These are first issues and the receipts immediately around them. The last two controls moved the response to opposite sides of the guide.

| Route | Listener | Record |
|---|---:|---|
| AA, BA and AA11 | 139 | Hear 102 and 106, pay 178 |
| BB and AB | 73 | Hear 48 and 50, pay 102 |
| Early | 139 | Hear 106, pay 178, hear 102 |
| Late | 139 | Hear 102, pay 178, hear 106 |

## 2b · Subtract five meetings

Start at the receipt at 168 from 131. Follow both paths to the receipt of the listener's first payment. In each meeting both paths therefore span the same interval, including any difference between the two arrivals. Use the same [local history comparison](PEER_MEMORY_PLAN.md) as on the work route. Assume matching passage descriptions have equal positive durations on one additive scale.

Take AA plus AB plus BA minus BB minus twice AA11. On the guide every term cancels. On the side through 131 the [reader](peer_ring_read.py) finds three copies of V, minus two copies of \(R_{11}\), plus 32 positive passages H. The two inner lists match the [sixteen junctions](PEER_ARC.md#transfer-without-triggers). Substituting \(R_{11}=V+9g\) gives

\[
 3V-2R_{11}+H=0,\qquad V+H=18g.
\]

Thus \(0<V/g<18\). On the work route \(U_{17}=V+13g\). At the other clock the [untriggered bound](PEER_CROSS.md) gives \(0<T_1/g<7\) and \(T_{10}=T_1+9g\). Combining the two bounds gives the stated interval.

### Why the limits are sharp

Omit the 21 launches with a recorded trigger. The 1,231 remaining releases still give both bounds. The [integer construction](PEER_ARC.md#are-tighter-limits-possible-on-these-records) works with the first, fifth, sixth and seventh shift columns of the [same table](peer_arc_limits.csv). These add one to g and change the two short intervals by \((0,0),(0,18),(7,0),(7,18)\). They preserve every local order and passage match, even if the 21 releases are restored without imposing their controller inequalities. Positive combinations with the initial strict dates therefore give every pair in the open rectangle. The last column, valid before the crossings, can no longer increase V without limit because H must stay positive.

Run the following in this directory. The first three commands read the pinned books. The last two replay the law.

~~~sh
python -IBS peer_arc_read.py
python -IBS peer_ring_read.py
python -IBS peer_arc_limits.py
python -IB peer_ring.py
python -IB peer_ring.py --match
~~~

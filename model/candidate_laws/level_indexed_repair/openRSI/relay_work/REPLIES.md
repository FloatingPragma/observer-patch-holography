# What two replies can tell observers about flight time

**2b · OW-27 calibration · Bounded Level 202, seed 1486.** Observer 38 receives two replies, each completing a four-leg journey within one gap on its receipt clock. If these gaps have equal duration and the two round trips repeat, the total time spent handling the payments must agree on the two journeys. The comparison needs no price per symbol. A stationary light-travel interpretation fits every signed history here. Even knowing every receipt interval and every issue interval at all eight workers still leaves two independent round trips free. Given the relay's mixed intervals, two further local measurements determine those round trips, including dispatch and booking. The [time in flight](BOOKING.md) can still vary.

The records come from [level-indexed repair v0.1](../../SPEC.md). The final law has not been found. All durations used below are proposed calibrations of the measured ticket order. The [whole network test](CYCLE.md) shows what is still identifiable when each observer can time receipts and issues separately.

Use the [signed records](spans.json.gz) and [preparation](SPANS.md). Observer W is 38, the relay L is 23 and the sponsor F is 40. Start 40 first with 21 occupied, 38 empty, opening 00020001. In each of the six booking orders at 23 take both traversals, every split of six grants at 38 and shifts $n=0,2,17,100$. The 168 settings yield [72 distinct sets of eight books](SERIAL.md). The early journey and the span from receipt 10 to receipt 14 at 23 precede the first grant at 38. Entry 27 at 23 precedes its departure at 30, which pays receipt 7 at 38. The first grant opportunity is after receipt $7+3n$. Thus these two early comparisons use the six booking orders. No independent sampling law is assumed. Match each transfer by directed link and ordinal. The collector has no return clock.

## A test with no flight time to fit

Write $X[j]$ for signed entry $j$ at X and $X_i$ for its receipt $i$, each counted from one. Write $X[i,j]$ for the duration between the two signed entries in one proposed comparison. Origins can differ. To add durations the observers need compatible units. No scheduler step sets those units.

Set $r=1$ if 40 precedes 38 in 23's booking order, zero otherwise. Set $s=1$ if 40 precedes 10, zero otherwise. These are exactly the tests of payers 7 and 3 in [SPANS](SPANS.md). The table gives signed entries in local order. In each row the first and last W marks are consecutive receipts, with the listed departure between them. Each other pair gives entry on receipt and entry on reply.

| Journey | W start, departure, return | L outward | F | L returning |
|---|---|---|---|---|
| Early | 3, 5, 6 | $13+r,15$ | 21, 23 | $18-s,19$ |
| Late | $34+6n,35+6n,36+6n$ | $61+r+12n,63+12n$ | $71+14n,73+14n$ | $65+12n,66+12n$ |

The early circuit runs from $W_3$ to $W_4$, the late one from $W_{15+3n}$ to $W_{16+3n}$. The checker verifies all four directed tickets in both rows. A journey means a chain of recorded payments, without any assertion that one conserved material object moved around the loop.

For a row let $T$ be the start-to-return duration at W. Let $H$ be the sum of W's start-to-departure interval and the three receipt-to-reply durations at the other stops. Then
$$
 T-H = d_{WL}+d_{LF}+d_{FL}+d_{LW}.
$$
Each $d$ measures a signed departure through its matched receipt, including any booking time. The equation follows by adding the consecutive intervals around the loop. The predicted **difference of the two H readings is exactly the difference of the two T readings** if the sum of the four transfers repeats. No synchronisation or equality of the two directions is needed. A measured discrepancy separates the two total transfer times, without locating which leg changed. Even if the totals agree, individual legs may have changed.

There is a useful control on coding. Excluding each initial entry and including each final one, W handles the word 20 early and 0 late. L's outward word matches on both journeys. F handles 12 both times. L's returning word is 2 late and, early, either 2 or one receipt from 10 followed by 2. Thus assigning a repeatable positive duration to each local event code would make $H$ larger early. That assignment cannot coexist with equal W gaps and repeatable total transfer time. The identity for H itself needs no such assignment.

## A local comparison using three departures

The first five departures from L to W occur at entries 7, 12, 19, 24 and 30 of L. W receives them at its receipts 1, 2, 4, 5 and 7. Equal transfer time on just the middle three contacts predicts
$$
 \frac{L[12,19]}{L[19,24]}
 =\frac{W_4-W_2}{W_5-W_4}.
$$
Each ratio uses one reader's durations. Fixed unknown clock origins and separate positive constant conversion factors cancel. Uniform W ticks predict exactly 2. One pair of matched contacts gives only one interval on each reader, which always admits some relative scale. Three contacts are minimal for this test when both scale and origin are free. Passing it alone cannot exclude a drift absorbed in the fitted relative scale.

## A sharp range for the four receipts at L

Now **supply** uniform receipt spacing at W alone and use it as the unit, $W_i=i$. Require strict local order and a fixed positive symmetric delay on each working link. Symmetry is an extra assumption about the one-way times. Set $x=2d_{WL}$, $y=2d_{LF}$. Neither of the other two observers has a specified period. This is a comparison hypothesis. The underlying records supply order and counts only.

Consider the [four-receipt interval](../switch/transit/intake/dial/radar/inquiry/arrival/SPREAD.md) from $L_{10}=L[18]$ to $L_{14}=L[27]$. Observer L can bracket it by two of its own departures. Put
$$
 u=L[18,19],\qquad v=L[24,27],\qquad D=L_{14}-L_{10}=u+1+v.
$$
Indeed $L[19]$ and $L[24]$ pay $W_4$ and $W_5$. The following conditions are jointly necessary and sufficient on each full recorded history.
$$
 x>0,\qquad y>0,\qquad x+y<1,\qquad 0<u<1-x-y,
$$
$$
 \begin{cases}
 y<v<2 & \text{if payer 7 at L was 40},\\
 1+x<v<2 & \text{otherwise}.
 \end{cases}
$$
Every interior point admits a static spatial realization. The same x and y can be used on all 168 histories. The handling times are free per history.

**Necessity.** The early circuit gives $1=x+y+H$. Its last handling interval contains $u$. The other stops take positive time. For $v<2$, the later departure $L[30]$ pays $W_7$, so it is two units after $L[24]$. When $r=1$, the interval from $L[24]$ to $L[27]$ contains the path from $L[26]$ to $F[35]$, then $F[37]$ to $L[27]$. This takes more than $y$. When $r=0$, $L[27]$ instead receives the issue $W[11]$, strictly after $W_6=W[10]$. Subtract $L[24]=5-x/2$ to obtain $v>1+x$.

Consequently the **exact interval** for D alone at fixed x and y is
$$
 \begin{cases}
 1+y < D < 4-x-y & (r=1),\\
 2+x < D < 4-x-y & (r=0).
 \end{cases}
$$
When the delays themselves are unknown these ranges become $(1,4)$ and $(2,4)$ respectively. This is an interval in the proposed W units. No independent duration at L was measured. It concerns the early span only. The gravity team's spread bounds compare other sets of intervals under different restrictions.

## Why every interior point works

Use $a=x/2$ on both links touching W, $b=y/2$ on L–F and $e$ on the five remaining links. The extra equality of W's two incident delays is a choice for the sufficiency proof. Necessity did not use it.

[The checker](replies.py) works with one variable per issue. The date of a receipt equals the matched issue date plus its link delay. For each adjacent pair of entries write the later date at least the earlier date plus a specified slack. With each receipt replaced by its issue plus delay, this gives a directed lower bound on a difference of issue dates. The checker verifies acyclicity on the actual data, assigns the specified W dates and L endpoints, propagates the bounds, then checks each local adjacency, ticket and imposed reading directly.

1. At each of $(x,y)=(0,0),(1,0),(0,1)$ use $e=0$, zero slack and both endpoints of each closed bracket for $u,v$ in all combinations. The dates here witness weak limiting inequalities.
2. At $x=y=2/5$, use $a=b=e=1/5$, $u=1/10$, and $v=6/5$ if $r=1$ or $17/10$ if $r=0$. All local gaps are at least $1/5000$. The arithmetic uses 5000 integer units per W tick.

Every point of the closed region is a convex combination of the bracket corners in step 1. To see this, fix the fractional position in each bracket. Use those same fractions at the three vertices and mix with weights $1-x-y,x,y$. Both bracket endpoints depend affinely on x and y. Degenerate brackets have a single value. For any strict target, first reserve a sufficiently small positive weight on the interior point of step 2. Removing this weight and renormalizing leaves a point inside the closed region. Combining the resulting dates gives all strict local inequalities and positive transfers. The weight can be arbitrarily small, so $e>0$ can be chosen as small as needed. The checker also tests the common-delay endpoint $a=b=e=1/4$ with zero slack and without imposing $u,v$. Thus, if all working links must share one common delay $d$, the exact range is $0<d<1/4$, by interpolation with the origin and step 2.

**Static example.** Use signal speed one. Choose $0<e<2a$, and place 21, 8, 3, 10, L in the plane at
$$
 (-e/2,0),\ (-e/2,e),\ (0,e+\sqrt{3}e/2),\ (e/2,e),\ (e/2,0).
$$
Place W at $(0,-\sqrt{a^2-e^2/4})$. Put 19 and F above 8 and L respectively, perpendicular to that plane at heights $e,b$. All working link lengths are exactly the specified delays. Interpreting the signed transfers as ideal light signals in this example is an added detector model. The records do not force that model, flatness or any spatial dimension.

**Every strict target also fits on a line.** Allow addressed signals to pass intermediate observers. In step 2 keep the same $a,b,u,v$, set $e=0$ and use slack $2/5000$. The [checker](replies.py) verifies this second interior example. Interpolate as above, so the five other links still have zero delay but the minimum local gap $m$ is positive. Put W, L and F at $-a,0,b$. Place 21, 8, 3, 10, 19 at $\delta,2\delta,3\delta,4\delta,5\delta$ with $0<5\delta<\min(m,b)$. Keep all receipts fixed and move each matched issue earlier by the increase in link length. W–21 grows by $\delta$. Each other increase is at most $4\delta$. All local orders stay strict. The two L departures to W are unchanged, preserving $u,v$. A common choice of sufficiently small $\delta$ works for all 168 histories at common $x,y$.

This construction allows the other link lengths to vary. When the eight round trips are known a [test on the six-link circuit](CYCLE.md#a-test-of-the-spatial-interpretation) can exclude a static line.

## What two additional measurements would settle

Even if all eight observers knew **every interval between their receipts and every interval between their issues**, in common units, the two round trips could vary independently. This remains true if every interval at L, including its mixed issue and receipt intervals, is known.

Start at the strict example in step 2. Change $a$ to $a+\alpha$ and $b$ to $b+\beta$, independently, with $|\alpha|,|\beta|<1/10000$. Translate dates according to this table.

| Observer | Shift of receipts | Shift of issues |
|---|---:|---:|
| W | 0 | $-2\alpha$ |
| F | $-\alpha+\beta$ | $-\alpha-\beta$ |
| All others, including L | $-\alpha$ | $-\alpha$ |

Each local gap decreases by at most $2\max(|\alpha|,|\beta|)$, so it remains positive. The change in date of receipt minus date of dispatch is $\alpha$ on either direction touching W, $\beta$ on L–F, and zero on every other working link. The altered static placements above therefore work. Even the four-credit interval at L stays fixed. The checker verifies all four sign choices at magnitudes $1/20000$ in every history.

Suppose L can now supply two local durations. Put $i=13+r$, $j=18-s$. From the early circuit,
$$
 x = W[3,6]-W[3,5]-L[i,19],\qquad
 y = L[15,j]-F[21,23].
$$
The two extra readings are the turnaround from receipt to issue at W, $W[3,5]$, and the turnaround at F, $F[21,23]$. No origins are compared. Allow independent link lengths. Without an interval joining a receipt to an issue at W the $\alpha$ freedom survives, even if every other observer supplies all local intervals. Without one at F the $\beta$ freedom survives. Thus these two readings are minimal among additional **single-observer interval measurements** given the stated L intervals and W receipt gap, with no independent shared offset or propagation standard. The formulas recover the respective sums of the two transfer times even without assuming symmetric legs. If both links must have the same delay, there is only one free parameter. A separate comparison is needed to interpret the sums as pure propagation.

Run `python3 -IBS replies.py` from this folder for the signed checks and exact date witnesses. To repeat native acquisition use the commands in [SPANS](SPANS.md#calibration-and-replay).

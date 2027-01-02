# Three late returns still identify 10's earlier rhythm

**2a and 2b · Bounded Level 202, seed 1486.** In the [six-unit experiment](SIX.md) observer 10 measures a gap of one or three receipts. After the extra payment at 8, 10 measures two in both cases. Yet 19 can read the **earlier** gap from two changes in a report. The difference also tests how long an explanation with fixed flight times must let payments wait.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=later-marks) · [Check](later_marks.py) · [First trials](six.json.gz) · [Threshold sweep](last_issue.json.gz) · [Additional schedules](follow_up.json.gz)

## What 19 can predict

Keep 19 registered with 40. A turn at a sponsor consists of three issues. At 19 find the first one-turn interval between returns and call the receipt ending it $j$. Read 40's reported receipt count on 19's returns $j+33$, $j+34$ and $j+35$. This question uses only 19's own journal and the known preparation with the extra payment. Compare with 10 afterwards.

* A rise of **one then one** predicts that 10's earlier gap was one.
* A rise of **two then zero** predicts that it was three.

At worker shift $s$, 10 reads the earlier gap on receipt $54+3s$. By receipt $78+3s$ the last four complete gaps are two, and each working destination still recurs after three receipts. The later reading already lies in the signed past of 19's first test return. In [the earlier comparison](LAST_ISSUE.md), the difference between two reports could miss a phase change at thresholds 115 or 116. Here both thresholds are included.

**Control.** Omit the extra purchase at 8. Observer 10 retains its original gap and 19 sees two then zero for either original gap. Thus 19 needs to know the instrument. These records allow memory and ordinary communication.

## What the observers can check together

Match each payment by sender, receiver and ordinal. For each return to 19 find the last working issue from 40 in its past. Compare the two routes

* A through 23, 38, 21 and 8.
* B through 23, 10, 3 and 8.

Trace each route backwards. At each intermediate observer take the latest receipt from the specified preceding neighbour before the chosen issue. Choosing an earlier receipt cannot move the matching issue later, since payments on a directed link retain order. Iterating this argument finds the latest possible start on that route. The reader separately searches the whole signed past and checks that the larger issue number indeed reaches the last issue overall.

| Preparation | 10's earlier gap | 40's reports | 40's last issues | 19's turns | Latest route |
|---|---:|---|---|---|---|
| Direct hold | 1 | 53, 54, 55 | 103, 106, 107 | 106, 108, 110 | B, A, B |
| Direct switch | 3 | 52, 54, 54 | 103, 107, 107 | 106, 109, 110 | A, A, A |
| Via 3 hold | 3 | 52, 54, 54 | 102, 106, 106 | 106, 108, 110 | A, A, A |
| Via 3 switch | 1 | 52, 53, 54 | 103, 106, 107 | 106, 108, 110 | A, B, A |

Add $2s$ to the reports and $4s$ to the issue and turn numbers. The report differences alone read the earlier gap. The route comparison needs the shared books.

**Prediction for the additional schedules.** Use the same table on shifts 1, 5, 12 and 18 with base thresholds 110, 114, 115 and 116 at 8, both priorities, both routes and both commands. Add $6s$ to the base threshold. The two report differences should also repeat on every subsequent complete triple starting two receipts later. The first signed influence of 10's later reading at 19 should be on $j+33$ for via 3 hold, $j+32$ otherwise. These are related schedules on one opening.


## How much waiting do fixed flights require?

Use direct hold and via 3 switch at the same setting. The following is a conditional test of a proposed timing comparison on those two copies. The order alone gives no durations.

Within each copy assign increasing comparable dates to the matched events. Suppose the flight time per directed link is fixed there. Add the five flights on a route to obtain $F_A$ or $F_B$. Require only that the **ordering** of these sums survives the change of preparation. The two copies may use different units and flight times. Along the matched chain add up the four intervals from receiving to forwarding at the intermediate observers. Call that sum $W_i$ for return $i=0,1,2$. By telescoping the delay $D_i$ from 40's last issue to 19's receipt is $F_{\rm route}+W_i$.

Let $H$ span the three receipts at 19. Let $x$ be the first interval divided by the full span at 40 on the three issues, $y$ the corresponding fraction at 19 on the three receipts. Subtract the middle delay from the interpolation at the source fraction.

$$
(1-x)D_0+xD_2-D_1=(x-y)H.
$$

Since the two preparations exchange the routes, in one of them the middle route takes at least as long in flight as the outer route. In that copy

$$
\max(W_0,W_2)-W_1 \ \ge\ (x-y)H.
$$

* **Equal turns.** Suppose 40's four turns have equal durations and the two intervals of two turns at 19 have equal durations, within each preparation. Their rates need not agree. The issue fraction is $3/4$ and the return fraction $1/2$. At least one outer chain therefore requires **an extra quarter of 19's span** in waiting. One of its four local waits is at least $H/16$.
* **Uncertain turns.** In both preparations let $R_{40}$ bound the longest turn divided by the shortest among 40's four turns. Let $R_{19}$ bound the larger of the two receipt intervals divided by the smaller. The fraction difference is at least $3/(3+R_{40})-R_{19}/(1+R_{19})$. The bound is positive whenever $R_{40}R_{19}<3$. Equating turn counts to durations at 19 includes an assumption about where receipts fall within the turn.
* **A competing reading.** Use 40's own intervening receipt counts at the three issues. The two increases are one and one. This gives the same fraction as 19's receipt count and removes the bound on these three readings. The books do not select a conversion.

The quarter is sharp for this comparison of three endpoints. In each copy take source dates $0,3,4$ and receipt dates $F+w+1,F+w+3,F+w+5$, with equal route flight sums $F>0$. The three waits total $w+1,w,w+1$ for any $w>0$. Splitting each equally across its four intermediate observers approaches the individual bound as $w$ decreases to zero. This example tests the endpoint inequality only. A simultaneous assignment to other contacts in the books could impose stronger constraints.

## Scope

The initial 368 active settings and 40 omissions suggested the test. The later gap, report and last-issue increases and route reversal were predicted before the 128 additional settings. All passed. The table's absolute numbers, first possible influence and subsequent repetitions are further checks. The reader checks 124 pairs of opposite route orders and 6,184 overlapping report triples including controls. These counts reuse histories. Each setting tests the same bounded opening.

Run `python3 -IBS later_marks.py` here. With simulator dependencies `python3 -IB later_marks.py --native` first repeats the three archives in both traversals.

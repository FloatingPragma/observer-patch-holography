# Can the two regular pulse trains have repeatable delivery times?

**2b · The answer depends on which variations the two observers can bound.** On the bounded Level 202 q97 releases with seed 1477, take the same two observers as in the [causal clock test](../../../../radar/README.md). With regular pulses and one shared period ratio across the menu, they must see a change in delivery time exceeding **eight fifteenths of one period at 131** on at least one of the 2,664 purchases below. This lower limit is sharp. Alternatively a common delivery time per direction within each purchase requires irregular pulses.

[Two observers’ records](../../relay/README.md) · [Earlier three-payment comparison](../../relay/PULSES.md) · [Integer dates](dates.json.gz) · [Exact replay](check.py) · [A different result for the 407 comparisons](WEAK.md)

For the time from actual issue to receipt, [two purchases fix a different sharp bound](FLIGHT.md).

## What the observers compare

Use the moved A, B and C preparations after 18’s lifetime receipt 57. A purchase gives one unit to each of the indicated additional buyers. The letter before a slash names the preparation. The following pulse names refer to the same two readers on every preparation.

* $A_i$ is the date at 131 of the $i$th payment it receives from 170 after the cut.
* $B_j$ is the date at 170 of the $j$th payment it receives from 135 after the cut.

Keep each actual receipt, even if another payment comes later in the same intake. Give these pulses nominal dates on progressions of positive periods $P,Q$ respectively, with errors bounded in absolute value by $X,Y$. The origins can differ on every purchase. The period ratio must transfer across the stated menu. One may use units of the nominal $P$ separately on each purchase if all the bounds are expressed as fractions of it.

Match each payment between the two readers by directed ordinal. Its delay runs from the payer's preceding intake close to the payee's intake close containing the receipt. All these payments are in the first service following the payer's close. Delays **include handling**. For each direction on each purchase, require the difference between largest and smallest delay to be at most $D$. The delay itself can differ between directions and between purchases. Other links obey the causal order only.

Observers can check a change in delay by subtracting the interval between launches from the interval between arrivals, using independently converted rates. They need no common clock origin. Strict order here means that the signed entries at each reader increase in date and each issue precedes the matching receipt. The clock fits concern existence of dates compatible with all those orders. Neither the scheduler nor direct reading of a credit count supplies an elapsed time.

## Two tests with sharp limits

Write $L=D+2X+2Y$. For stated nonnegative tolerances, and with the period ratio free to be chosen once on each menu, the exact conditions for compatible dates are

| Purchases | Necessary and sufficient | A ratio $Q/P$ that suffices |
|---|---|---|
| The six [original comparisons](../README.md) | $L\ge5P/13$ | $11/13$ |
| All 198 pairs, 660 triples, 1,485 quadruples and 321 selected sets of five | $L>8P/15$ | $13/15$ |

The 321 are exactly the five-buyer sets containing one of {12,27,44}, {0,46,50} or {14,50,71}, on each of the three openings. Repeating these 321 with reversed priority at 264 leaves the second condition unchanged. The bounds apply separately to the two menus. They do not constrain the additional third pulse train in the causal clock test.

### Six purchases

On each of A and C with 0-31 or 12-31 these three payments from 170 to 131 begin and end at pulses.

| Launch at 170 | Pulse | Arrival at 131 | Pulse |
|---|---|---|---|
| 25 | $B_4$ | 35 | $A_3$ |
| 34 | $B_8$ | 46 | $A_6$ |
| 58 | $B_{17}$ | 73 | $A_{14}$ |

For the three delays $d_1,d_2,d_3$ the nominal value of $9d_1-13d_2+4d_3$ is $5P$. Both origins and $Q$ cancel. The actual magnitude is at most $13D$ and the change due to pulse errors at most $26(X+Y)$. This proves the first necessity. The two remaining C purchases, 12-50 and 14-50, are included in the attainable dates. The first launch there lies after $B_4$, so this particular identity is not used on them.

The same three matches occur on 135 of the 198 pairs, 360 of the 660 triples, 630 of the 1,485 quadruples and 63 of the 321 selected five-buyer purchases. All other purchases remain in the test.

### Two measurements on the larger menu

Use these two signed differences, with $[i,j]_u$ the duration between lifetime receipts at reader $u$. The order of the subtraction is deliberate.

| Purchase | Difference | Lower bound |
|---|---|---|
| A/0-12-27-44-71 | $U=[67,79]_{131}-[52,64]_{170}$ | $U\ge4P-4Q-2(X+Y)$ |
| B/14-31-46-50-71 | $V=[22,50]_{170}-[32,62]_{131}$ | $V>11Q-9P-2(X+Y)$ |

In the first record the two launches are $B_{15}, B_{19}$ and the arrivals $A_{12}, A_{16}$. In the second record the launches are $B_3$ and a close **strictly after** $B_{14}$, which occurs at 49. The arrivals are $A_2,A_{11}$. These bounds follow by subtracting the nominal dates and allowing the four errors. Both $U,V$ are at most $D$. Multiply the first lower bound by 11 and the second by 4. This gives the observable prediction
$$
 11U+4V>8P-30(X+Y).
$$
Thus $L>8P/15$. If the independent clocks give $X,Y\le P/20$, at least one of these two signed differences must exceed $P/3$. A failure would challenge the pulse calibration or the rate transfer. No assignment of common offsets can remove the discrepancy.

## Why the bounds are attainable

For each menu the archive gives three assignments. On the first only $X$ may be positive, on the second only $Y$, and on the third only $D$. At boundary value $L_0$ the budgets are respectively $L_0/2,L_0/2,L_0$. After normalizing to $P=1$ the three assignments use the same $Q$. Their convex combinations preserve the period ratio, the order and the upper bounds with correspondingly mixed budgets. For any nonnegative $X,Y,D$ with sum $2X+2Y+D\ge L_0$, mixing in proportions $2X,2Y,D$ suffices when the boundary has strict dates.

The six-book boundary uses strict dates throughout. On the larger menu the boundary allows ties in three layouts covering four ordinary purchases and their reversed controls. For each of those layouts the file also gives three strictly ordered assignments at $L=7P/13$ with the same nominal periods. Mix a small positive fraction of the strict dates into the boundary dates before dividing the budget among the three cases. This realizes every $L>8P/15$, however close. The strict inequality in the measured test excludes equality.

## How to check the dates

Run `python3 -IBS check.py` here for the six purchases, or add `--all` for both menus and the reversed controls. The [reader](check.py) uses the original signed purchases and only the standard library. It numbers the retained positions separately at each observer. Retain all pulses and both endpoints of every matched delay. A layout gives the two lengths, pulse positions and directed endpoint pairs. The three lists per layout start with $P,Q$ and the nominal first pulse date at 170, with the nominal first pulse at 131 set to zero. The remaining integers give dates in retained order, first at 131 and then at 170. The reader checks the phase errors and both delay ranges directly. A finite linear optimization found the integer certificates. Verification uses only comparisons of integers.

Each matched payment carries forward the latest retained position of each reader in its causal past. The replay checks every signed entry and compares each retained date against those positions and its own earlier retained date. No other path gives a stronger order comparison because dates increase along both local books. For strict assignments this suffices to extend the dates to every event. Between fixed dates put each remaining event in predecessor order just above its latest assigned predecessor, using a step smaller than the least positive fixed-date gap divided by one more than the total number of events. Start early enough for any chain leading to the first date. At the limiting assignments allow ties instead. The replay checks each purchase even when a layout reuses another purchase's certificate.

**Scope.** This test concerns a change between two intake closes. It does not identify which part of the change is travel and which is processing. [The 407 interval comparisons](WEAK.md) constrain different, selected intervals across additional observers. Their limit uses a different reference. No gravitational acceleration or geometric duration follows from ordering alone.

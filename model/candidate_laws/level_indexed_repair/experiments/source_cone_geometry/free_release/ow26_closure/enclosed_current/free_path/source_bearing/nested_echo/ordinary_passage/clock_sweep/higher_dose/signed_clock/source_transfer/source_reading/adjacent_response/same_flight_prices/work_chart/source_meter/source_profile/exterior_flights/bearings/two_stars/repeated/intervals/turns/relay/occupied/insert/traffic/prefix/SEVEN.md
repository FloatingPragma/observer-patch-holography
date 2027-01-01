# Can seven observers use the same gap between payments?

**2a and 2b · Level-indexed repair v0.1.** On the [62 bounded Level 202 q97 histories](issue_pair/README.md), two different clocks at 18 agree with every recorded payment. They give different durations between the same two receipts. There is also one constraint on durations that survives a change of clock origins. It comes from the order in which 33 answers 16 and 52. The final law remains open.

This is a retrospective calculation on the [five observers' records](FIVE.md) together with [the comparison at 29 and 18](issue_pair/RECEIVER.md). It changes two receipt rules to join the clocks. No new release or independent measurement of time enters.

## Two round trips give a test without synchronized origins

Take the first dated payment to 33 from each of 16 and 52 in group zero. Match the next reply from 33 to each sender by door and ordinal. In both preparations 33 hears 16 first. Its three replies go to **54, 52, 16** on Early and **16, 54, 52** on Late. If the gap between consecutive issues is $\tau$, the time of the reply to 16 minus that of the reply to 52 changes from $-2\tau$ to $+\tau$.

Let $A$ and $B$ be the elapsed times from sending to receiving the reply at 16 and 52 respectively. At 33 let $D$ be the interval from hearing 16 to hearing 52 and $J$ the signed reply difference above. Write $F_{16}$ and $F_{52}$ for the sums of outward and return travel on the two links. Subtract the two waits at 33 to get

$$
A-B-D=J+F_{16}-F_{52}.
$$

Each duration uses only one clock. They need comparable units. No shared origin or equality of outward and return times enters. If the difference of the two travel sums stays fixed across preparations and both use the same issue gap, **Early minus Late must give**

$$
\Delta A-\Delta B-\Delta D=3\tau.
$$

This rules out keeping all three intervals fixed under those assumptions. The code at 52 through its reply is identical on the two original histories. A clock on that prefix with the same opening therefore gives $\Delta B=0$. Giving 33 the same gap between these arrivals then forces $\Delta A=3\tau$. A change in the travel sums or the intake gap could remove that prediction. The order alone does not measure any of those durations.

## A joint clock that realizes the difference

Keep the common spacing at [16 and 52](issue_pair/README.md), the occupied door slots at 7 and 29 and the two travel exceptions in the [four journals](issue_pair/RECEIVER.md). Keep the [five-reader](FIVE.md) cut, local starting groups and Early tests. At 18 and 29 start at the first operation after the cut in groups −2 and −1 respectively. Increase the local group number when a receipt follows an issue. Add $12j$ to the entries for groups $j=0,\ldots,114$.

In the table $c=8.5-\tau/2$, $b=9+s$. The supplied shift $s$ ranges from zero to $1/2+3\tau$. Incoming doors are in code order 3, 4, 5 unless marked by position. In those rows take successive slots for the receipts actually present. At 33 and 35 adjust the second slot **only** on hearing 52. With $N$ earlier payments from 52 since the cut, add $3N\tau$ at 33 or $(3N-1)\tau$ at 35.

| Observer | Receipts | Issue door 0 | Door 1 | Door 2 |
|---|---|---|---|---|
| 16 | −2, −1, then $+3\tau/2$ Early or $-3\tau/2$ Late | $2+\tau$ | $2-\tau$ | 2 |
| 7 | 3, 4, 5 | $8+2\tau$ | 8 | $8+\tau$ |
| 33 | 5.5, 6.5, 7.5 by position | $c$ | $c+\tau$ Early or $c-2\tau$ Late | $c-\tau$ |
| 35 | 5.5, 6.5, 7.5 by position | $b$ | $b-2\tau$ | $b-\tau$ |
| 52 | $-1.5-\tau/2,-1+s,0$ by position | $4.5+(r-1)\tau$ | same | same |
| 18 | $-2+\tau,-1+\tau,-1/2-2\tau+s$ | 3 | $3+\tau$ | $3-\tau$ |
| 29 | $3+\tau,4+\tau,5+\tau$ | by turn | 9 when present | by turn |

At 52 count all earlier issues $r$ from the cut. At 29 the first outgoing door $a$ tells how many steps $k=(1-a)\bmod 3$ to count to door 1. Start at $9-k\tau$ and add $\tau$ per subsequent issue in that burst. This works even if the burst stops before reaching door 1.

Use two units of travel both ways except $3.5+\tau$ on 16 ↔ 33 and $2.5-\tau$ on 18 ↔ 35. The dates follow by matching both ends. For example, 16 pays 33 one spacing before paying 7 at 2. Arrival at 33 at 5.5 fixes the first exception. At 52 the next group's first receipt is at $10.5-\tau/2$, fixing 33's payment to 52 at $c$. Moving one issue later or two earlier and adding return travel puts 16's receipt at $12\pm 3\tau/2$. This replaces the fixed zero phase at 16.

**Where two clocks disagree.** In group zero 35 pays 18 at $9+s-\tau$. Adding travel places that receipt in 18's next group at phase $-1/2-2\tau+s$. The preceding receipt from 9 has phase $-1+\tau$. The gap is therefore $1/2-3\tau$ at one end of the shift range and one unit at the other. The latter preserves the earlier receipt slots at 18. The same shift also moves 52's second receipt. The two clocks fit even with the same flights and issue spacing. A separately calibrated reading of that gap at 18 would distinguish them. Simply counting those receipts cannot.

## Exact window and failure

Run `python3 -IBS joined_clocks.py` here. The [reader](joined_clocks.py) checks 279,940 assigned operations, 95,680 consecutive issue gaps and the constraints through settlement on 2,784,198 matched deliveries. Shared prefixes count on each copy. All dates assigned by a reader depend only on its codes so far and the supplied constants. The completion of the other dates checks order only.

For this table and the stated shift range the exact condition is $0<\tau<1/312$. Strict issue order requires positivity. On the original Late list, receipts 655 and 656 at 33 are from 52 and 54 with 104 earlier payments from 52. Their gap is $1-312\tau$. At both shift endpoints the [order calculation](common.py) passes at zero and $1/312$ allowing ties, and at $1/1536$ strictly. Along each endpoint all constraints are affine in $\tau$. Interpolation with positive weight on the strict solution covers the open interval. Interpolating between the two resulting solutions covers every stated shift. No maximal range for $s$ is claimed.

Only the two original histories reach the coefficient 312. The largest corresponding coefficients at 33 on the other 60 are 300 or 303. These limits depend on how many payments the window contains. Over the first 70 groups the [other table](FIVE.md) fits the same books with travel $4+g/2$ between 16 and 33. The travel here is $3.5+\tau$. The recorded order allows both.

Extending the table by one group reverses two consecutive issues at 33 on 16 Early histories. In each, a short burst through doors 2, 0 in group 114 leaves 33 paying through doors 1, 2, 0 in group 115. The first two dates differ by $-2\tau$ with the original Early rotation. Holding the initial rotation fixed therefore fails for every positive spacing on those histories. The timing rule for later bursts and the calibration of proper time remain open.

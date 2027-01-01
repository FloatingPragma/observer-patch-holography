# How far apart are two of Y's readings?

**2b · Level-indexed repair v0.1.** On the four [later moves](late.json.gz), the interval from Y receipt 22 to receipt 121 **contains** the interval from P launch 30 to 156 and **fits inside** the interval from launch 28 to 158. D gives the same comparison on its own launches. These are orders of identified payments. They hold with arbitrary waiting. No clock rate at Y, steady sender, common origin or equality of travel times is needed for this statement.

If either sender launches steadily, Y's interval must last **more than 126 and less than 130 sender periods**. Every value strictly inside this range fits the full records, even with both senders steady together. The two endpoint readings are 99 Y receipts apart. The [calibration](README.md) dates them 128 steps apart. Its inferred mean step is within 1/64 of a sender period on the steady-sender hypothesis. A physical duration per sender period and the final law remain open.

## Identify the same boundaries in three books

This is a follow-up analysis of the four reserved releases. We extend the comparison back **one** Y receipt. Take the credit at H's 27th close from the existing FS calibration. It equals the mark that Y receives at 22, dating it 28. Receipt 121 dates to 156. The endpoint choices use the measured records. The test follows the [earlier arbitrary-wait method](../loop/README.md).

Let U be P or D and let $U_s$ denote its sth issue to F. Write $Y(s)$ for the receipt dated s, where a date is available. For both $s=28$ and $s=156$ the [reader](rates.py) matches the following paths by door and ordinal.

1. $U_s$ arrives at F before F sends the payment received at $Y(s)$.
2. Immediately after $Y(s)$, Y pays F. F later pays U and this reply reaches U before $U_{s+2}$.

Write d for any nonnegative lower bound on each delivery in an additive timing description. Each path includes two deliveries and a positive local gap. Thus

$$
 U_s + 2d < Y(s) < U_{s+2} - 2d.
$$

Subtract the two brackets. Even for a sender with variable intervals,

$$
 U_{156} - U_{30} + 4d < Y(156)-Y(28) < U_{158} - U_{28} - 4d.
$$

Taking d to be zero uses only strict order. The sender and Y can use unrelated time origins because each difference compares two events at one observer.

## Why the interval is sharp

Now give U a steady period of one between launches 28 through 158. Let r be the actual interval at Y divided by the 128 decoded steps. The necessary conditions become

$$
 0 \leq d < 1/2, \qquad 128 |r-1| < 2-4d.
$$

These bounds are sharp even if we require all 100 dated Y receipts on each release to lie on a straight line in their **decoded dates**. The following assignments give the sender period T, a delivery floor and a formula for the local reading at each observed date s in the same units. Both P and D launch at $sT$. No other clock is fixed.

| T | Delivery floor | Y reading | Local order |
|---:|---:|---|---|
| 64 | 0 | $65s-28$ | ties allowed |
| 64 | 0 | $63s+156$ | ties allowed |
| 2 | 1 | $2s+2$ | ties allowed |
| 4 | 1 | $4s+3$ | strict |

The [order calculation](../loop/read.py) propagates the lower bounds from each operation and each delivered payment. It checks every local gap and all **64,534** deliveries on these four releases, including events outside the interval. The first three rows describe boundary assignments. Each fails with strict order. The last row has positive gaps and positive delivery times.

Divide each row by T. The boundary rows give the vertices of the triangle in $(d,r)$. Every interior point is a weighted average of the rows with positive weight on the strict one. Take the same average of the assigned times of each event. This preserves all specified dates, makes every local gap positive and respects the chosen delivery floor. For $d=0$ the strict witness also works with a floor of zero, so the open base is attainable. Thus the endpoints alone give exact limits for the whole experiment.

**Error in a proposed constant rate.** Suppose instead that every Y reading lies within E sender periods of a line of slope b in s. The exact test for a positive b is $0\leq d<1/2$ and $128|b-1|<2-4d+2E$. Necessity follows at the endpoints. For sufficiency choose an admissible r with $128|b-r|\leq 2E$. Take its straight witness above. Pivot the line of slope b through the witness at the midpoint 92. No date differs by more than 64 steps from that midpoint.

The unmarked clock counts every Y receipt equally. The calibrated clock can skip a step between consecutive receipts. Only the latter assigns 128 steps to this interval. Even the calibrated reading leaves room for changing travel and local processing times.

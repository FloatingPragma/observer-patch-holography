# When do the signed records fix the ratio?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** With the [short-wait comparisons](WAITING.md), both observers need records that reach them after the last pulse. On the six purchases the last stops are 170[35] and 131[46]. The earliest result at 170 comes nine receipts later. With a stronger assumption about waiting at other receivers, **131 can instead predict the ratio at 170 before the last payment from 135 arrives**.

## How late is the first determination?

Use the [same six trials](WAITING.md#what-the-observers-compare) with an extra unit at 168. Brackets denote local lifetime credits. The consecutive intervals at 170 have endpoints 20, 23, 35. Those at 131 use 29, 31, 46. Each observer asks whether the second interval divided by the first must be $13/2$.

Keep the eleven timing books from the short-wait test. At any receipt retain only the signed entries in its causal past, including that receipt. Follow local predecessors and match incoming payments to issues by directed contact and ordinal. This ancestry can pass through other observers. A retained timing equation must have both matched closes available. We grant the observer the entire ancestry for this test. A native mark alone need not carry all these entries.

For a payment with at most one later payer in the same intake, repeat its positive delay only when directed contact, issue position and ordered list of later payers all agree. Use fixed positive conversions and arbitrary origins within each purchase. On eleven-buyer B also impose [the single condition $25X+13Y=0$](WAITING.md#the-remaining-comparison-on-b-with-eleven-buyers) once its four named arrows are available. Without that condition the short comparisons there leave the ratio open even at the end.

| Buyers | Opening | First credit at 170 forcing both ratios | First credit at 131 forcing both ratios |
|---|---|---:|---:|
| 10 | A or C | 44 | 57 |
| 10 | B | 47 | 59 |
| 11 | A, B or C | 48 | 61 |

**At the immediately preceding credit neither ratio is forced.** This makes the table minimal for these equations because a later receipt retains all earlier entries. At 131[46], whose past already includes 170[35], even repeating every full label including those with two later payers is insufficient on all six purchases. These are limits on an inference from the available timing equations. They allow other instruments or a proof using further properties of the law.

### How to check the boundary

For stops $i,j,k$ on a book, test the row $13t_i-15t_j+2t_k$. It vanishes precisely at the stated ratio. Subtract delays of matching labels and test membership in their rational row span, adding the weighted condition when applicable. The [replay](when.py) checks both sides of every boundary.

* On the earlier side, grant even the current receipt’s status as an intake close if it is one. Both rows lie outside the span. The [strict assignment](WAITING.md#why-the-implication-holds) on the original books remains feasible after removing equations. For either row, perturb that assignment by a sufficiently small multiple of a null vector changing the row. The available equalities persist and the finitely many strict inequalities stay strict.
* On the later side, omit every equation ending at the new receipt itself. Both rows are in the span. The incoming ancestry suffices. Every receiving close used has a subsequent issue in the retained records, so one need not look ahead to see how the current intake ends.

## A conditional forecast before 170’s eighth pulse

Change the comparison on the **earlier** records. Keep the same eleven books and still omit payments with two later payers. Away from receiver 170, equate delays for the same directed contact and issue position even when the later payer changes or is absent. At receiver 170 keep the original label, including the exact list of later payers. The extra condition on $X,Y$ is unnecessary here.

Use 131’s records through its first issue after credit 45. That issue confirms the close. The 195 eligible earlier payments in the past of 131[45] already imply

$$
\frac{[30,45]_{131}}{[27,30]_{131}}=\frac{13}{2}.
$$

Withhold the payment ending at 131[45] and even the stronger equations leave this ratio free. The first issue confirming the close matters. The original short labels alone leave this particular ratio free at 131[45]. The new comparison uses different stops at 131 from the original pulse test.

| First issue from 131 | Arrival at 170 | Only later payer in that intake | Close at 170 |
|---:|---:|---|---:|
| 27 | 19 | 135 | 20 |
| 30 | 22 | 135 | 23 |
| 45 | 34 | 135 | 35 |

Reserve the last row as a check. **If the third issue reaches 170 and again only 135 follows**, the three delays from the sending closes to the receiving closes agree under the original label rule at 170. Subtraction transfers both intervals and hence the ratio. The third payment from 131 is already present at 170[34]. Its following payer and the end of the intake are still to be checked. All six books give the indicated sequence.

A direct reading at 131 could replace the stronger timing assumption elsewhere. Measure $[30,45]_{131}/[27,30]_{131}$ independently before comparing the last row. Whatever ratio 131 measures, the three equal delays predict that same ratio at 170. Neither observer needs the other’s origin or unit. A discrepancy would challenge the equal-delay transfer or the fixed conversion over these intervals.

There is a control at 170[34]. Take the 197 earlier short payments available there. Add just the projected match from 131[45] to the prospective close 170[35] with 135 following. The original short labels still fail to force the ratio at 170, even if the identity of each later payer is erased but its presence or absence retained. Pooling zero and one later payer away from 170 succeeds. This locates an additional timing premise that permits the earlier prediction.

The forecast is retrospective. The signed records check the order and matching. Independent timing is still needed to test how much handling changes the delay. Run `python3 -IBS when.py` here to repeat the comparisons with integer and rational arithmetic.

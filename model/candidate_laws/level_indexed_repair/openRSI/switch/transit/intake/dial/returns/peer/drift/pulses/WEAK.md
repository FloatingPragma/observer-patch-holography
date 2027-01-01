# Can both pulse trains be regular under the 407 named comparisons?

**2b · Yes precisely above 1/8.** Use the bounded Level 202 q97 releases after 18’s receipt 57 at seed 1477. The [two-reader test](README.md) constrains every matched payment between 131 and 170. Here we constrain only a named selection across many readers. Require the local signed orders and matched issue before receipt. Use the six books, local closes, independent rate conversions and reference intervals of [the delay test](../README.md). Bound just the absolute residual on each named row by $e$ times the reference on that purchase. The residual is payee interval minus payer interval. Other pairs of payments on a contact remain unrestricted.

A is the sequence of 131's receipts from 170 after the cut, B the sequence of 170's receipts from 135. Each of these receipts is an intake close on these books. Regular means the assigned elapsed times are arithmetic progressions, periods $P,Q$ respectively. Each reader can choose an origin. The lower bound permits separate rates and offsets on each purchase.

## One observation at 170

On A/0-31 or C/0-31 use the three 170→131 rows ending at 43 and 56. Their starts are

| residual | 170 lifetime receipt | B number | 131 lifetime receipt | A number |
|---|---:|---:|---:|---:|
| $r_1$ | 19 | 2 | 28 | 1 |
| $r_2$ | 25 | 4 | 35 | 3 |
| $r_3$ | 40 | 10 | 52 | 8 |

Suppose A is regular. Then $E=[54,56]_{131}<P$ since A8 and A9 are at 52 and 56. Put $x=[19,25]_{170}$ and $y=[25,40]_{170}$. Subtraction gives

$$r_1-r_2=2P-x,\qquad r_2-r_3=5P-y.$$

For $0<e<1$, this predicts a ratio on **one clock at 170**

$$\frac{5-2e}{2+2e}<\frac yx<\frac{5+2e}{2-2e}.$$

At 2% the bounds are $124/51$ and $18/7$. At zero the prediction is exactly $5/2$. A regular B would give 3. Even this one equality $y=3x$ would imply $P=3r_1-4r_2+r_3\le8eE$, forcing $e>1/8$. This uses no estimate of either period. With maximum deviations $X,Y$ from the two progressions, the corresponding necessary condition is $P\le8(eE+X+Y)$. The coefficients of the three pulse readings on each side have absolute sum eight.

## Sharpness and controls

The [replay](check_weak.py) checks the [dates](shared.json) against the signed books. It uses all 407 comparisons. For 0-31 and 12-31 within each arm it also identifies **every** signed entry at 131 and 170 across the two alternatives. The words and mutual reports match. It checks that both payment histories extend simultaneously to the same dates on those two readers.

* W is a nondecreasing limit at $e=1/8$. It allows ties. On each 0-31 book $P=E$.
* S has strict order at $e=1/5$.
* Normalize each assignment by setting B1 to zero and $Q=1$. Across all six books W has $(P,A1)=(8/7,10/7)$ and S has $(7/6,11/9)$.

Take a common positive fraction of S and the rest W in these units. Every required strict inequality holds. Regularity and agreement of the joined dates are preserved. Each residual divided by its own reference is continuous at W because every reference stays positive. Hence for every $e>1/8$ a sufficiently small fraction works simultaneously. At $1/8$ the strict solution is impossible.

The remaining controls assign each purchase independently. At zero residual A alone can be regular on all six books, B alone on all four 31 books, and both together on A/12-31 and C/12-31. No equality of dates across grants is required of these controls. Thus the 0-31 exclusion needs a comparison between the clocks.

Run `python3 -IBS check_weak.py` in this directory. The JSON contains dates on the sorted union of pulse receipts, reference endpoints and CSV endpoints, by reader then lifetime receipt. A and C reuse the same integers on the 31 books. The script checks the extensions using each arm's own signed order.

The purchase records locate the events. Physical periods, the rate comparison and the bound on residuals remain calibration hypotheses. The bound on just these rows cannot certify small drift over all uses of a contact. This test establishes no acceleration or curvature.

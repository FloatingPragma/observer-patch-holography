# Two first arrivals reverse order

**2b · OW-27 · bounded 1477, placement 496677.** Observers X = 3070 and Y = 2899 both see the fifth bit for the first time at their respective credits **20 and 28** in two tests. In one, X receives the bit from Y. In the other, Y receives it from X. Even the sequence of incoming masks through the stop at each station agrees between the two tests. A clock that dates the stops from those incoming masks alone, with the same alignment and gains on both copies, cannot give positive transmission times in both directions.

[Purchases](RETURN_DIFFERENCE.md) · [Active records](return_difference.json.gz) · [Untreated records](pair_mark.json.gz) · [Replay](front_axis.py)

## Which readings compare?

Use the immediate references and omit the extra grant at 3253. Keep the same donor within each comparison. In particular **4230** keeps the same job while each setting spends three extra units at different stations. The observer pair starts at credits 16 and 26 with mask 13. Stop each at the first receipt with mask 29. Order the postings only by local succession and matching each issue to its receipt. An arrow below means the earlier observer's **very next posting** sends the mark that stops the other. The causal interval between those receipts contains only this issue. A question mark means neither order follows.

| Setting | X, Y credits | Blank, 4230 or 3633 | 1350 or 1852 |
|---|---|---|---|
| 4 | 20, 28 | Y → X | Y → X |
| 6 | 19, 28 | ? | ? |
| 8 | 19, 28 | X → Y | Y → X ordinary, ? reversed |
| 10 | 20, 28 | X → Y | ? |

Both priorities agree except where shown. On 4 and 10, X gets masks 13, 13, 13, 29 and Y gets 13, 29. The issued payments, grants and payers can distinguish the histories. This comparison was found on the existing books.

## An angular standard if the stops mark one leading front

Test the following extra interpretation on **4230**. In a common static description, keep X and Y stationary. Require each setting's two first detections to lie on one smooth leading light front across the same unique shortest optical path. The front is achronal, meaning no two of its points can be joined by a timelike path. Require the matched payments to propagate causally. No contact angle or coordinate chart is specified.

Use X's time units. Let $T>0$ be the shortest light time between the two sites, equal both ways. A leading front can separate the two detections by **at most** $T$ in either direction. Otherwise one could reach the second event from the first with time to spare. But the recorded causal chain in an arrow case requires **at least** $T$ in that direction. Equality follows. Any positive handling time between the first reception and the forwarding issue already defeats this interpretation.

Hence the front must travel along the same baseline in opposite directions on 4 and 10. In either stationary observer's local frame its directions differ by **half a turn**. The bearing on 8 must agree with 10. This conditional reading is a calibration test. Changing where the laboratory spends three grants can produce the reversal.

**A check on setting 6.** Take local dates $x_j,y_j$ at the stops from repeatable local origins before changing the purchases. Assume one relative gain $g>0$ converting Y's intervals to X's units and one offset across settings. With $d_j=g y_j-x_j$, the offset cancels in differences. Require

$$
d_8=d_{10}>d_4,\qquad
2T=d_{10}-d_4,\qquad
-1\le C_6=\frac{2d_6-d_4-d_{10}}{d_{10}-d_4}\le1.
$$

When resolved, $g=(x_8-x_{10})/(y_8-y_{10})$. If both differences vanish, retain every admissible gain. On a smooth front, $C_6$ is the mean propagation cosine along the baseline from X to Y. Indeed in static optical distance units a light front's arrival time has unit gradient. Its derivative along the path is the local cosine. Integration gives the arrival difference after aligning the two clocks, and division by $T$ gives the formula. Equality at either extreme forces the direction all along the segment. An intermediate value alone does not fix the endpoint angles. Distinct elapsed readings still have to be made.

## Where the leading-front interpretation fails

Remove the extra purchases. On all 135 delivered donors and blank, Y sees the bit at credit 27. It then sends to 2730. The marked chain runs through 2569, 2732, 2901 and 3072, back to Y at 28. **Only then** does Y send the bit that first reaches X at 18. If the two separated receipts at Y span positive proper time, this gives a timelike interval inside the causal chain. The first detections cannot lie on one achronal front, in any geometry respecting these comparisons.

Run `python3 -IBS front_axis.py` here. The fifth bit can be copied from stored reports. The reversal and the control concern first information at named observers. A free optical signal, its uninterrupted identity and a gravitational cause of any angle change remain open.

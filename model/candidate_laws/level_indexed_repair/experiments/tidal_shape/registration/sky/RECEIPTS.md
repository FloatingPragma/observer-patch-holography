# How long is one tick at 21 in ticks of 19?

**2b · OW-26 and OW-27 calibration · bounded Level 202, opening 1486.** Four comparisons through 8 put **118 ticks of 21 inside 79 ticks of 19**, and **79 ticks of 19 inside 119 ticks of 21**. The two observers can compare their clocks without knowing how long 8 waits or how 8 moves. All four orders occur together in 96 of the 992 settings. The same rate interval works on the two links in all 992.

Suppose 19 and 21 each advance by a constant proper duration per receipt. Require an effective comparison in which causal transfers between them preserve their two affine date assignments. For example, in the [plane reconstruction](../../../../openRSI/clock/returns/RADAR.md) both can be supported at fixed positions. Their proper times then equal $\int du/F$ up to origins, and u never decreases on a causal path. Write $P_i$ for the proper period at i. Under these hypotheses

$$
 \boxed{\frac{79}{119}\ \le\ \frac{P_{21}}{P_{19}}\ \le\ \frac{79}{118}} .
$$

This is about 0.664 to 0.669. The clocks’ origins cancel. The orders are measured. The proper periods and the common phase comparison are hypotheses. In particular these are receipt counts at 19, a different calibration from [equally spaced triples](../../../../openRSI/clock/returns/DEADLINES.md). No period in seconds follows.

[Adding observer 3](JOINT.md) changes the test. In 124 settings every pair admits constant receipt periods but the three together cannot. Even if 3 moves freely, two comparisons on its own clock constrain the next four intervals.

## Which entries force the bounds?

Count positive entries separately on each observer’s signed book. Match issues to receipts by occurrence on each directed link. At a payer use the last receipt before the issue, allowing arbitrary handling and transit. Each row gives a causal chain, all indices starting at one.

| Earlier receipt | Receipt at 8 | Later receipt |
|---|---:|---|
| 19, 22 | 66 | 21, 34 |
| 21, 152 | 299 | 19, 101 |
| 21, 32 | 64 | 19, 21 |
| 19, 100 | 297 | 21, 151 |

The first two rows give $118P_{21}\le79P_{19}$. The last two give $79P_{19}\le119P_{21}$. No common alignment across preparations enters this inference.

**Sharpness on these two links.** Set the dates at 19 to $60k$ and at 21 to $(40+p)j+d$. Allow a separate increasing set of dates C for 8 in each book. In the closure allow coincidences. At each endpoint the [reader](dates.py) propagates the earliest permissible date along 8’s receipts, respecting both sets of incoming bounds, and checks every outgoing upper bound. Use $(p,d)=(20/118,-40-34p)$ and $(-20/119,-40-151p)$ respectively. Intermediate assignments follow by convex combination. The strict construction below approaches either endpoint by mixing it with a positive-margin solution. This covers the projected exchanges on 19–8 and 8–21. Other links or measured intervals can narrow the set.

## Why 8 needs a correction

At 19 every receipt comes from 8. Between two successive returns 19 pays 8 one or more times. At 8 let $A_k$ be the index of the first receipt from 19 after sending return $k-1$, and $B_k$ the last receipt before sending return k. Both fall causally between receipts $k-1$ and k at 19. The [replay](dates.py) verifies the intervening issue counts on 19 and both matches on 8.

In units of one period at 19, the interval from $B_i$ to $A_j$ covers at least $j-i-1$ periods for $j>i$. The interval from $A_i$ to $B_j$ fits inside $j-i+1$ periods for $j\ge i$. These proper-time inequalities hold for supported 8 by the common phase comparison. They also hold for **8 free from early rest** in the same plane with $F\ge1$. For the lower bound use $d\tau_8=dv$ and $dv_{19}=F\,d\tau_{19}$. For the upper bound use $d\tau_8=du/F^2\le du/F=d\tau_{19}$ at corresponding phases. Both null coordinates are nondecreasing on every causal segment.

* Every book has a two-tick interval at 8 spanning at least one period at 19. Its longest tick must last at least $1/2$.
* In 896 settings the shortest tick lasts at most $1/3$. In the remaining 96 the bound never exceeds $41/122$.

Hence **no constant conversion per receipt at 8 works in any setting**, even with arbitrary waits. With just 19 as reference, a variable step in $[1/3,1/2]$ suffices in the closed timing comparison. The reader takes the maximum over all lower marks $A_k$, extending the date $k-1$ forward with slope $1/3$ and backward with slope $1/2$. It checks every $B_k$. Adding 21 tightens the requirements.

## One conversion selected by minimum variation

For this stronger test keep **the same relative origin d and rate correction p across settings**, and take 8 to be supported too. Require a margin e between a payer’s preceding receipt and the corresponding registration. Use $0\le e<5$ in the 60 units above. What is the least variation in the duration of a tick at 8, over all these books?

Put $h_j=d+jp+40-2e$. The first and last lines of the table force $h_{34},h_{151}\ge0$, charging e for each of two transfers. Hence $h_{53}\ge0$ by interpolation. A second setting, in the same first panel, supplies three more bounds.

| Cause | Consequence |
|---|---|
| Receipt 103 at 8 precedes receipt 34 at 19 | $C(103)\le2040-e$ |
| Receipt 53 at 21 precedes receipt 104 at 8 | $C(104)\ge2080+3e+h_{53}$ |
| Receipt 106 at 8 precedes receipt 35 at 19 | $C(106)\le2100-e$ |

The first step lasts at least $40+4e+h_{53}$. One of the next two lasts at most $10-2e-h_{53}/2$. Thus $e\ge5$ cannot allow strictly increasing dates. Equality at either optimal extreme requires $h_{53}=0$, which forces both endpoints of the interpolation to vanish. **This fixes $p=0$, $d=-40+2e$ and $P_{21}/P_{19}=2/3$.** At both optima the three steps are exactly $40+4e,10-2e,10-2e$. This selection uses the optimization and repeated alignment. The earlier rate interval remains the conclusion without them.

## How 8 can assign dates locally

At $e=1$, for example, start with date 1 at the first receipt. Thereafter advance by 8 per receipt, increasing the result when necessary to meet these two local lower limits.

* At the first receipt from 19 after sending it return k, reach at least $60k+1$.
* At the jth receipt from 21, reach at least $40(3j-1)-37$. On 21 the corresponding payment follows at most $3j-1$ receipts, as checked separately on its book.

This immediate rule respects all the inequalities but can take a step of 86. For the optimal version, raise each result if necessary to reach any mark one or two receipts ahead at a rate of 44 per step. This gives steps between 8 and 44. Report the revised dates after those receipts or the end of the book.

Generally use starting date e, lower step $10-2e$, upper step $40+4e$, and marks $60k+e$ and $40(3j-1)-40+3e$. The replay checks the two-step rule at $e=0,1,3,5$. For other margins interpolate the dates obtained at 0 and 5. All inequalities are affine and the endpoint at 5 allows zero steps. An alternative [table of prefixes](dates.py) achieves the extrema without later receipts on this finite catalogue. Intersect the bounds at each identical signed prefix. Work backwards from the leaves, requiring that each possible next prefix admit a permitted step. All intervals survive. Choose dates forwards from these intervals. This version uses the whole catalogue to prepare the table.

## Can the readings decide motion?

The [free relay comparison](VELOCITY.md) gives a separate test from the deadlines at 19 alone. With an independent lower bound on exposure it can exclude every free launch speed and direction. It requires no choice of clock at 8.

At $e=1$ even the corrected dates leave a choice. Use units of a 19 period. Take the three observers initially at rest on a transverse line, with each link of length $1/200$. A flat account leaves $1/60$ between each bounding pair of dates. There is room for ordered launches within $1/240$ after the previous receipt and for nonnegative waits. The first issues at 19 can start earlier.

A second account uses $F(u)=1+10^{-7}\max(0,u)$ with 19 and 21 supported. At 8 choose either supported motion or free motion from early rest. Identify the corrected dates as proper readings in each proposal. For a nonnegative reading t, supported null coordinates are both $(\exp(bt)-1)/b$ with $b=10^{-7}$. For free 8 they are $t/(1-bt)$ and t. All relevant dates are below 103. Each coordinate differs from its flat value by at most $103^2/(10^7-103)$. Even subtracting twice this error and the launch allowance from $1/60$ leaves more than $1/200$ in each coordinate. Hence causal deliveries still fit. The pulse and distances are supplied controls.

Run `python3 -IBS dates.py`. All 992 settings pass the corrected comparisons. The constants use this catalogue. No independent range, pulse, or free-motion reading entered the construction. To separate the accounts, retain the same clocks and measure the response to a separately calibrated source, including an independent motion check at 8. Orders alone leave that prediction open.

## Changing one grant

I fixed the rule above at $e=1$ with the two-receipt delay and tested it on a new run of the [three-probe preparation](../../reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/three_probes.py). Use both priorities, shifts 0 and 7, route 0, no split, spacing 2 and word 000. Request the same grant at 3 one receipt earlier, as before or one later. Predict a margin of at least one on all four directions with every step at 8 between 8 and 44. The test uses the recorded contacts to assign dates. It predicts whether the comparisons will fit, without predicting the individual contacts.

All twelve pass in both service orders. The earlier request reaches the original intake. The later one changes the books at 3, 8 and 10. All four changed signed histories at 8 are absent from the original 992. With ordinary priority the assigned dates at receipts 62, 63 and 64 increase by 28, 42 and 8 units. With reversed priority only date 64 changes, by 2. Add 42 to each receipt number for shift 7. **The books at 19 and 21 stay identical.** The change can be read at 8 and cannot be inferred from those two books alone.

Run `python3 -IBS grant.py` to check the [stored records](grant.jsonl.gz) against the [fixed comparison](grant.py). Use `python3 -IB grant.py --native` in the model environment to repeat both service orders. Each row stores the priority, shift, route, split, threshold change at 3, word and the usual three-probe outputs. A successful transfer to these four histories leaves the physical interpretation of the dates open.

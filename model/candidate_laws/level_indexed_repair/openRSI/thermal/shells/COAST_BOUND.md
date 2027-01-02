# How far could a clock stretch the coast test?

**2a and 2b · OW-26 and OW-27.** For the [two markers](TWIN_RETURN.md), a freely coasting emitter carrying the whole load would require the longest pilot interval at 4228 to exceed **50 times** the shortest on marks 9 to 16, under the price and signal hypotheses below. Two more preparations and the [longer run](LISTENER.md) raise the factor to **2,368** on marks 9 to 18. These bounds test a proposed interpretation. They do not measure a physical clock rate.

## How the load limits a change of velocity

Use the bounded 1477 experiment at placement 474962. The blank includes 186 low admissions and the twenty common grants. Let A add one at 4230, C one at 4650 and AC both. Keep the driver budget fixed within each comparison. Here A and C label seats.

Apply the [coast comparison](COAST_RATIO.md) to the same two emissions for each arm. At L (4224) and R (4228) take the ratio $g_s$ of L's reception interval to R's. Require direct signals in two fixed directions or correct their delays. The emitter must coast with the total momentum. For each of the two null projections require the positive blank total to include the full preparation with all remaining contributions nonnegative. A separately driven transmitter could break this condition.

Assume the [internal conservation tables](PRICE_BOUNDS.md) transfer componentwise from the [census](FOURTH_PRICE.md) across labels and trials. In either projection the nonnegative increments $w_u$ are harmonic at stations with three internal doors. With $m_u$ the count of the 206 admissions by station, the [endpoint balance](BALLAST.md#a-displacement-reading-to-reserve) gives their contribution $W=\sum m_u w_u$. The blank projection is at least W. No common collector price is required.

The [integer replay](coast_bound.py) checks both priorities and certifies

$$w_{4230}\le 0.02636214 W,\qquad w_{4650}\le 0.03287690 W.$$

Apply the [Green column check](PRICE_BOUNDS.md#integer-check) with three right hand sides, the full admission vector and each unit addition. At scale $10^{22}$ the three residual norms are below 7,000. At each of 322 contributing rim stations, each numerator coefficient increased by its residual bound lies below its cap times the denominator coefficient decreased by its residual bound. Sum against any nonnegative boundary prices, including the zero case.

## The dates at the two listeners

Use the first receipts of each bit from 4433 and 4437 respectively. Count payments from 4025 by intake block.

| Arm | L | R |
|---|---|---|
| Blank | 10 to 14 | 9 to 18 |
| A | 10 to 14 | 11 to 14 |
| C and AC | 9 to 14 | 10 to 14 |

The first run at budgets 48 and 60 ends at 16 with the second blank hit at R absent. The extension at 60 and 72 observes 18. Give each listener its own strictly increasing dates for pilot marks, fixed across arms. Identify receptions with those dates, excluding within-block shifts.

Stop at $j=16$, at 17 as the earliest hypothetical next mark, or at the observed 18. On R's calendar from 9 to j let H be the largest tick duration divided by the smallest. The blank interval covers A's three gaps and at least $j-12$ further gaps. The L intervals agree. Thus

$$\Delta_A=g_A/g_0-1\ge (j-12)/(3H).$$

Let $a_i,b_i$ be the two nonnegative projections added by i divided by the corresponding blank totals. Then $g_i/g_0=(1+a_i)/(1+b_i)$, so $\Delta_A\le a_A\le0.02636214$. Also $g_{AC}=g_C$. Adding the projections and cancelling gives

$$\Delta_A=\frac{b_A}{1+b_A}\Delta_C
\le \frac{0.02636214\cdot0.03287690}{1+0.02636214}.$$

| Last mark j | H must exceed using A and blank | With C and AC |
|---|---:|---:|
| 16 | 50 | 1,578 |
| 17 | 63 | 1,973 |
| 18 | 75 | 2,368 |

Run `python3 -IBS coast_bound.py` for the dates and integer bounds. The relay explanation, a load-dependent clock or motion of a separate emitter can escape the test. Neither gravitational attraction nor an absolute mass follows.

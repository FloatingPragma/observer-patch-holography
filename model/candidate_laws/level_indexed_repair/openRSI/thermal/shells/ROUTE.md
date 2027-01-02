# At which receipt will my mark come back?

**2a and 2b · OW-27 · bounded Level 202 opening 1486.** After one initial probe, two returns at observer 19 give a rule predicting the next **48 return numbers**. The initial probe fails the rule. This is a retrospective test on the [registered histories](fronts.json.gz). We selected the preparation, route and starting point after inspecting returns. The later readings check the formula on this sequence. They provide no independent trial of that selection.

## What counts as a return?

Use command 1. At clearance purchase 520 each at 3 and 10 together. Follow $19\to8\to3\to10\to23\to40$ and the reverse route. Number each observer's receipts from one at the cut. Start at receipt $i$ of 19 immediately before its issue to 8. Match each payment by directed ordinal and take the first onward issue at each relay. Require that 40 first learns the exact mark of $i$ at the resulting receipt $j$, and 19 first learns the exact mark of $j$ at the return $k$. A later mark can overtake the one sought. Retain every attempt.

Let $f_u$ be the raw latest count delivered from the opposite endpoint. Try additive dates in common units with $c>0$ and free origins,

$$
T_{19}(i)=i+c f_{19}(i),\qquad T_{40}(j)=f_{40}(j)+cj .
$$

For a fresh mark, the sender's index cancels in the one-way difference. Within either direction repetition of a fixed delay alone cannot select c. A return uses both weights on one book.

| Probe | $i,j,k$ | Elapsed reading at 19 |
|---|---|---|
| Initial | 2, 4, 5 | $3+3c$ |
| Next | 5, 7, 9 | $4+3c$ |
| Following | 8, 10, 11 | $3+6c$ |

Try equal elapsed readings on the latter two, despite different handling. This fixes **$c=1/3$ and a duration of 5**. Both turns give $j=i+2$. Keep that empirical rule too. At launch, 19 knows its current mark and the supplied starting count $b$ at 40. Since $f_{19}(k)=b+j$, predict

$$
k=i+5-(b+i+2-f_{19}(i))/3 .
$$

The [reader](route.py) checks both indices at $i=11,14,\ldots,152$ using no later mark as input. Both intake priorities and all three successive exposures agree. The last launch at 155 has no complete echo in the exposure.

**Why so many hits?** In the [balanced recurrence](WARNING.md), let $h$ and $b$ be the previous and current late-return bits. From launch 5 onward, the formula predicts $k=i+4-h$ and the endpoint marks give $k=i+3+b$. It works exactly when the bit flips. The repeating 0101 pattern at 3 and 10 accounts for the streak.

## What breaks the rule?

**Placement.** Change the payers in the [3,120 per payer records](both.json.gz). Check the [same 300 launches](BOTH_PLAN.md) from 5 through 902 per priority. The first column follows the marks by any path. The next two require the exact relay sequence above. Both priorities give these counts.

| Payers | Correct by endpoint marks | Correct on fixed route | No exact echo on fixed route |
|---|---:|---:|---:|
| 3 and 10 | 300 | 300 | 0 |
| 3 and 38 | 300 | 300 | 0 |
| 21 and 10 | 150 | 75 | 75 |
| 21 and 38 | 0 | 0 | 300 |

At 21 and 38 every endpoint return disagrees with the formula. None completes the specified route with fresh marks on both legs.

* **Same handling.** Probes 2 and 8 have identical signed entries from the beginning of each incoming group through the onward issue, including the matched receipt's position. In route order the complete payer groups are (8), (3,19), (8,10), (3,23), (10) outward and (23), (10,40), (3,23), (10), (3) back at ordinary priority. Reverse each pair at reversed priority. Their durations differ by $3c$ for every positive c. The formula predicts the first return at 6. It arrives at 5.
* **Funding.** Put $X=104,208,\ldots,936$ at 3 and the rest of 1,040 at 10. The same initial mismatch holds in all 54 comparisons. At $X=312$ the absolute marks at 19 receipts 2, 5, 8, 11 are $(123,126,126,132)$, then the same list plus 180 and plus 360. No clipping enters. Counting consecutive price-5 echoes from launch 5 until any miss or incomplete echo gives respectively **8, 19, 30, 40, 50, 40, 29, 19, 8**. At $X=104$ launch 29 returns at 32 with price 4.
* **Other end.** For balanced command 1, all 26 exact echoes from 40 have price 4. The other 26 attempts lack an exact echo within the cut. On balanced command 0, 19 has 25 exact echoes of price 4 and 27 other attempts. At 40 the 51 exact prices alternate $11/3$ and 4, followed by one incomplete attempt.

These elapsed readings include handling. Equal prices are a tested calibration choice. The records supply no direct proper duration, freely travelling light or bearing. Run `python3 -IBS route.py` here. See also [delay bounds on command 0](LATENCY.md).

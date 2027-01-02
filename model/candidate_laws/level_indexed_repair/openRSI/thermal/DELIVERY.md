# Can 19 tell whether the next delivery to 40 took longer?

**2b · OW-27 · Level 202 opening 1486, command 1.** On both priorities, observer 19 encloses 426 dispatch gaps at 23 inside 63 of its own receipt gaps. At 40 the matching deliveries span 142 receipt gaps. This provides a test for a change of delay on one contact. Deciding its sign requires an independent clock comparison. For a serially timed experiment even constant delays can explain every receipt.

[Signed books](cycles.json.gz) · [Acquisition](PAYMENTS.md) · [Clock comparison](RATE_TRANSFER.md) · [Exact replay](delivery_window.py)

## Two intervals that can be compared without a common origin

Use the first lap of 1,040 single admissions at 10. Write $A_i$ and $B_j$ for receipt numbers at 19 and 40. Write $S_j$ for the dispatch from 23 matched to $B_j$. Match payments by contact and occurrence. The replay checks three paths using only local entries and earlier dispatches.

| From | Via | To |
|---|---|---|
| $A_{26}$ | 8, 21, 38, 23 | $S_{58}$, then $B_{58}$ |
| $S_{200}$ | a later dispatch at 23, then 10, 3, 8 | $A_{89}$ |
| $B_{193}$ | 23, 10, 23, 38, 21, 8 | $A_{86}$ |

The first two paths give $A_{26}<S_{58}<S_{200}<A_{89}$. The dispatches are entries 344 and 1196 at 23, issues 172 and 598. These endpoints and the nesting hold before any clock calibration.

Choose a proposed comparison of intervals in the same units. Suppose local order is strict and every working dispatch takes at least $h>0$ to register. Write $d_j=B_j-S_j$ for the total delay, including registration. Each side of the nested interval contains four transfers and positive local gaps. Hence

$$
d_{200}-d_{58}
=(B_{200}-B_{58})-(S_{200}-S_{58})
>(B_{200}-B_{58})-(A_{89}-A_{26})+8h .
$$

Only elapsed intervals enter. A direct test transfers the two spans at 19 and 40, predicts a bound and opens the dispatch interval at 23. Uncertain conversions require the smallest right hand side across the joint calibration errors. With no positive lower bound use $h=0$ in this necessary inequality.

## How precise must the comparison be?

In the [bounded phase repeat model](RATE_TRANSFER.md), take nominal dates $9i$ and $4j+b$ with errors at most $9\epsilon$ and $4\epsilon$. The ratio follows in that model's repeat limit. The tolerance is a hypothesis. Put $t=26\epsilon$. The two nominal intervals differ by $142\cdot4-63\cdot9=1$. The first and third paths require at least five and seven transfers, respectively. Their nominal spans cancel since $135\cdot4=60\cdot9$. Thus

$$
 d_{200}-d_{58}>1-t+8h,\qquad 12h<t.
$$

On signed order alone, for $0<t\le26/25$ the exact feasibility test with $|d_{200}-d_{58}|\le w$ and $w\ge0$ is **both** $12h<t$ and $w>1-t+8h$. At 4% a repeated delay works for $h=1/500$. At $h=1/100$ the increase must exceed $1/25$. The replay fits an increase of $1/20$ by changing just the 200th delivery to 40 on each lap. All these figures are in comparison units. A change of registration alone could give that result.

**Why the bounds are sharp.** Temporarily permit weak local order and zero delays on the boundary. Set every working delay to $h$ except the one named above, which takes $h+x$. The replay assigns dates to all eight books at the vertices of the two planar pieces of $x=\max(0,1-t+8h)$.

| $t$ | $h$ | $x$ | $b$ |
|---:|---:|---:|---:|
| 0 | 0 | 1 | 2 |
| 1 | 0 | 0 | 3/2 |
| 26/25 | 0 | 0 | 3/2 |
| 26/25 | 1/200 | 0 | 301/200 |
| 26/25 | 13/150 | 49/75 | 287/150 |

Process the single journeys in file order. Give each issue and receipt the earliest pair of dates respecting the local predecessors, delay and lower clock window. The replay checks the upper windows and checks that the second lap's assignment repeats translated by 864 on the next lap. File order is a traversal for constructing dates. Only local order and payment edges constrain those dates.

Convex combinations preserve all weak inequalities on each planar piece. For strict feasibility mix in a small positive weight of the strict witness $(t,h,x,b)=(26/25,1/500,0,3/2)$. More precisely, subtract that weight times its $(t,h,0)$ from the target $(t,h,w)$ and divide by the remaining weight. For sufficiently small weight the residual still has $0<t\le26/25$, $h>0$, $12h<t$, $w\ge0$ and $w>1-t+8h$. Use the planar construction there, then mix. Every local gap is positive and the increase is within budget.

## What if the laboratory's clearances must also be dated?

The runs pay one unit after each clearance. If each next admission has to occur later in the same comparison than completion of the preceding journey, there is a stronger order. Now $A_{30}$ precedes $B_{66}$ across two working transfers and $B_{207}$ precedes $A_{92}$ across three. These imply **$26\epsilon>6+5h$**. Thus the 4% choices fail for this interpretation. With vanishing lower bound the sharp infimum is $3/13$. The replay gives a weak boundary assignment and a strict 24% one at $h=1/100$ with equal delays. Interpolation gives the infimum.

There is a general reason for caution. In this serial order each working dispatch is immediately followed by its receipt. In any feasible assignment with a minimum delay $h>0$, slide each dispatch later to exactly $h$ before the same receipt. No intervening event is crossed. Every receipt date stays fixed. Thus **even exact receipt dates cannot force variable delivery delays in the serial comparison** when dispatch dates and handling times are free. An independently timed dispatch interval can break this ambiguity. Neither interpretation by itself measures a gravitational delay or bending.

Run **python3 -IBS delivery_window.py** with [rate_transfer.py](rate_transfer.py), [standalone.py](standalone.py) and the signed books next to it. This is a retrospective check of the recorded cycles.

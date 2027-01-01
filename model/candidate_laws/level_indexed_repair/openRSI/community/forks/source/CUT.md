# Two counts at 38 predict the purchase

**2a and 2b · [Source experiment](README.md) · [Replay](cut.py).** Use the [same signed release](../doors.gz). Give 38 the preparation budget of 14,000,000 extra units at one home, settlement and a bound of seventeen working and feeding homes in all. Assume a tree with reciprocal links, one resident per home and three cyclic issue doors apiece, with each unused door collecting. Allow arbitrary initial hands, unknown branching, an unknown source site and arbitrary service order. All received surplus is issued by settlement.

On its own book from opening to settlement, 38 counts **53,008 receipts from 35** and **23,886 issues to 35**. These two numbers determine the whole tree and the position of the source up to exchanges of children. The inferred branch ratios predict the two work matrices and their fourteen principal minors. To assign names to the directions, identify the smaller outgoing branch at 38 as 37 and the smaller at 33 as 0. The [comparison with the measured contact survey](README.md) also uses the registration and the net expenditure rule there.

## A finite error bound

Cut one link. On either side let $I$ be the number of payments entering from the cut and $O$ the number sent back. At a missing child set $r=g=0$. At a worker whose children have coefficients $r_i,g_i$, put
$$
 r=1/(3-r_1-r_2),\qquad g=r(b+g_1+g_2)
$$
where $b=1$ just at the source and zero elsewhere. Induction gives $0\le r<1/2$. For $S$ the original deposit, write $O=r I+gS+e$.

Divide this worker's total issues by three to get $t$. Its three door totals are $t+\epsilon_j$, with $j=0$ towards the cut. Cyclic service gives $|\epsilon_j|\le 2/3$ and $\sum \epsilon_j=0$. Conservation gives
$$
 e=\epsilon_0+r\sum_{i=1}^2 r_i\epsilon_i+r(e_1+e_2).
$$
The first two terms together form a convex combination of $\epsilon_0,-\epsilon_2,-\epsilon_1$ with weights $1-r(r_1+r_2),rr_1,rr_2$. Thus $|e|\le E(n)$ on a side of $n$ homes where
$$
 E(0)=0,\qquad E(n)=2/3+\tfrac12\max_{i+j=n-1}(E(i)+E(j)).
$$
On a complete turn purchase all errors vanish exactly.

## Identification

The net flow places the only source on the 35 side. Enumerate unordered pairs of child trees and all source placements, accepting the necessary bound $|O-rI-gS|\le E(n)$.

1. No marked tree of at most six homes passes at 35. At most ten remain on the 38 side.
2. Exactly one unmarked tree of size at most ten passes on the 38 side. It has ten homes and $r=7563/16784$. The discrepancy is $195/1049$. The next smallest discrepancy, $183/67$, exceeds even $E(10)=9/4$.
3. On the seven remaining homes exactly one marked tree passes at 35. It gives $r=144/329$, $g=1/329$ and discrepancy $48/329$.

The surviving shapes are the [registered tree](../README.md) with the source at the end of the feeding path. In particular the arms at 33 have two and five homes with ratios $3/8$ and $55/141$. At 38 the leaf has ratio $1/3$. The replay checks the four predictions against the independent purchases. Uniqueness uses the existence of the actual settled tree. The error bound alone is only a necessary test.

## A larger tree can give the same counts

Allow one more home. Extend 1 by a leaf at its first door. Change initial hands in the 33 branch as in the replay. Iterating cumulative payments from the same single deposit until all surplus has left gives **all six** of 38's original directed totals. The ratio from the 96 branch changes because the arm under 1 now returns $3/8$ instead of $1/3$. This is a competing tree and initialisation in the counting model. It makes no claim of preserving the Level 2 embedding, seed, or order of receipts. A purchased response or an ordered reply test can resolve more than these totals.

Run `python3 -IBS cut.py`.

## One more comparison rules out the extra home

Keep the single source budget known and raise the limit to eighteen homes. Testing size eight gives **no** additional source branch. At size eleven on the passive side exactly one more shape passes the flow bound. Its ratio is $2199/4880$. It is precisely the extension by one leaf above. Thus the two original counts leave just these two shapes. At 38 take the branch with 10,687 receipts from 33 on 23,885 calls to it. A leaf cannot give so many returns. For the following comparison require separated calls into the branch, as on the [registered release](../README.md#how-to-repeat-the-checks). A successful call gives the next receipt at 38. Thus each interval between two successive replies spans three local receipt gaps per call.

**At the 94th receipt from 33, count to the 95th.** The registered 38 reads nine receipt gaps. Every surviving larger branch gives three or six, even with arbitrary initial hands and cyclic orders. This is the first individual interval since opening for which the two totals on this link exclude every version of the larger branch. Both priorities agree. The test uses final totals and an earlier interval retrospectively.

Here is the [finite elimination](rival.py). Orient each worker to its parent. For each child $i$ write $R_i(n)$ for its number of returns on $n$ calls, zero for a collector. Let $z_i$ be one when that door comes before the first issue to the parent, zero otherwise. On the $(k+1)$st issue to the parent the worker has visited that door $k+z_i$ times. Thus the required number of calls into this worker is
$$
T_{k+1}=k+1+\sum_i(k+z_i-R_i(k+z_i)).
$$
Each child reply saves one incoming call. Count how many of these increasing thresholds are at most $n$ to obtain the next return function. The registered cyclic order allows three starting positions at each worker. If order is free, all four binary pairs are possible. This counts offsets, grouping orders with identical effects.

The [period formula](../THEOREM.md#counting-on-two-clocks) on the larger branch gives 123 calls at 96 and eight at 0. By 300 calls at either, even the deepest descendant has issued. Each descent guarantees at least one third of the parent calls rounded down. After a completed call, mutually facing last issues are impossible since the later payment would have forced a further issue by its recipient. Thus the lists are recurrent there and complete periods extend the tables exactly. At 33 keep
$$
T_{10687}\le23885<T_{10688}.
$$
With the displayed door orders this keeps 676 of 19,683 assignments. With free order it keeps 3,654 of 262,144. Both give the same 256 distinct prefixes through gap 471. With the totals fixed, a consecutive prefix from the first reply needs 48 gaps to exclude them all. A prefix starting at reply 301 needs twelve. The single interval at 94 suffices if individual gaps may be selected. These are bounds on the branch test using the specified readings.

## When those totals are withheld

On recurrent gaps alone the two layouts can agree for **170** successive gaps, with disjoint words at 171. The [child reply construction](../PULSES.md#forecast-before-the-first-call) gives one cycle of 1,128 turns on the original side and three of 984 on the larger one. They share eight length-170 words. Starting at receipt 301 from 33, the actual word is one of them. For the next gap every matching larger phase predicts six local receipts. The observed gap is nine. Those phases fail the joint test with the totals above. This is why the two durations of observation have different bounds.

Run `python3 -IBS rival.py`. The identification uses a single source of specified strength, the size limit, reciprocal tree service and the stated comparison protocol. It excludes no general account of spacetime. [Given the layout, what can 38 predict about the actual remote paths?](SHARP.md)

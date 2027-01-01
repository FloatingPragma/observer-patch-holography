# How much of the census is missing?

**2a and 2b · A3 on a finite tree.** Each worker has three cyclic doors. One points to its parent. The other two lead to children or to collection. The root receives successive single payments from outside through its parent link. Each worker has a resident unit. Require the entire trip to clear before the next payment, with no other funding. Each receipt therefore leads to one issue. A payment back to the external parent ends the trip.

Read each worker's last numbered issue just before each root entrance. A legal list has no pair of neighbours last paying one another. These lists are exactly the acyclic ones on a tree. They all occur as possible recurrent records, as proved below. The target census gives each legal list equal weight. Use actual reports after all workers have issued.

**Single cycle.** On one whole recurring cycle there is a necessary and sufficient test for the target census. Each worker with two children counts turns $N$, replies $A,B$ from the two children and turns $C$ with both replies. Check
$$
                       NC=AB
$$
at **every** such worker. Each uses its own book. A turn starts just after paying the parent and includes the next payment to the parent. For each child, mark a reply if the next receipt after sending to that child comes from it. A loss instead requires fresh funding from the parent. Use complete turns cyclically, including the join across the end of the period. There is no shared duration.

**Mixtures.** Give any weights to the cycles and count every entrance equally within each. This describes every invariant entrance distribution $P$. Let $U$ denote the target census. At each fork $v$ take the two complete lists $X_v,Y_v$ in the child branches just after the worker pays its parent, once per turn. Match the payments retrospectively by directed ordinal. Then in nats
$$
 \boxed{D(P\Vert U)=\ln|\operatorname{supp}U|-H(P)
                 =\sum_v I(X_v;Y_v).}
$$
Each information uses the distribution on that fork's **turns**. The reference is achieved exactly when the two lists are independent at every fork. For mixtures the reply bits alone can miss the entire discrepancy. [Measured example](#opposite-exits-after-pooling).

## Counting on two clocks

For a branch let $m$ be its period in incoming payments, $k$ the number paid back to the parent per period and $s$ its number of distinct cycles. For an empty child slot use $(1,0,1)$. Write $a,b$ for the two child periods, $p,q$ for their reply counts and $s_1,s_2$ for their cycle counts. Put $g=\gcd(a,b)$ and $L=ab/g$.

Consider the cuts at which this worker last paid its parent. Every legal pair of child lists is allowed there. During the following turn the worker invokes each slot once in the same order. Each child proceeds by one entrance. A child excursion has no other route back and ends at the parent or a collector by induction from the leaves. Each loss costs one new entrance. Thus the turn takes $3-i-j$ entrances where $i,j$ are its two reply bits. This generalizes the [coprime construction](../TREES.md#eleven-answers-identify-the-opening).

By induction both child advances are permutations. The pair returns for the first time in $L$ turns. Every pair of child cycles therefore gives $g$ cycles. Summing the entrance counts over those turns gives
$$
 k=L,\qquad m=3L-pL/a-qL/b,\qquad s=s_1s_2g.
$$
In particular every cycle here has **the same length**. The base case of two empty slots gives three entrances and one return.

To see that the cycles exhaust the legal lists, consider the intervening cuts. The worker last paid a particular child or outlet and that attempt was a loss. For a child the last door there must point away from the worker, which is exactly the legality constraint. Invert the advances of the slots already used in this turn to recover the unique starting pair. The slot just used really did lose, since its final issue went elsewhere. An outlet always loses. This gives every intervening legal list once, even when two doors share the same collector. A fresh trip preserves legality because a payment to another worker forces a later departure there before clearance.

## Why relative entropy adds

At the parent-payment cuts let $Q$ be the joint law of the two lists, counting turns. The uniform reference induces $U_1\otimes U_2$ there. Conditioning on this cut preserves each cycle's weight under either law, since the proportion $L/m$ is common. Within a cycle both laws give equal weights to its entrances, and within its section both give equal weights to its turns. Both divergences below therefore reduce to the same relative entropy of the cycle weights against uniform cycle weights.
$$
\begin{aligned}
 D(P\Vert U)&=D(Q\Vert U_1\otimes U_2)\\
 &=I_Q(X;Y)+D(Q_1\Vert U_1)+D(Q_2\Vert U_2).
\end{aligned}
$$
A child receives its single input once per turn and is unchanged up to that input, so $Q_i$ is its invariant entrance law. Recurse. The term for an empty slot vanishes. Sampling a turn by taking the turn containing a uniformly chosen entrance would weight it by $3-i-j$ and can give a different answer.

On one cycle the pair is uniform on $L$ positions with uniform marginals of sizes $a,b$. Thus its contribution is $\ln g$. The entropy lost over the whole tree is $\ln s$. In particular the [twelve observers](README.md) lose $\ln3$ at 129 and $\ln2$ at 33 in the control. At 35 and 38 the contributions vanish.

## Why the two bits suffice on a single cycle

If all $g=1$, every pair of child phases occurs. Their reply bits are independent. Conversely take a lowest fork with $g>1$. Below it all periods have reply fractions in lowest terms. Indeed for coprime child periods the new numerator and denominator are $ab$ and $3ab-pb-qa$. Reduction of the latter modulo each child period proves the assertion by induction. Consequently at that lowest fork, independence on one cycle would require
$$
               L\,\frac pa\,\frac qb=\frac{pq}{g}
$$
double replies. This is not an integer since both numerators are coprime to $g$. Sampling a whole number of copies of the same cycle preserves the failed frequency test. A passing test at an ancestor alone says nothing about this failure.

## Opposite exits after pooling

Use [the deposit of 10,800 at 12](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/ENTRIES.md) and the [signed books](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/entries.json.gz) for both inlet priorities. Take one complete cycle after the first 66 entries from 2 to 7. At 0 count replies from 65 and 33 on the same turn. Independently follow each trip beginning $7,0,65,0,33$ and record which door 33 uses next.

| Preparation | Entrances | Turns at 0 | Replies from 65, 33 | Both | Counts for doors 0, 1, 2 |
|---|---:|---:|---|---:|---|
| With 38, all three seeds separately | 141 | 24 | 8, 9 | 3 | 3, 3, 2 |
| Without 38, seed 1477 | 18 | 3 | 1, 1 | 0 | 0, 1, 0 |
| Without 38, seed 1901 | 18 | 3 | 1, 1 | 0 | 1, 0, 0 |
| Without 38, seed 2026 | 18 | 3 | 1, 1 | 1 | 0, 0, 1 |

With 38 the two branches have periods three and eight. Of the six departures from the four homes, half use door 1 to 38. Door 2 continues inside. This resolves the [exit question](../../shared_entropy/README.md) for this entry stream. The earlier four-buyer grant protocol remains separate.

Without 38 there are three cycles. Mix two copies of 1477 with one of 2026, then substitute 1901 for 1477. Both give $N=9,A=B=3,C=1$ at the only fork. The second-door fraction among departures is **one versus zero**. Each mixture misses one cycle and has divergence $(2/3)\ln2$ from uniform. The weights are supplied. The [replay](mixtures.py) checks the receipts, the different cycles and the exits. On the [two-buyer loop](../../shared_entropy/FORK.md) even the first outbound door can leave a later reply uncertain.

# Can a change of scale hide a change of timing?

**2a and 2b · six local books, bounded Level 202.** At the cut with 57 receipts at 18, take the [same twelve buyers](GAPS.md#the-record) and the [first complete turns](../../experiments/tidal_shape/loops/SOURCE.md#repeat-with-the-same-twelve-payers) at 5, 12, 27, 46, 31 and 14. A test of common directed delays can tolerate **different overall scales on the three preparations** and arbitrary additional costs specific to each sending or receiving observer on each preparation. The key is to compare two sums on the same six stations.

For the adjacent issue or receipt intervals in these sums, suppose the longest interval on each preparation is at most $r$ times the shortest on that preparation. Sixteen intervals enter on A and C, seventeen on B. Each observer may have a different time origin. Durations within a preparation must be expressed in comparable units. A common delay table with the stated freedoms is impossible for

$$
 1\le r<r_*=\frac{1+\sqrt{13}}4=1.1513878\ldots .
$$

The bound is sharp on the matched turns. The receipt order does not establish the bound on durations. An [explicit control](#an-order-control) fits even a single common travel time when clock shapes are unconstrained.

## Two comparisons with separate roles for each reader

Let $d(u,v)$ be the matched arrival date at $v$ minus the issue date at $u$. Use each directed contact on the circuit once. Define

$$
\begin{aligned}
 T &=d(12,5)-d(14,5)+d(14,31)-d(46,31)+d(46,27)-d(12,27),\\
 S &=d(5,12)-d(5,14)+d(31,14)-d(31,46)+d(27,46)-d(27,12).
\end{aligned}
$$

The usual oriented difference is $S-T$. In $T$ only even senders and odd receivers appear. In $S$ the roles are exchanged. The two sets of six edges are disjoint. Each station enters once with either sign in its own role. Thus adding any delay depending only on the sender or only on the receiver has no effect on either sum. The calculation can be done entirely with local differences.

Write $a_u,b_u$ for the first and second gaps within $u$'s triple of issues, $k_u,l_u$ for the first and second gaps within its receipts. On odd stations the issues come first, on even stations the receipts come first. Match the first such blocks after the cut. No interval between blocks is used. The actual [records](../../experiments/tidal_shape/loops/source.json.gz) give

$$
\begin{aligned}
 T&=-l_5-b_{14}-k_{31}-a_{46}+k_{27}+l_{27}+P_{12},\\
 S&=b_5-k_{12}-l_{12}+a_{31}+k_{14}+l_{14}-k_{46}-a_{27}-b_{27}.
\end{aligned}
$$

Here $P_{12}=I_{12}(27)-I_{12}(5)$ uses the two **issue** dates at 12. It equals $-b_{12}$ on A and C, and $a_{12}+b_{12}$ on B. Thus $T$ tests an implication independent of the incoming spacings at 12. If the six remote gaps in $T$ transfer in common units across the purchases, $T_A<T_B$ for every increasing local clock at 12. The next calculation drops that transfer condition.

## What can be fitted?

Test the model
$$
 d_j(u,v)=c_j L(u,v)+p_j(u)+q_j(v),\qquad c_j>0,\qquad j\in\{A,B,C\}.
$$
No reciprocity of $L$ is needed. The **same** $c_j$ multiplies both directions within an arm. The addends may differ between preparations, stations and roles. It follows that $(T_j,S_j)$ must all be positive multiples of a common vector. Conversely that condition suffices on these edges. After rescaling, the residual on each of the two six-cycles has zero alternating sum. Choose an initial vertex cost and solve successively for the other five costs by subtracting the previous cost from the residual on the shared edge. The sixth equation holds by the zero sum. The two cycles use disjoint sets of roles, so both solutions coexist. This argument permits signed corrections about a reference. A large common flight offset and large available inter-block times permit positive durations in the witnesses below.

Normalize the shortest used gap on each arm to one. The two sums use disjoint variables, so each of the following closed bounds is independently attainable.

| Preparation | T | S |
|---|---|---|
| A and C | $[2-5r,2r-5]$ | $[4-5r,4r-5]$ |
| B | $[4-4r,4r-4]$ | $[4-5r,4r-5]$ |

For $r<5/4$, $S$ is negative on all preparations. A common vector requires negative $T_B$ too. Therefore
$$
 \frac{T_A}{S_A}\ \ge\ \frac{5-2r}{5r-4},
 \qquad
 \frac{T_B}{S_B}\ \le\ \frac{4(r-1)}{5-4r}.
$$
The bounds are separated precisely while $3+2r-4r^2>0$. At $r_*$ choose the indicated endpoints for both ratios and give C the A dates. For each upper endpoint place the positive terms at $r_*$ and the negative terms at one. Reverse this for each lower endpoint. The vectors are then positively proportional. To realize the readings put odd issues at the beginning of a long period, even issues half a period later and receipts a quarter period after the relevant issue block begins. Within each block use the chosen gaps. All arrivals follow their issues and repeating the period preserves the second turn. If nonnegative additive costs are required, choose a common positive table by adding a fixed constant to the representative vector of edge delays. Increase each arm's receipt-block offset as needed to add an arbitrarily large common positive residual on its edges, then distribute this increase between the role costs. This does not change either comparison.

On B alone reciprocity of the **total** durations would imply $S=T$. The intervals are disjoint for $r<9/8$ and first meet at $9/8$. Equal sums are also sufficient after choosing origins on this isolated circuit. Solve successively for the clock shifts equating opposite directed times, using half their difference on each link. The sum around the cycle is zero. Each corrected duration is the positive mean of the two original ones. Arbitrary door-specific delays can absorb the change. Separate positive gains for the two cycles preserve only their signs and zeros. At $r=1$ the zero on B still excludes that account. At any $r>1$ the intervals admit negative S and T on all three arms.

## An order control

Here is a counterexample to any inference of unequal travel times from the order alone on these records. On every replayed issuing block $h$ assign the $k$th issue there at station $u$ the trial date $4000h+3u+k$, counting $k$ from zero. Assign **every nonsink payment the same duration 2000**. All issue offsets lie below 2000. All receipts occur before the next block and appear in the required order at each receiver. The [check](gaps.py) constructs the dates and reproduces every local word through settlement, including the controls with only six buyers and with just two units at 12, on all three preparations.

The integers are one mathematical witness to feasibility. They give no preferred physical date to an address or service block. The observer measurements here are the archived books. Testing the scale model requires an independent calibration of those within-block intervals or of the two contrasts. The [37-delivery test](GAPS.md) instead requires no comparison of tick lengths between observers. Neither inference identifies null propagation, a source of gravity or a rotating array.

Run `python3 -IBS gaps.py` here to read the payments and check the coefficients, the threshold bracket, the clock constraints and the equal-duration control.

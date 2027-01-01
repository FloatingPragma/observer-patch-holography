# From local matches to duration ratios

**Scope.** Use the [moved q97 purchases](../../CLOCK.md#what-was-measured) and the follow-ups in the [experiment](README.md). A worker with a resident must serve after an intake before receiving again. For an initially empty worker discard its first receipt from the timing comparison. Later consecutive receipts belong to one intake. Match each issue and receipt by contact and ordinal. Take the first up to three issues after an intake and identify the close containing each delivery. Keep the full local orders.

For the timing hypothesis use a separate origin and positive conversion of durations at every observer. Each selected arrow from a close $a$ of $u$ to a close $b$ of $v$ gives

$$t_b-t_a=d_{uv}>0.$$

The same directed contact repeats its delay within the experiment being compared. This includes waiting until issue, flight and waiting for intake close. Some contacts carry successive payments in different positions. Repetition is a physical assumption. Each $t$ is a comparison coordinate assigned to a named local entry. No clock at that coordinate is required.

## Three returns

Let $r_{uv}=d_{uv}+d_{vu}$, $R=r_{0,5}$ and write $[i,j]_u$ for the elapsed interval at $u$ in comparable units. The [old comparison](../EDGE.md) gives $[3,5]_{233}=10R$. From 233’s close 4 through its close 5 the signed payments give a path

$$
233[4]\to186[11]\to149[k]\to112[34]\to81[49]
\to112[36]\to149[19]\to186[12]\to233[5],
$$

where $k=17$ on A and 18 on B. The old equations already fix $r_{81,112}=r_{112,149}=r_{145,186}=R$. Thus

$$
[4,5]_{233}=2R+r_{149,186}+r_{186,233}.
$$

The [reader](check.py) checks these old identities by integer elimination on the original matched arrows before using any additional payment. The extra test gives 186 two units at credit 15. It pays 233, 145 and 149. At the new receipts 233[6], 145[23] and 149[23], give the payees one, two and two extra units respectively. Their three replies all reach 186 through close 18. Therefore

$$
[15,18]_{186}=r_{145,186}=r_{149,186}=r_{186,233}.
$$

The second interval at 233 in the split is $4R$, leaving $6R$ for the first. Only the **sum** of the last two round costs needs to equal twice the reference in the earlier experiment for this split. Without the two units at 149, only 145 and 233 answer immediately at the same close. The remaining equations leave the split free. Giving only 186 ten extra units at credit 15 also fixes the split on the full extended records. Nine fail in that comparison.

## How much clock memory?

Launch three perfectly distinguishable labels at 233’s close 3 on separate copies. Require one uninterrupted unitary group and one fixed measurement, with the label advancing by one modulo three at closes 4 and 5. At the measured-premise split the times from launch are $0,6R,10R$. A three-dimensional clock would implement one cyclic shift at both $6R$ and $4R$ since the three outcome spaces are lines. At $12R$ two shifts and three shifts would have to agree.

For the stronger bound use $U$ for a step of $2R$. Choose one unit vector from each launch support. Perfect recovery puts vectors with different labels in orthogonal spaces, even for a general measurement, by its eigenvalue-one and zero conditions. In dimension at most five at least one label space must be a line. Call it 0 and its launch vector $v$. The other launch vectors are proportional to $U^{-5}v$ for label 1 and $U^{-3}v$ for label 2. Thus among the powers of $U$ on $v$ the following exponents give definite answers.

| Answer | Exponents |
|---|---|
| 0 | 0 |
| 1 | −5, 3, 2 |
| 2 | −3, 5, −2 |

Differences between unlike labels include 2 through 6. Hence the Gram matrix of $v,Uv,\ldots,U^6v$ is tridiagonal with unit diagonal and constant upper diagonal. If the upper diagonal vanishes its rank is seven. Otherwise each entry in a kernel vector is determined by the first using the successive rows. The rank is at least six, a contradiction.

For attainment use a six-state cyclic shift per $2R$, launch at positions 0, 2 and 4, and read the integer part of position divided by two. Shifting by three and five positions gives the required answers. Diagonalizing the shift and choosing real eigenphases gives a continuous generator. This is a minimum for **these three stops only**. Neither the preparation nor the isolated evolution was measured.

## Two stops on each clock

In the follow-up call the two closes of each participant $u_1,u_2$. The signed books show, in one orientation of every edge,

$$u_1\to v_1\to u_2\to v_2.$$

The two payments from $u$ to $v$ have the same price under repetition. Subtraction gives $t_{v_2}-t_{v_1}=t_{u_2}-t_{u_1}=r_{uv}$. Connectivity gives one round length $R'$ across all participants. For any joint comparison of dates set $h_u=t_{u_1}$. Then $d'_{uv}=h_v-h_u$ on the first arrow and $d'_{vu}=R'+h_u-h_v$ on the reverse. The contact graph is bipartite. Here the orientation comes from the order of first closes and can vary between edges.

To see the stronger half-round statement, the first arrival at each participant propagates to every neighbour on its next service because it can pay all three doors. Either endpoint’s first intake must occur within one alternating visit of the other’s, and the two are on opposite lanes. Consequently the orientations advance by one along an integer height $n_u$. This fact is also tested by solving the signed edge equations with unit increment. Subtract $n_u/2$ from $h_u/R'$ to get offsets $p_u$. On both directions

$$d'_{uv}/R'=1/2+p_v-p_u.$$

This argument uses the height only to show a signed sum vanishes. No visit is treated as an observed time. In particular the follow-up alone identifies every round and every normalized signed circuit cost on the participating graph. It need not fix one-way durations individually.

## Which comparisons have to transfer?

Normalize by the round on 0–5 separately for each drive. For each old directed contact subtract its new normalized cost from its old one. The sums of these differences around all signed circuits vanish exactly when the difference on $u\to v$ is $b_v-b_u$ for a function on the observers. To prove this, integrate along any spanning tree, using a minus sign for an arrow traversed backwards. Each remaining edge closes a circuit, giving the required formula on that edge. Opposite directed contacts are distinct variables.

Such a change can be absorbed in the individual origins and leaves all local gaps unchanged. Conversely, if two assignments agree on all consecutive gaps, their dates differ by a constant at each observer. Every matched edge then has just this change. Thus matching normalized circuit sums is necessary and sufficient to retain **all** earlier intervals of the equal-price calibration. The data leave open whether these sums transfer physically.

For an exact count, each original book has 520 directed contact variables on 207 observers. The close graph is connected. Assign an arbitrary origin to one close and propagate signed expressions in the prices along a tree. Each additional arrow imposes one linear consistency equation. Fixing $R$ as the unit gives total ranks 213 and 216 on A and B. The independent origin differences have dimension 206. The remaining dimensions affecting observable intervals are therefore $520-213-206=101$ and $520-216-206=98$. Adding all available two-way round conditions uses 75 and 74 of them. The [stored basis](intervals.json.gz) completes these with 26 and 24 longer signed circuits respectively. No smaller number of independent scalar linear conditions suffices.

The replay subtracts an equal-price assignment and works with homogeneous changes. The elimination uses exact rational arithmetic. An interval is fixed precisely when both stops have the same residual expression and same connected component. An equal-price solution satisfies all order inequalities strictly. Indeed, for an existence witness only, place the last receipt of each intake at an integer assigned by the alternating service trace, earlier receipts just before it, and the corresponding dispatches earlier still within that visit in their recorded order. Each selected close then advances one unit from its predecessor on a matched payment. Unpriced events may keep those same ordered slots. A sufficiently small perturbation in any remaining linear direction preserves the finitely many strict orders and positive prices. Thus the unresolved entries represent actual alternatives in this timing class.

This construction also limits the test. If later processing changes the circuit sums, the old [fourth-stop alternatives](../STOP.md) can be paired with the same follow-up, using independent prices. A measured duration or an independent implication establishing the transfer is needed to choose the physical account.

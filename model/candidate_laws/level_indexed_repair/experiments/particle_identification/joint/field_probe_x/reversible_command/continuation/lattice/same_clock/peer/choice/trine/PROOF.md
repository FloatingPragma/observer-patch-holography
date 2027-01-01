# What three sharp readings force

**2a and 2b · One enrollment, two exterior receipts.** The $L+$ and $R+$ preparations give the same odds on $Z$. The chance of a positive $L$ reading changes from $1$ to $1/4$. This section proves which comparisons the exterior readers can make, then asks what a positive matrix description of those comparisons must look like. The two questions have different assumptions.

## The physical restriction

Use two disjoint [pairs facing each other](../README.md), called A and B. At each pair a reader can recover either sign from the payload at its first credit. Call the possible signs $a_0,a_1$ and $b_0,b_1$. Pool the two selected receipts and multiply the signs. In order, the four choices are

$$
(Z,L,R,D)=(a_0b_0,\ a_0b_1,\ a_1b_0,\ a_1b_1).
$$

An observer obtains **one** of these products per enrollment. Using all four signs in a proof specifies alternative experiments on the preparation. It does not give a reader four receipts.

The proof starts at the measurement choice. Require a common exterior record, no other channel carrying the preparation, and the same available funding and service rules. Any private preparation history must leave no extra distinction that later service can transmit. Exterior controls may depend on every exterior record and on independent choices. They cannot consult the preparer's labels or the source owners' private books, reset a door, or repeat the same hidden draw on a fresh copy.

By the [first-payment argument](../README.md#why-even-later-exterior-tests-cannot-retrieve-the-missing-bit), the first issue of a pair removes the other member's independent sign from future service. This holds with additional incoming labels. Apply the argument at each pair's first issue, conditioning on the signs already queried. Even coupled traffic can reveal at most one sign per pair. Thus every exterior transcript is a function of a decision tree that can query one sign, choose the other pair's index after seeing it, and process the answers. Simultaneous choices can ignore the first answer. A branch that stops early can ignore the second. This bound includes later funding, pages and clock marks.

For the [preparation schedule](device.py), the boundary is **after** the switch. Each writer receives 7 before or after paying and finishes at 7. The selected relay pays the gate, which pays the second member of the pair. Both relays then receive 7 and the other relay pays 7 to the gate. All three finish at 7. No mask starting with two or more labels can grow to exactly two labels. Thus no new pair page records the order. Check that the payment lists also leave the same hands, balances and clock information. An instrument able to interrupt preparation or read its private tickets falls outside this argument.

## Which ensemble is being tested?

For $i$ among $Z,L,R$ and $t=\pm1$, prepare $i=t$. Require the following.

1. The four products sum to zero. Their product is always $+1$, so this excludes the two constant patterns.
2. $D$ is fair for each fixed $i,t$. When $D=-t$, exchange the other two products with equal weight.
3. For each product pattern include both assignments related by reversing all four individual signs with equal weight. These are exactly the two lifts of a pattern, since choosing $a_0$ fixes the other three signs.

These are preparation conditions. The first rule alone does not imply the weights. If $D=t$, the two remaining products must both be $-t$. If $D=-t$, they are opposite. The mean readings follow by counting.

To check the switch algebra, let $\alpha=a_1/a_0$ and $\beta=b_1/b_0$ before exchanging the split instructions. The four products are $Z(1,\beta,\alpha,\alpha\beta)$. Exchanging $\alpha,\beta$ interchanges $L,R$ while preserving $Z,D$ on each ticket. For the eight equally counted tickets of each sign, the pattern with $i=D$ occurs four times, and each other admitted pattern occurs twice. The first ticket bit reverses all four individual signs without affecting their products. The ticket census gives finite frequencies. It supplies no independent random source.

| Preparation | $Z$ | $L$ | $R$ | $D$ |
|---|---:|---:|---:|---:|
| $Z+$ | 1 | −1/2 | −1/2 | 0 |
| $L+$ | −1/2 | 1 | −1/2 | 0 |
| $R+$ | −1/2 | −1/2 | 1 | 0 |

The negative preparations reverse every mean. Write $c_{uv}$ for the mean product at setting $uv$. Rule 3 gives

$$
\Pr(a_u=s,b_v=t)=\frac{1+st\,c_{uv}}4 .
$$

Consequently each first sign is fair. Conditional on that sign, the selected product still has its stated mean, even when the second index depends on the first answer. The three equal mixtures of the two signs of one preparation have $c=0$ everywhere. **Every exterior decision tree has the same distribution on these three mixtures.** This is an operational equality for the named readers.

## A witness without a probability postulate

Let $C_{ij}$ be half the difference of the mean $j$ readings on $i+$ and $i-$, for $i,j$ among $Z,L,R$. Define

$$
W=2\sum_i C_{ii}-3\sum_{i\ne j}C_{ij}.
$$

The second sum has six terms. The table gives **15**. Any classical description assigning the same underlying probability distribution to the three equal mixtures gives **at most 12**.

Indeed, at each hidden value let $s_i$ be the conditional mean sign of preparation $i$ in its equal mixture and $r_j$ the mean response of test $j$. Responses must use only that value and the chosen test. Then $C_{ij}$ averages $s_i r_j$ against the common distribution. With $J$ the all-ones matrix, maximize $s^\top(5I-3J)r$ on the two unit cubes. It suffices to check sign vectors. The absolute components of $(5I-3J)r$ are $(4,4,4)$ or a permutation of $(2,2,8)$. Both sum to 12.

The hidden cost is exact. If the three mixture densities $\mu_i$ differ, weighting each row separately gives

$$
W\le 6+6\int\max_i\mu_i\le 12+12\delta,\qquad
\delta=\max_{i,j}\tfrac12\int|\mu_i-\mu_j|.
$$

The first inequality uses the same two component lists. For the second, bound the maximum by $\mu_1$ plus the positive excesses of $\mu_2,\mu_3$ over $\mu_1$. Thus 15 requires $\delta\ge1/4$. On the six product patterns the equal mixture for $i$ gives probability $1/4$ to each pattern with $i=D$ and $1/8$ to each of the other four. This attains $1/4$. A classical source with preparation-dependent hidden distributions explains the readings exactly.

## What a positive representation must contain

Assume a finite matrix representation with density matrices, effects $0\le E_i\le I$, trace probabilities, affine mixing and a common density matrix $\Omega$ for the three operationally equal mixtures. Restrict to the support of $\Omega$. These are assumptions about the representation. The preceding counts used none of them.

Put $A_i=2E_i-I$. The certain answers place the support of $\rho_{i,t}$ in the $t$ eigenspace of $A_i$ by positivity. The two preparations span the support of their average. Hence

$$
A_i^2=I,\qquad [A_i,\Omega]=0,\qquad
\rho_{i,t}=\Omega(I+tA_i),\qquad C_{ij}=\operatorname{tr}(\Omega A_i A_j).
$$

The table gives $\operatorname{tr}[\Omega(A_Z+A_L+A_R)^2]=3-6/2=0$. Faithfulness on the support forces $A_Z+A_L+A_R=0$. Squaring each pair's sum gives $A_i A_j+A_j A_i=-I$ for distinct indices.

Now $X=(A_L-A_R)/\sqrt3$ squares to $I$ and anticommutes with $A_Z$. It identifies the two eigenspaces of $A_Z$ isometrically. In the resulting basis the three observables are

$$
A_Z=\sigma_z,\qquad
A_L=(-\sigma_z+\sqrt3\,\sigma_x)/2,\qquad
A_R=(-\sigma_z-\sqrt3\,\sigma_x)/2,
$$

each tensored with an identity. The common average commutes with both Pauli matrices, so it is $I_2/2\otimes\tau$ for a single density matrix $\tau$. Conversely these matrices realize the table. The forced factor works over the reals. The experiment does not identify an imaginary quadrature.

In the $Z$ basis the two positive preparations $L+,R+$ have representatives $(1/2,\pm\sqrt3/2)$. Interchanging them reverses a relative sign while keeping both $Z$ probabilities fixed. The matrix $\sigma_z$ implements this interchange on the factor. The [paid switch](README.md) verifies this interchange on the six prepared ensembles by comparing two completions of one source history.

## Exactly which effects are available?

On these six preparations and their mixtures, set $A_D=0$. Every binary exterior event has a representative

$$
E=\sum_{j\in\{Z,L,R,D\}}\lambda_j
\left[p_j^+\frac{I+A_j}{2}+p_j^-\frac{I-A_j}{2}\right],
\qquad \lambda_j\ge0,\quad \sum_j\lambda_j=1,\quad 0\le p_j^\pm\le1.
$$

Indeed, the first fair sign and any independent coins choose a context with preparation-independent weights. At fixed context the remaining information is the product, followed by processing of its sign. Conversely each such effect is obtained by choosing a context and processing its result, given the stated randomization. This describes observable probabilities only. It counts every enrollment, including failed or silent branches.

The largest total variation distance between $L+$ and $R+$ visible to these readers is therefore **3/4**, attained by $L$ or $R$. The unrestricted $X$ test on the matrix factor would give $\sqrt3/2$. That extra physical test does not follow from the algebra.

## Controls on the conclusion

* **Access.** The [outward-door control](../README.md#two-controls) lets the exterior read both signs of a pair. Access to the private preparation books also breaks the restriction. The opening alone is the same throughout the new experiment. In either case the decision-tree premise needs a new check.
* **Weights.** Keep fair individual signs and fair $D$. For $Z+$ use $(+,-,-,+)$ and $(+,+,-,-)$ equally, with both global orientations. The mean triple becomes $(1,0,-1)$. It violates the trine bound $\sum_i c_i^2\le3/2$, obtained by squaring the three displayed Pauli projections of a unit-disk vector. The exchange condition is essential.
* **Scope.** The six preparations and their mixtures do not exhaust the available mask assignments. The proof fixes a two-dimensional factor for this table under the stated representation assumptions. Deriving the preparation weights, a general probability rule, or the state after an intervention requires additional evidence.

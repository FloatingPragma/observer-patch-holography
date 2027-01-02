# Two fixed demands raise the three-copy floor

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Integer verifier](corners.py) · [Certificates](corners.json.gz)**

For two indices in [Titov's perfect-word experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md), **every allowed Bell test using at most three copies is local** through the rate
$$
 P=(1-t)/2,\qquad 40t(11-t+t^2)=21,\qquad
 0.4760369624<P<0.4760369625 .
$$
This improves [9/19](COMPRESSED.md) and is sharp for the restricted mixture specified below. The [Bell violation](../feedback/SECOND_TEST.md) above $0.4945918942$ still leaves a gap for the actual three-copy threshold. The result concerns supplied laboratory probabilities, with neither unrestricted copy counts nor a microscopic realization established.

The new step uses the order in which Bob can actually obtain the signs. In part of the simulation, two out of three successful questions must have fixed demands. This gives an additional distribution of records that can be simulated locally.

For [three or more indices](ANY_INDICES.md) the same integer certificates yield additional bounds.

## What the simulator must predict

On each copy Alice chooses $(i,b)$ with $i\in\{1,2\}$ and $b\in\{0,1\}$. Bob enters a word of two signs, receives a success flag of probability $p$, then asks for index $j$. He receives a fair sign $z$ on success and a dummy on failure. Given his path, the Alice answers are independent. A successful match gives $z y_j^b$, and each other answer is fair.

Use the [preparation reduction and scalar compression](COMPRESSED.md). Fix the preparation, policy coins and Bob's external setting. Pad and complete his deterministic policy on three untouched copies. Alice's table is independent of Bob's policy, with answer
$$
 V_{hi}U_h(D_{hi}R_h)^b
$$
on copy $h$, using independent fair signs. Fix $D,V$. For every success set $S$ and prescribed signs $u_h$ on it, replay Bob's policy with physical replies $z_h=V_{h j_h}u_h$. The scalar demand is $m_h=D_{h j_h}y_{h,j_h}$. This sign is known before the corresponding reply. A demand is **constant on a success set** when it has the same value for every prescription of the signs on that set.

Use the uniform 64 scalar tables $(U_h,R_h)_{h=0}^2$. The transport for each list must set $(U_h,R_h)=(u_h,m_h)$ on every success and make one choice of $U_h$ or $U_hR_h$ per failed slot jointly independent fair given the record. Its record probabilities may depend on $D$ but will be independent of $V$. Thus conditional on the physical record and $D$, the masks $V$ are still independent uniform. They make each successful mismatch independently fair as [proved in the compression argument](COMPRESSED.md#removing-the-indices-from-the-finite-check). This covers adaptive Alice and ordinary Bell locality after the laboratories choose their settings. It need not give Bob hidden responses committed in actual call order.

## A second useful event among the masks

Say that $D_h$ aligns with a fixed word $y$ when $D_{h1}y_1=D_{h2}y_2$. This has probability $1/2$ and makes the demand constant for any choice of index on that word.

Name the first copy receiving a word $A$. If $D_A$ aligns with that word, the demand on $A$ is constant whenever it succeeds. This allows half success on every copy by [insertion](COMPRESSED.md#which-lists-need-certificates). Call that distribution $H$.

Conditional on nonalignment, we can select an event of probability $1/2$, independently of $V$, on which the compressed list has at least one of the following properties.

1. On the all-success set, at least two demands are constant.
2. Insertion works at half success.

Here and below, inspect call order on the stated flag branches. A dummy reply is fixed. All choices made before the first successful sign on such a branch are therefore independent of the sign masks.

* If on success at $A$ Bob asks its sign before a second flag, the demand on $A$ is already fixed whenever it succeeds. Select half the cases by a fresh coin.
* Otherwise on that branch Bob submits a second word at $B$ before seeing any sign. Name the remaining copy $C$. Follow the branch where both $A,B$ succeed.
  * If Bob submits the word at $C$ before any sign, all three words are fixed on the all-success set. Its first sign caller has a constant demand. Of the other two callers choose one different from $A$ and require its mask to align with its word. This makes a second demand constant.
  * If Bob reads $A$ first before the flag at $C$, require alignment of $D_B$ with the word at $B$. Again two demands are constant on three successes.
  * If he reads $B$ first before the flag at $C$, the demand at $B$ is constant across the sets $AB$ and $ABC$, with the same value on both. Now inspect the branch where $A$ fails and $B,C$ succeed. If Bob submits the word at $B$ before the sign at $C$, require $D_B$ to align with that word. This makes the demand at $B$ constant on $BC$. Its singleton value can differ because the word may change if $C$ fails. If instead the sign of $C$ precedes the word at $B$, the demand on $C$ is identical on $C$ and $BC$. Select half by a fresh coin in this last case. In either situation insertion of $B$ works.

Indeed, freeze the table at $B$ and insert its tentative reply as in the [insertion test](COMPRESSED.md#which-lists-need-certificates). When $A$ succeeds, inclusion of $B$ is fixed independently of the remaining signs. The reduced singleton and pair are valid by feeding the frozen reply, or failure, into their original trees. When only $C$ succeeds among the others, inclusion of $B$ is independent of the sign at $C$ if the demand on $B$ is constant on $BC$. In the other case the demand on $C$ is the same with or without $B$, so it is again a valid singleton. The empty set is automatic.

All alignment tests on this second event use a copy different from $A$ and a word fixed independently of the masks. Thus we have branch masses $1/2,1/4,1/4$ for $H$, the selected lists and the remaining lists. Where a fresh coin is used, average over it too.

## Four distributions suffice

Specify a symmetric distribution over activation sets by the mass **per subset** of each size. Given that set, the desired record law is independent half success on active copies and forced failures elsewhere, with independent fair signs on successes. We ask for a transport of the resulting mixture. The activation set need not be a separately recorded outcome or admit a local simulation conditional on its value.

| Distribution | Empty | Each singleton | Each pair | Full | Divide by |
|---|---:|---:|---:|---:|---:|
| $B_0$ | 0 | 0 | 1 | 7 | 10 |
| $G_0$ | 0 | 0 | 1 | 8 | 11 |
| $G_1$ | 0 | 11 | 39 | 510 | 660 |
| $G_2$ | 11 | 0 | 189 | 1622 | 2200 |

The [integer check](corners.py) verifies $B_0$ on every compressed list and all three $G$ distributions when at least two demands are constant on the all-success set. Every list admitting deletion or insertion at half success can realize all four. For the full activation set use that half-success rule, and for every proper activation set force inactive slots to fail and apply the one- or two-copy rule to the rest.

On the remaining quarter of lists use $B_0$. On the selected quarter use $G$, a mixture of $G_0,G_1,G_2$ with weights
$$
 1-240(1-t)t^2-800t^3,\qquad 240(1-t)t^2,\qquad 800t^3 .
$$
These are nonnegative by the root bracket. Write $e,s,a,f$ for the activation masses per empty, singleton, pair and full set in a distribution. In $G$,
$$
 e=4t^3,\quad s=4(1-t)t^2,\quad a+\tfrac{21}{11}s+e=1/11 .
$$
In $B_0$ we have $e=s=0$ and $a=1/10$. Hence in $(2H+B_0+G)/4$ the empty and singleton masses are $t^3$ and $(1-t)t^2$. The pair mass is $(1-t)^2t$ since
$$
 (1-t)^2t+\tfrac{21}{11}(1-t)t^2+t^3
 =\tfrac{1}{4}(1/10+1/11)=21/440
$$
is precisely the defining cubic. Normalization gives the full mass $(1-t)^3$. The records therefore have independent activation at $1-t$, hence independent success at $P=(1-t)/2$. This identity is applied on each physical path, with all compressed transports using the same scalar prior. Smaller physical rates follow by local thinning before feeding the replies into the policy.

## What the verifier checks

Run `python3 -IBS corners.py` in this directory with [compressed.py](compressed.py) and [corners.json.gz](corners.json.gz). The verifier uses the same [list enumeration and eligibility order](COMPRESSED.md#exhaustion-and-integer-replay), including the half-success deletion and insertion tests. The condition of two constant demands on three successes is invariant under all the symmetries used there. Among the 4,142 lists left for an explicit transport, 680 satisfy that condition.

Each row of the compressed JSON array begins with the two list numbers. It then gives one certificate for $B_0$, followed on those 680 lists by certificates for $G_0,G_1,G_2$. Each certificate gives $L>0$ then 152 nonnegative integers in the earlier eligible order. Under a distribution with unnormalized entries $E,S,A,F$ from the table and divisor $d$, a mass unit is $1/(64Ld)$. Each scalar table must have $Ld$ units. The residual on each table goes to the all-failure record and must be nonnegative.

For a given record with zero, one, two or three failures respectively, summing over activation sets gives the following required masses in units of $L$:
$$
 F,\quad 2F+4A,\quad 4F+16A+16S,\quad 8F+48A+96S+64E .
$$
For instance, two failures allow activation of just the successful copy, either pair containing it, or the full set. The check includes all these totals and the zero moments of every nonconstant product choosing one of $1,U_h,U_hR_h$ at each failed slot. This gives exactly the conditional laws used above. [Optional search](find_corners.py) with NumPy and SciPy can regenerate witnesses by `python3 -B find_corners.py NEW.json.gz`. No numerical solver is used to verify the certificates.

[Simulating the flag law directly](FLAG_LAWS.md) goes beyond the following restriction and improves both rates.

## A limit of this argument

Suppose we retain $H$ on half the masks, use a single nonnegative symmetric activation distribution $B$ supporting all the compressed lists on one quarter and another $G$ supporting all lists with two constant demands on the remaining quarter. This demands more than actual policy execution. In this class the rate above cannot be improved.

For the general list with numbers $(5,197)$ and the two-constant list $(69,145)$, respectively, the [two exact dual witnesses](corners.py) give
$$
 12s_B+20a_B+10f_B\le9,\qquad
 12s_G+22a_G+11f_G\le10.
$$
Each witness marks nine or ten scalar tables out of 64. On each record the verifier forms a linear combination of the constant and the failed-slot products. It checks on every eligible table that this combination is at most the table's marked indicator. Unlisted records contribute zero. Integrate against the transport, multiply by 64 and use the zero moments. The right side is the number marked and the remaining constant terms give the displayed left sides.

Using $e+3s+3a+f=1$ yields
$$
 a_B+\tfrac95s_B+e_B\ge1/10,\qquad
 a_G+\tfrac{21}{11}s_G+e_G\ge1/11.
$$
Since $s_B\ge0$ and $9/5<21/11$, the combined activation distribution must have $a+(21/11)s+e\ge21/440$. Reproducing physical product rates on the flags fixes the activation distribution, because the map from activation to success sets is triangular under inclusion with nonzero diagonal. Thus for $t=1-2p$ the cubic left side must be at least 21. It is strictly increasing on $[0,1]$, proving the limit. The witnesses constrain this specific construction. They are not Bell inequalities on the physical records.

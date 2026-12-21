# Can the signal carry more work when it moves?

Duet Paid is an experimental modification of Duet L0. The final law remains open. **The address can respond to the setting and the transferred amount can stay fixed.** This restriction applies even to a receiver that can measure all five of its local slots in a new basis.

## 1 · Substrate

Each home stores three slots for contacts and two idle slots. Start with the price profile from the latest ordinary contacts. In half units use $d_i=q_i-6+\sum_{e\sim i} e^2$ after the launch debit. Each endpoint counts half the whole cost of a contact. For the upper readiness angle use
$\alpha(q)=\arcsin\exp[(3+\sqrt5-q)/64]$. With setting $s$ and subdivision $N=16$ set

$$
\ell_i=\exp(-d_i/64)/N,\quad h_i=\ell_i^2\sin^2\alpha(14),\quad
b_i=\ell_i^2\sin^2((\alpha(14-s)-\alpha(14+s))/2).
$$

The unit vector $v_i$ has three equal contact entries $\sqrt{h_i/3}$, an even entry $\sqrt{1-h_i-b_i}$ and an odd entry $\sqrt{b_i}$. Let $V$ put these vectors into disjoint home slots. Reflect by $R=2VV^*-I$. Let $S$ exchange corresponding contact slots, preserve the even slot and reverse the odd one. Each operation is a Hermitian involution. One completion is $U=SR$. The local choices and the two operations are fixed during a flight. No twist, propagation direction or distance is used.

The launch exchanges a reserve half for one occupation of the memory. In the single-occupation sector the moving signal holds exactly one half in total even in a superposition of slots. A count of all five slots at each receiver gives exactly one occupied result in the whole comparison. Exchange that occupation for a reserve half at the receiving home. The integer invariant, in halves, throughout the experiment is

$$
\sum_i q_i+2\sum_i(a_i-1)^2+2\sum_e e^2+\text{occupation}=125 .
$$

This extension assigns work to the occupation. Its constancy under the two operations follows by norm preservation. Each exchange involves only the slots at that contact. The reserve request **after** collection uses the existing gate, which fails to pay at the floor even if both parties are ready.

### A limit on local work assignments

Fix any one profile and a nonzero split. Suppose a Hermitian operator $W$ represents an additive work reading over homes in this single-occupation sector. Each home may use an arbitrary Hermitian five by five block. Demand conservation of its expectation after one complete service for **every** input, allowing exchange between homes. Then $W$ is a scalar.

Indeed $U^*WU=W$ implies $SWS=RWR$. The latter is block diagonal. In the former, two different outgoing slots of one home have travelled to different neighbours. A contact slot and an idle slot have also separated. Since $S$ is a signed permutation, each such cross entry must vanish individually. Thus each local block of $W$ has three diagonal contact weights and an arbitrary two by two idle block $H_i$.

Write $W'=SWS$. In $W'R=RW$ every off-diagonal entry between distinct contact slots at one home is a nonzero multiple of the corresponding weight. Equality gives $w'_{ia}=w_{ib}$ for every distinct pair $a,b$ of the three contacts. Hence all six weights there coincide. Neighbour exchange and connectedness give one common weight $w$ on the whole graph.

Let $u_i$ be the two idle entries of $v_i$ and $Z=\operatorname{diag}(1,-1)$. The contact-to-idle and idle-to-contact equations now give
$H_i u_i=w u_i$ and $Z H_i Z u_i=w u_i$. Both components of $u_i$ are nonzero. Thus $u_i$ and $Z u_i$ span the idle plane and $H_i=wI$. At split zero the unused odd slot decouples. The same proof fixes the weight on the active slots.

This proof requires one-step conservation on all inputs. It does not impose separate conservation within each layer. It does not compare the absolute weights of different apparatus settings. It permits charges defined on contacts, additional evolving resources, comparisons restricted to a subspace or a change of dynamics. **A more precise local balance alone cannot turn these same five slots into a variable conserved energy.**

## 2a · What the receiving homes can predict

Let $D=V^*SV$. Its diagonal is $1-h_i-2b_i$, with off-diagonal $\sqrt{h_i h_j}/3$ on each contact. From $UV=SV$ and $U^2V=2UVD-V$, for a launch at $i$ and $n$ completions the full vector is

$$
\left(SV P_{n-1}(D)-V P_{n-2}(D)\right)e_i,\qquad
P_j(\cos\theta)=\frac{\sin((j+1)\theta)}{\sin\theta}.
$$

Use the continuous value at zero and $P_{-1}=0$. This recovers even the slots orthogonal to the launch direction. The [reader](predict.py) sums the squared entries by home. The [execution](release.py) iterates all 1,536 operations directly. Recording the intermediate slot after every exchange would destroy the interference and gives a different prediction.

### What changes if a contact can measure work?

The positive contraction

$$
K=\frac{(S-R)^2}{4}=\frac{2I-U-U^*}{4}
$$

commutes with $U$. Its expectation is the chance that the outcomes of a sign measurement of $R$ followed by one of $S$ disagree. Indeed the effect is
$P_R^+P_S^-P_R^++P_R^-P_S^+P_R^-$. Expanding both products gives $K$. Keep only the first sign without revealing a location. The second test compares the two ends of each contact and the separate idle slots. Revealing a home too early changes the first measurement.

On a launch $Vf$ the expectation is

$$
\sum_i b_i|f_i|^2+\frac16\sum_{i\sim j}
\left|\sqrt{h_i}f_i-\sqrt{h_j}f_j\right|^2 ,
$$

where each contact enters once. This follows by expanding $(I-D)/2$. The operator has range at most one contact, and for uniform posts it distinguishes a constant launch from a nonconstant one. The local theorem makes range one minimal among nonconstant conserved Hermitian readings under its hypotheses. This is a candidate work detector. A probability has no cash value until an explicit gate or operation makes it spendable.

## 2b · Testing whether the payment matters

Before a randomized payment, hold the available past fixed. Let $p_0(y),p_1(y)$ be the two fixed forecasts for the next receiver at the actual subsequent split. The split is independent of the payment coin. Under any alternative in which the fair coin $B$ cannot affect that receiver, conditional on the past and split, the factor

$$
\frac{2p_B(Y)}{p_0(Y)+p_1(Y)}
$$

has mean one by averaging the coin for each $Y$. Set the factor to one at a joint zero. Products over consecutive tests therefore have expectation one under this null. A positive log product $g$ bounds the null probability of reaching that fixed threshold by $e^{-g}$. This calculation does not assume the alternative has the proposed signal distribution. It requires independently drawn coins, unselected outcomes and forecasts using the past only. A controller copying the coin into the next detector would violate the null too. The executable change communicates the choice through the credited reserve.

A reserve payment and an effective action on the next receiver are finite observations. No pressure balance, power conversion, proper time or metric has been derived. In particular a nonzero $K$ on a resting mode does not by itself identify a massive particle.

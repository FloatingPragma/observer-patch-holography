# Why a settled Duet clock loses contrast

This is a finite theorem about the [Duet instrument](../../SPEC.md) on L0. See the [observable test](LINE.md) for what it excludes. The final law remains open.

## 1 · Substrate

All loads are single, the signed ledger has no releasable face and there are $H$ spare halves, any finite nonnegative integer. Use the ordinary independent offers and all outcomes. Prices can change, hands can turn and an arbitrary number of transfers can intervene. There are finitely many price placements. No joint sign, sharp measurement or swap of hands occurs here. The proof uses the unmodified law without an extra meter.

Select a home $h$. A mark is either every question of $h$ or every ready answer there, with partner waits included. Fix that choice. Denote the one-offer **backward** maps on observables by $R$ for a mark and $S$ for its absence, including the proposal weights. For fresh records after each successive mark the relevant map is

$$
 K=(I-S)^{-1}R.
$$

This follows by conditioning on the next proposal. On every history the mark probability is bounded below by $(11/80)\exp[-(3+H/2)/16]$. The series over missed marks therefore converges. The index of a proposal is used only to sum histories.

### A form in which the reversible part is visible

Work on the direct sum of matrix spaces over placements. Write $T$ for the [stationary reference](../CIRCULATION.md#3--stationary-reciprocity-for-all-settled-hands), uniform on placements with a product of normalized $\exp(-G/16)$ on the hands. Here $G$ is the operator of hand scores. One can also restrict it to a fixed pattern of upper and lower blocks. Use Euclidean matrix coordinates $X\mapsto T^{1/4}XT^{1/4}$, retaining the names $R,S,K$ after this similarity.

Group by proposal kind, address and the participants' ready bits. Average over the fair load sense or donor direction in each group. Write $P$ for the diagonal matrix of outcome probabilities at each placement and score string before this averaging, conditional on the kind and address. The bits give a product of local probabilities. Write $p$ for the proposal weight of this kind and address. For a matrix entry with score strings $i,j$ at the same placement define diagonal operators

$$
 W_{ij}=p\sqrt{P_iP_j},\qquad (D X)_{ij}=\exp(i\phi_{ij})X_{ij}.
$$

Here $\phi_{ij}$ is the difference of ready phases on the two strings in the amplitude, summed over ready participants. In these coordinates the group's map is

$$
 W^{1/2}D^* A W^{1/2}, \tag{1}
$$

where $A$ is a self-adjoint contraction.

* For a wait anywhere or a stable face, $A=I$.
* For a jointly approved load comparison, $A$ averages conjugation by the two opposite product turns. Each single turn has angles $0,\pm\pi/6$ by the [port construction](../../../../law_support/chime/ports.py). Product angles lie in $[-\pi/3,\pi/3]$, so the cosines of their differences are at least $-1/2$.
* For a jointly approved reserve comparison, $A$ averages the two translations on the finite interval of possible splits of the pair total, with an outward attempt at an endpoint staying put. This symmetric stochastic matrix has spectrum in $[-1,1]$.

To check (1), the untransformed backward action has the factors $P^{1/2}$ on both sides of the phase and the averaged action. On an approved load, $PT$ is scalar on both participants, since each ready probability cancels its hand weight. On an approved payment the two prices have unchanged sum, so $PT$ agrees across each permitted translation. Thus multiplication on either side by $(PT)^{1/4}$ commutes with $A$. Substituting $T^{1/4}P^{1/2}=P^{1/4}(PT)^{1/4}$ and $T^{-1/4}=(PT)^{-1/4}P^{1/4}$ leaves just $P^{1/4}$ on both sides of each input and output, as claimed. No commutation of $G$ with a turn is needed.

### The phase cost

For a single participant let $u,v$ be the two ready probabilities and $t=|\log(u/v)|$. Put
$$
 \delta=1-\sqrt{uv}-\sqrt{(1-u)(1-v)},\qquad c=1-\exp[-(3+H/2)/16].
$$
Twice $\delta$ is the sum of the squares of the differences of the ready and wait square roots. The second square is at least $(1-c)/c$ times the first by rationalizing both differences. Therefore
$$
 c\delta\ \ge\ \sqrt{uv}\,[\cosh(t/2)-1]\ \ge\ \sqrt{uv}\,t^2/8 .
$$
A nonzero gap of the native scores is at least one, so $t=0$ or $t\ge1/16$. The relative phase on a ready answer has magnitude $t$ before wrapping. A wait adds none.

For each matrix entry, write $\Delta=1-\sum W$, summing all groups. For one address the missing weight is $1-\prod_j(1-\delta_j)$ before weighting by its proposal probability. The contribution with exactly one loss, $\sum_j\delta_j\prod_{k\ne j}(1-\delta_k)$, is at most that amount. Summing over the other participants' bits uses exactly these factors $1-\delta_k$. By the triangle inequality and then the square bound for at most five participants,
$$
 \sum W|D-I|\le128c\Delta,\qquad
 \sum W|D-I|^2\le40c\Delta. \tag{2}
$$
Absolute values here are entrywise. This includes all the reserve placements, irrespective of how much time is spent in each.

### A bound on every trial frequency

Fix a nonzero complex vector $x$ in the transformed coordinates. Use the inner product conjugate linear on the left. Write $s=\langle x,Sx\rangle$, $r=\langle x,Rx\rangle$ and $B=\|x\|^2-\Re s$. For $|z|=1$ let
$$
 E=\Re\langle x,(I-S-zR)x\rangle,\qquad
 L=\langle x,\Delta x\rangle.
$$
Write $y=W^{1/2}x$ in each group, and $z_j=z$ on marked groups, $1$ otherwise. By (1),
$$
 E=L+\sum_j(\|y\|^2-\Re\langle Dy,z_j A y\rangle)
 \ge L+\tfrac12\sum_j\|Dy-z_j A y\|^2 .
$$
Let $J$ be the sum of the real numbers $\langle y,A y\rangle$ on marked groups. The total error in deleting the phases from the quadratic forms has the bound
$$
 |r-J|+|\Im s|
 \le\sum_j |\langle(D-I)y,z_j A y\rangle|
 \le128c L + \sqrt{80c L(E-L)}
 \le C E. \tag{3}
$$
For the middle step replace $z_j A y$ by $Dy$ plus the difference and use (2) and Cauchy–Schwarz. The last step holds whenever $C>128c$ and $C(C-128c)\ge20c$ by completing the square. Take $C=129$ always, or $C=26$ for $H\le1$ since $c<1/5$.

Let $M$ be diagonal, equal to $11/80$ times one for questions or times $\sqrt{u_h v_h}$ for ready marks. Before losses at other participants the total marked weight is $M$. The corresponding unmarked sum is at most $I-M$. Thus
$$
 B\ge\langle x,Mx\rangle>0,\qquad
 -\tfrac{59}{110} B\le J\le B .
$$
Indeed at most $12/165$ of the pre-loss marked weight is on reserve questions. Only those can have a lower bound worse than $-1/2$. This gives $1/2+6/165=59/110$. The same bounds hold when counting approvals, since the mark at $h$ multiplies the pre-loss weight of every kind by the same factor.

### The pole exclusion

For $Kx=\lambda x$, $r=\lambda(B-i\Im s)$. The mark map is unital and positive, hence $|\lambda|\le1$. For a nonzero root choose $z=\bar\lambda/|\lambda|$. Then $E=(1-|\lambda|)B$ exactly. Using (3),
$$
 \operatorname{dist}(\lambda,[-59/110,1])
 \le |\lambda-J/B|\le C(1-|\lambda|). \tag{4}
$$
The inequality also holds for zero. In particular the only possible eigenvalue of unit modulus is one. A fixed record can survive. An oscillation cannot keep constant amplitude in this test.

## 2a · Observer measurements and effective fields

### A finite bound including superpositions and transients

Let $z=e^{-i\theta}\ne1$ and $d=\operatorname{dist}(\bar z,[-59/110,1])$. Without assuming an eigenvector,
$$
 d B\le |B-zJ|
 \le |\langle x,(I-S-zR)x\rangle|+C E
 \le (1+C)|\langle x,(I-S-zR)x\rangle|.
$$
Consequently $M^{-1/2}(I-S-zR)M^{-1/2}$ has least singular value at least $d/(1+C)$. Also $M^{-1/2}R M^{-1/2}$ has norm at most one by (1), Cauchy–Schwarz on the groups and $\sum_{\rm marked}W\le M$. At $z=0$ the first matrix has least singular value at least one by the bound on $B$. Hence $K$ is contractive in the norm $\|x\|_M=\|M^{1/2}x\|$. Use
$$
 (I-zK)^{-1}=I+z(I-S-zR)^{-1}R
$$
and multiply by $I-(zK)^N$. This gives
$$
 \left\|\frac1N\sum_{n=0}^{N-1}z^n K^n\right\|_M
 \le \frac2N\left(1+\frac{1+C}{d}\right). \tag{5}
$$
No expansion in eigenvectors or uniform mixing time is assumed.

### From matrices to two actual reports

Use the stationary preparation $T$. At a mark sampled in stationarity the post-mark density is $\tau=T m/\operatorname{Tr}(Tm)$, where $m$ is the diagonal probability of a mark on the next proposal. This follows by applying the marked forward map to $T$ using the same cancellations as (1). Equivalently start at this supplied mixture at a marked boundary. A first mark after an arbitrary opening can have a different distribution.

Let $A_0$ be a real score in $[-1,1]$ on the initial marked report. Let $A_1$ be a fixed score in $[-1,1]$ on a fresh future record, with all failures scored. Count $n$ further marks before starting the future test. Its effect $F$ satisfies $-I\le F\le I$. The initial signed ensemble $\sigma$ obeys $-\tau\le\sigma\le\tau$ by positivity. Thus
$$
 g_n=\mathbb E[A_0 A_1]=\operatorname{Tr}(\sigma K^n F).
$$
Here $K$ acts in the original observable coordinates. The $M$ norm after the similarity is exactly $\sqrt{\operatorname{Tr}(Tm)}\,\|\tau^{1/4}F\tau^{1/4}\|_2$ with the Hilbert–Schmidt norm. The last norm is at most one by the arithmetic-geometric mean applied entrywise and $F^2\le I$. The dual norm uses $\tau^{-1/4}\sigma\tau^{-1/4}$, bounded in Hilbert–Schmidt norm by the same argument applied to $\tau^{-1/2}\sigma\tau^{-1/2}$. The normalization factors cancel. Equation (5) therefore bounds the absolute Fourier average of $g_n$ itself. Other initial weights require their own dual norm. A rare postselection can increase it.

The scores can involve several observers whose new reports are matched after the mark. The test must use the same future rule for every delay. It may not read the omitted history, the absolute mark number or a phase reference computed from them. These restrictions keep $F$ fixed. The limit in (4) concerns intrinsic frequencies per mark. Equation (5) additionally controls finite records in expectation, including nearly cancelling modes.

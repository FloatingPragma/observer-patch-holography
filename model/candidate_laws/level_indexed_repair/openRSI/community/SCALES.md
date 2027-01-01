# A model over arbitrarily many angular scales

**2a · Partial theorem for [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact replay](planes_scales.py)**

This result narrows the possible location of a counterexample near a principal axis. The input is a proposed table of signs on matched trials. It is supplied by the Commons problem, independently of any simulation of the repair law.

Let $D=\operatorname{diag}(C,S)$ with $C^2+S^2=1$, $C>0$ and $0<S\le 2/11$. Reflect directions and exchange axes as needed. For each direction take its angular distance $\theta\in[0,\pi/2]$ to the strong axis modulo antipodes, and put $t=\tan(\theta/2)$.

**Theorem.** For any two finite lists in which every direction obeys

$$
t=0 \qquad\text{or}\qquad t\ge 11S/4 ,
$$

Alice and Bob can use shared randomness independent of their choices to produce fair signs with product mean $\langle Du,v\rangle$ for every pair of chosen directions $u,v$. The condition is imposed on **both** lists. Thus a counterexample requires a strictly nonaxial direction with $0<t<11S/4$ on at least one side. For smaller radii normalize radially and mix with independent fair signs. On an axis of coefficient space the kernel is already a bounded product.

This covers arbitrarily many angular scales as $S$ tends to zero. A construction using [a fixed number of common monotone classes](PARTITIONS.md) can fail even on sparse lists spanning those scales, as shown below. The [existing sector](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065) covers all directions for $S/C\ge0.173$. The unrestricted smaller ratios remain open.

## What must be sampled

It suffices to build the model for these vectors and their negatives.

* The strong endpoint $(1,0)$.
* The ordinary directions $(x(t),\epsilon y(t))$ for $\epsilon=\pm1$, $t_0=11S/4\le t\le T=1/2$, where
  $$
  m(t)=\frac1{1+t^2},\quad L(t)=2t^2m(t),\quad x(t)=1-L(t),\quad y(t)=2t m(t).
  $$
* The auxiliary endpoint $(0,G)$ with $G=5/4$.

The auxiliary endpoint is a mathematical device. The segment from $(3/5,4/5)$ to $(0,5/4)$ is tangent to the unit circle at the former point, attained at $t=T$. Together with the origin the segment covers the intervening circular arc by convex combinations. Use local random choices of these representatives, an independent fair sign for the origin and sign reversal at antipodes. Bilinearity transfers the product means. This includes the weak axis and all $t\ge T$.

Set

$$
p=(1-C)/2,\qquad q=(1+C)/2,\qquad d=\sqrt{p/q}=S/(1+C),\qquad U=L(T)=2/5 .
$$

Draw one fair sign $X$ and an independent sign $J$ with $\Pr(J=-1)=p$. Alice's strong endpoint is $X$ and Bob's is $JX$. Independently of $X,J$, draw a pair of fair signs $P,Q$ for the auxiliary endpoints with $\mathbb E[PQ]=G^2S\le1$, independent of all branch choices.

Use independent coins for all the local activation tests, conditional on the shared variables. When $J=-1$, each ordinary direction gives the **negative** of its own strong endpoint. When $J=+1$, each ordinary direction uses $X$ unless its weak channel is active. An active direction gives a fair sign multiplied by its orientation $\epsilon$. All active signs are independent of $X$. Below, every branch mass is unconditional, so the branches on $J=+1$ must total $q$.

Write $t,u$ for Alice's and Bob's ordinary parameters, abbreviating $L=L(t), L'=L(u), m=m(t),m'=m(u)$. We will achieve the following activation masses on the positive branch.

$$
M(t)=C L+2p,\qquad M(u)=C L'+2p,\qquad
O(t,u)=C LL'+4p \quad\text{(both active)}.
$$

Then strong endpoint versus ordinary gives $1-M(t)=Cx(t)$, and the contribution of the ordinary strong signs to the pair is

$$
-p+q-M(t)-M(u)+O(t,u)=C x(t)x(u).
$$

It remains to supply the weak contribution $S y(t)y(u)$, before orientation signs, and the corresponding comparisons with $P,Q$.

## Two threshold rules

The simultaneous mass splits exactly into

$$
O=qLL'+4pmm'+2p(Lm'+mL').
$$

The first two terms have ratio $w^2$ where $w=tu/d$. Define

$$
A(w)=\begin{cases}2w-w^2&w\le1,\\1&w>1,\end{cases}
\quad
B(w)=\begin{cases}1&w\le1,\\2/w-1/w^2&w>1.\end{cases}
$$

They satisfy $A(w)+w^2B(w)=2w$, hence

$$
4pmm'A(w)+qLL'B(w)=S y(t)y(u).
$$

To give a pair of active signs any prescribed product mean in $[-1,1]$, one side uses a fresh shared fair sign, and the other uses that sign multiplied by a private sign of the prescribed mean. The sign shared in each of the next branches is independent of $P,Q,X$. In the rules below the party using the private sign knows its own setting and the shared label only.

**First term.** Give a square $[0,U]^2$ constant mass density $q$. Alice activates at $a\le L(t)$ and Bob at $b\le L(u)$ for label $(a,b)$. Each has marginal activation mass $qU L$ at parameter $t$. For $s=\sqrt{a/(2-a)}$ and $v=su/d$, Bob uses multiplier mean

$$
h(s,u)=\begin{cases}1&v\le1,\\(1-s^2)/v+s^2/v^2&v>1.\end{cases}
$$

This lies in $[0,1]$. Its integral in $a$ from zero to $L(t)$ is $L(t)B(tu/d)$, as follows by differentiating that continuous expression with respect to $L(t)$ on each piece. Thus the joint mass and signed contribution are $qLL'$ and $qLL'B(w)$.

**Second term.** Let $a_k=2^k t_0$ and take $k=0,\ldots,N-1$ for the indices with $a_k\le T$. Put $I_k=[a_k,2a_k)\cap[t_0,T]$. Draw an independent fair bit to interchange Alice and Bob throughout this rule. The following directions are given for one value of the bit. For each $k$ use two branches of mass $8p$ each. They cover the following disjoint rectangles of ordinary choices.

| Variable side | Its parameter | Other parameter |
|---|---|---|
| Alice | $t\in I_k$ | $u\ge a_k$ |
| Bob | $u\in I_k$ | $t\ge2a_k$ |

Each side checks **only its own** membership condition. The smaller index determines the rectangle, with the first branch breaking ties. Every pair lies in exactly one rectangle. It is permissible for a side to activate alone.

In the Alice-variable branch draw $\lambda\ge a_k$ with density $a_k/\lambda^2$. For $t\in I_k$ Alice activates if $\lambda\ge t$ and an independent local coin passes with probability $t m(t)/(2a_k)$. For $u\ge a_k$ Bob activates with probability $m(u)$ and uses multiplier mean $\min(1,(\lambda u/d)^2)$. Out-of-range sides stay inactive. Exchange the roles in the second branch.

Alice's activation probability on her eligible variable branch is $m(t)/2$. Conditional on activation the density is $t/\lambda^2$ for $\lambda\ge t$. Therefore the joint mass on the unique rectangle is $4pmm'$ and its conditional product mean is

$$
\int_t^\infty \min(1,(\lambda u/d)^2)\frac{t}{\lambda^2}\,d\lambda=A(w).
$$

For a parameter in $I_k$ each side has one eligible variable branch. In the displayed ordering Alice also qualifies as the other party on $k$ branches and Bob on $k+1$. Averaging over the interchange gives marginal activation mass $(8+8k)p m(t)$ on each side. The joint mass and signed contribution are unchanged by the interchange because the expressions are symmetric.

**Third term.** Use two branches of mass $2pU$ each. On one, Alice and Bob activate independently with probabilities $L(t)/U$ and $m(u)$. Exchange the roles on the other. Use independent fair active signs, giving zero product mean and marginal activation mass $2p(L+Um)$ per side.

## Completing the marginals and auxiliary comparisons

The missing activation mass at $t\in I_k$ is

$$
\begin{aligned}
F(t)&=C L+2p-qU L-(8+8k)p m-2p(L+Um)\\
&=2m\big[(C-qU-p)t^2-p(3+U+4k)\big].
\end{aligned}
$$

We need $F(t)\ge G S y(t)$. Indeed $C>0.97$, $p/S^2=1/[2(1+C)]<0.255$ and $C-qU-p=1.3C-0.7>0.573$ (use $C\ge\sqrt{24/25}>0.9795$). Since $t/S\ge(11/4)2^k$,

$$
(C-qU-p)t^2-GSt
\ge S^2(0.573(11/4)^2 4^k-(55/16)2^k)
\ge0.895 S^2 4^k>p(3.4+4k).
$$

The last step uses $3.4+4k\le3.4\cdot4^k$. Also $F(t)\le (C-qU)U+2p\le0.24+2p=:W$.

Use a branch of mass $W$ on which only Alice may activate. She does so with probability $F(t)/W$, and uses $Q$ times an independent sign of mean $GS y(t)/F(t)$. This gives the required ordinary-to-auxiliary comparison and no ordinary-to-ordinary weak contribution. Use another branch for Bob with $P$. The other active signs have zero correlation with the auxiliary pair. All cross terms with $X$ vanish.

The total positive-branch mass allocated is

$$
qU^2+16pN+4pU+2W\le0.64+16pN+5.6p < q .
$$

Indeed $2^{N-1}11S/4\le1/2$ gives $pN\le0.255 N/(25\cdot4^{N-1})\le0.0102$, and $q>0.98$. Fill the remainder with no activations. This verifies all masses, product means and unbiased signs. For finite lists all conditional answers can be sampled before either choice, giving a probability distribution on finitely many sign strings even though the shared threshold was continuous.

## Why this passes the earlier obstruction

For $S\le1/64$ take Alice's angles $a_j=8\cdot 2^j S\le1/8$. Bob takes the strong axis and the directions along $D(u_i-u_j)$ for every pair of Alice vectors. This differs from the earlier [partition argument](PARTITIONS.md) only in the initial scale, the upper angle and using the strong axis for the endpoint sums. Those sums need only their horizontal projections. The same proof bounds the size of a class starting at index $i$ by $33+16\cdot64\cdot4^i$. Iterating as before excludes every fixed bound on the number of common monotone classes as $S$ tends to zero.

These lists satisfy the new theorem. On Alice's side $t\ge4S$. On Bob's side each nonaxial angle has tangent $(S/C)\cot((a_i+a_j)/2)\ge7S$, hence half-angle tangent at least $7S/(1+\sqrt{1+49S^2})>11S/4$. Thus the construction supplies a local model even for these lists.

## Check

Run `python3 -IBS planes_scales.py`. The replay integrates the two threshold rules by their elementary antiderivatives, checks the mass budget and product means on rational examples, and tests a list spanning many scales against the previous perimeter criterion.

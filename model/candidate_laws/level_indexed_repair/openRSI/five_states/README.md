# How well can a five-state clock reproduce a binary record?

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · 2 January 2027 · partial solution.** An observer asks for a binary output at each use of the same autonomous classical machine. The output and change of internal state may be correlated. For a specified finite record $w$, let $P_5(w)$ be the largest probability of producing it with five internal states, optimizing both the initial distribution and the time-independent transition rule.

**Theorem.** If no five-state machine produces $w$ with certainty, then
$$
P_5(w)\le4/11<1/e.
$$
This proves the uniform bound for five states. It leaves open the sharper one-tick comparison in this dimension and the uniform claim for arbitrary dimension.

[Four-state proof and shared lemmas](../four_states/README.md) · [Enumeration](screen.py) · [Independent enumeration](audit.py) · [Integer polynomial checks](positive.py)

Run `python3 -IBS screen.py` in this directory. It checks the single-tick bound, the arithmetic used below, the finite list and the exact input to the final inequalities. Run `python3 -IBS audit.py` to compare all 42 full assignments against an independent enumeration. Both replays use the Python standard library. The last nine words are eliminated in the text.

**What P can test.** On the [eighteenth-grant releases](RECORDS.md), the five-state theorem bounds the probability of emitting P’s specified slow record by $(4/11)^5$. Keeping both payers on each intake gives a separate bound of $1/4096$ even with six states. Run `python3 -IBS records.py` here.

## How the proof works

A shortest obstruction has six pairwise incompatible possible continuations. Two must have the same best starting state. Following a common output block from that state makes both continuation probabilities large on average. This forces a second state to give particular answers. The new tests compare several such demands, including how much probability can reach a state again when it already spends some probability on an incompatible output.

The proof builds on [Qian’s single-tick argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752), the finite obstruction method of [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178), and the [four-state suffix tests](../four_states/README.md#the-shifted-witness). All inequalities below concern finite words and exact probabilities.

## Reduction to six suffixes

For nonnegative five-by-five matrices $T_0,T_1$ with row-stochastic sum, $T_h(s,z)$ is the joint probability of output $h$ and next state $z$ from $s$. Use zero-based indices and define
$$
q_i=T_{w_i}\cdots T_{w_{n-1}}\mathbf 1,\qquad q_n=\mathbf 1,\qquad
M_i=\max_z q_i(z).
$$
Thus $q_i(z)$ is the probability of the entire suffix $w[i:]$ from $z$, and $M_i\le M_{i+1}$. Suppose $M_0>x=4/11$ for some machine. Mix the two matrices with the positive kernel $T_0=T_1=\mathbf 1\mathbf 1^\top/10$ at sufficiently small positive weight. The strict inequality persists by continuity. For each nonempty suffix choose any maximizing state $h_i$ as its owner and keep that choice fixed, breaking ties arbitrarily. It suffices to test pure starting states since a mixed starting distribution gives an average.

Here are the shared facts we use from the [finite reduction](../four_states/README.md#the-finite-list).

* Deterministic complexity $D(w)$ is the least $j\ge1$ for which $w[j:]$ occurs earlier in $w$, counting the empty suffix. Passing to a factor preserves the strict counterexample whenever the factor still needs more than five states. Take a shortest such factor and complement its symbols if necessary so it begins with 0.
* Both one-symbol truncations have complexity at most five. Prepending one state gives $D=6$. The paired-state argument applied to the overlapping deterministic generators gives length at most $5^2+1=26$. The first six suffixes are pairwise prefix-incompatible. At any state their probabilities sum to at most one, so no state owns three of them.
* There are 44 such words up to complement. For `000001`, the [single-tick proof](../four_states/README.md#the-one-tick-obstruction) bounds success by the maximum of
$$
\binom{k+m-1}{m}\frac{k^k m^m}{(k+m)^{k+m}},
\qquad 1\le k\le5,\quad 1\le m\le6-k.
$$
Checking the 15 pairs gives $(5/6)^6<x$.

Write “incompatible” for suffixes that differ somewhere before the shorter one ends. If $i<j$ first differ at offset $r$, the two prefixes of length $r+1$ are disjoint, so at every state
$$
\frac{q_i}{M_{i+r+1}}+\frac{q_j}{M_{j+r+1}}\le1.
$$
When $r<j-i$, this gives $q_i(h_j)\le M_j(1-M_j)\le1/4$. Such an early mismatch rules out a common owner even for suffixes beyond the first six.

For each collision $i<j<6$ with $h_i=h_j$, we therefore have $w[i:]=WWY$, $w[j:]=WY$, $W=w[i:j]$, and nonempty $Y=w[2j-i:]$. The three suffixes are mutually incompatible. Use the [shifted witness](../four_states/README.md#the-shifted-witness), [last-index test](../four_states/README.md#a-last-index-test-and-the-finite-enumeration) and, when every state owns a first-six suffix, [two further tests](../four_states/README.md#two-further-tests-when-every-state-owns-a-first-five-suffix) with five states throughout. Their proofs use only the threshold $x$, disjointness and the stated ownership conditions. In particular each collision requires a witness $z$ with $q_j(z)>3/11$ and $q_j(z)+q_{2j-i}(z)>7/11$ satisfying the stronger weighted inequality below.

## Shifting further

For each common prefix of length $r>0$ of a colliding pair let $u=i+r$, $v=j+r$, $t=M_j$. At least one state has $q_u+q_v>2x$. This follows by scoring those two terms following the common prefix from the owner and counting zero for failure. Their unconditional expectation is $M_i+t$. When $u\le j$, put $\lambda=(t-x)/(2x+t-1)$. The same expectation shows that some state satisfies
$$
q_u+\lambda(q_u+q_v)>x+\lambda(x+t)=t+\lambda(1-x).
$$
Since $q_u\le t$ and $q_u+q_v\le1$, the four-state proof gives $q_u>3/11$ and $q_u+q_v>7/11$. At $u=j$ use the already chosen witness. An owner $h_s$ is impossible for this test if $s>u$ and the mismatch is before $s-u$, by the $1/4$ bound. Likewise if $s<i$ and the mismatch is before $i-s$, then $q_u(h_s)\le1-M_s/M_i<3/11$ since $M_i\le1/2$.

If at that state another event of mass $>3/11$ is disjoint from both tests, the inequality gives $q_u>x+\lambda(t-x)$. If $u<j$ and the event begins with the opposite letter, then $q_u<8t/11$ because $M_{u+1}\le t$. This is impossible since
$$
x+\lambda(t-x)-8t/11=(33t^2-20t+4)/(11(11t-3))>0.
$$
The script propagates lower bounds for individual suffix probabilities and two-term sums when only one state can satisfy a witness test. Disjoint lower bounds prohibiting a further test need at most two terms in the implemented checks. An untested constraint leaves a possible assignment in the list.

### A self-return

Suppose $u\le j$, suffixes $i,u$ disagree before $r$ and every state except $h_i$ has $q_u+q_v\le2x$. Denote the probability of the common prefix from $h_i$ by $A$, its part ending at $h_i$ by $p$, and put $z=1-A$. Then $q_u(h_i)\le z$. Also
$$
x+t< M_i+t\le2x(A-p)+p,
\quad p>(t-x+2xz)/(1-2x),
\quad z<1-2x<t.
$$
The first inequality also gives $A>x+t$. But $M_i\le pz+(A-p)t$. Substitution gives
$$
(1-2x)(M_i-x)<-(t-x)(t+2x-1)-xz(1-2z)\le0.
$$

### A high maximum

If the witness for $i,j$ owns $s<j$ disagreeing with $j$ before $j-s$, then $M_s<8t/11$ by the block bound. Thus $t>1/2$ and no pair can start at $j$ or later. For every $i<u\le s$ some state has both $q_u>3/11$ and $q_u+q_v>3/4$. Otherwise, throughout all states,
$$
q_u\le3/11+R(1-q_u-q_v),\qquad R=4(8t-3)/11.
$$
Indeed $q_u\le M_s<8t/11$. Taking expectations implies $11M_i\le3+4(8t-3)(7/11-t)\le3433/968<4$. The script checks simultaneous choices for these witnesses, using the weaker mass $8/11$ for disjointness and the same owner restrictions as above.

## Three shifts along a run

Assume a unique collision $(i,j=i+1)$ and a witness at $h_k$ with $k=j+1<D$. Then $w_j=w_k$, since $q_j(h_k)>1/4$. Write $\ell=k+1$, $m=\ell+1$, $y=M_i$, $t=M_j$, $b=M_k$, and $c=M_\ell$. Set $x_0=x$ unless handling a terminal case below with $y>2/5$, where $x_0=2/5$. The score test at $j$ with $x_0$ gives
$$
q_j(h_k)>a=x_0-\frac{(t-x_0)(b-t)}{x_0+2t-1},
\qquad a+b<1.
$$
For the larger $x_0$, first apply the original test to get $b<8/11$. Each earlier $s<i$ must disagree with both $j,k$ before $k-s$, checked in the script. Hence $q_j(h_s)+q_k(h_s)\le1-M_s/b<1/2$ by scoring the first $k-s$ letters of $s$. Each first-$D$ owner assigned at or after $i$, except for $h_i$ and $h_k$, spends at least $y>x_0$ on another disjoint suffix. The same test excludes $h_i$, so $h_k$ is forced again.

Use
$$
\beta=\frac{b-a}{a+2b-1},
\qquad H=a+\beta b=b+\beta(1-a-b).
$$
Scoring $U=q_k+\beta q_\ell$ one step from $h_k$ gives expectation $>H$. At $h_k$, disjointness of $j,k,\ell$ gives $U\le H$. At a state holding a disjoint suffix of mass at least $x_0$, we have $q_k+q_\ell\le1-x_0$ and $q_k\le b$, giving $U\le H$.

If $m<D$ and $w_k=w_\ell\ne w_m$, only $h_\ell$ remains possible, so
$$
q_k(h_\ell)>f=a-\beta(c-b).
$$
A second application from $h_\ell$ with $\gamma=(c-f)/(f+2c-1)$ requires
$$
q_\ell+\gamma q_m>H'=f+\gamma c=c+\gamma(1-f-c)
$$
somewhere. Again only $h_m$ remains. At $h_m$, opposite labels bound the score by $M_m(1-M_m)+\gamma M_m\le(1+\gamma)^2/4<H'$.

**Arithmetic.** For $(A,B,\theta,J)=(a,b,\beta,H)$ or $(f,c,\gamma,H')$, let $C=1/11$ if $x_0=x$, else $C=3/11$. We have
$$
A+2B-1>0,\quad J>(1+\theta)^2/4,\quad J>\theta+(1-\theta)C.
$$
`positive.py` verifies these strict inequalities as polynomials, clearing positive denominators in $r=L(t-x_0)$, $s=L(b-t)$, $u=L(c-b)$, $L=11$ or $5$ respectively. Each leaf has positive constant and nonnegative coefficients. The substitutions $v=1+w$ and $v=w/(1+w)$ for $w\ge0$ cover each split coordinate. Both weights lie in $[0,1)$. For the upper bound $2a+b-1>0$ follows by expansion as in the [four-state run calculation](../four_states/README.md#two-further-tests-when-every-state-owns-a-first-five-suffix). Then $2f+c-1=2a+b-1+(1-2\beta)(c-b)>0$ is immediate when $\beta\le1/2$. Otherwise its minimum over $c\le1$ is attained at $1$, where it is $2(H-\beta)>0$.

**Terminal $m=D$.** If $w_k=w_\ell\ne w_m$ and every $s<i$ has $w_s\ne w_i$, then at each $h_s$ the bound $q_k,q_\ell\le1-x/y\le C$ follows from the initial letter. Thus $U\le\beta+(1-\beta)C<H$, and the analogous last score is below $H'$ as well. At $h_\ell$ the last score is bounded by disjointness and at all remaining states a different suffix of mass at least $y$ excludes either test when required. Here $m$ is incompatible with every $s=i,\dots,\ell$ by first letter.

**Terminal $\ell=D$.** Require $\ell$ incompatible with $i,j,k$. At $h_i$, $U\le1-y-t<3/11<H$. For $s<i$ with mismatch against $k$ before $i-s$, $q_k(h_s)\le1-x/y\le C$ suffices. For the others the script checks disagreement before $j-s$ and incompatibility with $\ell$. Thus $q_k(h_s)\le1-x/t$ and $q_k(h_s)+q_\ell(h_s)<1-x$. Consequently
$$
H-U\ge(1-\beta)(b-1+x/t)-\beta(a-x)
\ge(3/8)(2\sqrt x-1)-(5/8)(2/5-x)>0.
$$
Here $\beta\le5/8$ by the [four-state endpoint argument](../four_states/README.md#001110-owners-01223) at fixed $t$, valid also for $x_0=2/5$ since the derivative numerator becomes $3x_0-1+(t-x_0)(3t-1)/(x_0+2t-1)>0$ and $a\ge3/11$ at the upper endpoint $a+b=1$.

## Finite enumeration

Run `python3 -IBS screen.py` and `python3 -IBS audit.py` in this directory. The first script enumerates owner strings in order of first appearance, then assigns witnesses to collision pairs. A state is excluded when strict lower bounds on two disjoint sets of suffix events add to at least one. The independent [audit](audit.py) generates eventually periodic output streams and partitions suffix indices into owner classes. Its search assigns shifted witnesses simultaneously. The two methods agree on all 44 words before the tests and on all 42 assignments of owners and collision witnesses afterwards.

Projecting to the first six owners gives 13 owner strings on nine words. There are 17 choices including the witnesses. The digits in the last column give the witness states for the pairs $(i,j)$ in lexicographic order. A spare is a state owning none of the first six suffixes.

| Word | First six owners | Witness choices |
|---|---|---|
| 00010100 | 012324 | 1 |
| 00100101 | 012013 | 44 |
| 00100101 | 012034 | 1, 3 |
| 00101110 | 012133 | 44 |
| 01001000 | 012013 | 24, 44 |
| 01001000 | 012034 | 2 |
| 01010001 | 010122 | 344, 433 |
| 01010001 | 012133 | 44 |
| 0101011 | 010123 | 24 |
| 0101011 | 010234 | 3 |
| 0101100 | 010223 | 44 |
| 01011110 | 010223 | 43, 44 |
| 011101111 | 012203 | 44 |

## Final exclusions

Below, a state pays a charge $c$ away from two suffixes if it devotes at least $c$ probability to events disjoint from both. Thus the sum of their two incompatible suffix probabilities is at most $1-c$. When we ask to emit a prefix and score a continuation, a failed prefix scores zero. The expected score is consequently bounded by the probability of the prefix times the largest score at any next state.

Use the following consequence of the common linear test. For a shift $u,v$ from a collision $i,j$, put $t=M_j$. A universal inequality $q_u\le c+R(1-q_u-q_v)$ with $c,R\ge0$ implies $x<M_i\le c+R(1-x-t)$. When $c\le1/4$, choosing $R=(t-c)/x$ contradicts this by the four-state argument (or by increasing $c$ to $1/4$ on the upper bound). If $c=3/11$, the same conclusion holds for $t\ge1/2$, since $(t-c)(1-x-t)$ decreases on that interval and already at $t=1/2$ is strictly below $(x-c)x$.

### 00101110, 01010001, 0101100, 01011110

For the first two words with owners 012133, shift $(1,3)$ one step to $(u,v)=(2,4)$. For the last two, shift $(0,2)$ one step to $(1,3)$. In each case $h_v=h_{v+1}$, $M_v\le1/2$, and the $u,v$ mismatch is before $v-u$. At $h_u$, the block test gives $q_u+q_v\le1-q_u<1-x$. All other occupied states own a first-six index outside $u,v$, while the spare witnesses at least one collision whose second index is outside $u,v$ by the table. They therefore pay more than $3/11$ away from the pair. No state gives $q_u+q_v>2x$.

For 01010001 with owners 010122, one spare $z$ witnesses both $(1,3)$ and $(4,5)$ and the other witnesses $(0,2)$. Only $z$ can give $q_3+q_5>2x$. Put $a=q_3(z)$, $b=q_5(z)$, $t=M_3$. Shifting $(1,3)$ by two gives $a+b>x+t$. Opposing first letters give $a\le M_4(1-b)$, while $M_4\le1/2$ and $M_4\le1-M_5\le1-b$. Hence $b>5/11$ and $3/11<a<36/121$. The function $1+a-\sqrt a$ increases above $1/4$, so $a+b\le1+a-\sqrt a<91/121$, $t<47/121$, $\lambda<3/14$. Thus $a>x-\lambda(1-x-t)>x-(3/14)(3/11)>36/121$, impossible.

### 00010100 with owners 012324

Write $y=M_2\le1-t$, $t=M_4$, $b=q_4(h_1)>3/11$. By the mismatch of 1 and 4 at offset one, $M_1\le M_3(1-b)$, hence $M_3>1/2$. From $h_1$ emit 0 and score $q_2+R q_5$ with $R=(1-t)^2/t$. Its expectation exceeds $x+3R/11>1-t$ for $1/2<t<7/11$, by equality at $1/2$ and the positive derivative of the difference. At $h_2$ the score is at most $y+R(1-y-t)\le1-t$. At $h_5$ it is at most $t(1-M_5)+R M_5\le1-t$. At $h_3$ the bound is $t(1-M_3)<t/2<1-t$ since 3 and 5 have disjoint suffixes starting with 1.

At $h_0,h_1$ we have $q_5\le1-x/y\le3/11$. At $h_0$ also $q_2\le1-x/y$ by the mismatch at offset one. At $h_1$, both 2 and 4 differ from 1 at offset one and are mutually disjoint, so $q_2\le1-x/t-b<3/11$. Thus the score is at most $3(1+R)/11\le1-t$ since $t(1-t)\ge28/121>3/14$.

### 00100101 with owners 012013

The spare $z$ witnesses both pairs. Put $a=q_3(z)>3/11$, $b=q_4(z)$, $c=q_7(z)=P_z(1)$. Since $7/11<b+c<8/11$, the weighted test for $(1,4)$ gives $b>x$, so $c<4/11$. Emit 0 from $z$ and score $U=q_4+(4/7)q_5$. The expectation is $a+(4/7)b>(1-c)7/11$. At $h_0$ or $h_1$ we have $U\le7/11$ by a disjoint assignment. At $h_5$, $q_4\le M_5(1-M_5)$, so $U\le121/196$. At $h_2$, $p=P(1)\ge M_2/M_3>4/7$, $q_4\le1-p$, $q_5\le p-x$, giving $U<7/11$. At $z$ itself $q_5\le c$ and $b\le M_4<7/11$. Thus $(1-c)U(z)-(4/7)b\le(3/7-c)b+(4/7)c(1-c)\le3/11$. No state gives the required score.

### 01001000 with owners 012013

Put $t=M_4$. If $h_2$ witnesses $(0,3)$, then $q_2(h_2)\le M_4(1-q_3(h_2))<8t/11$ by the mismatch at offset one. The spare witnesses $(1,4)$ and satisfies $q_2\le M_3(1-q_4)<8t/11$. Apply the common linear bound for $(1,4)$ with $r=1$, $c=1/4$, $R=(t-c)/x$. At $h_5$ use the early mismatch, at paired owners a disjoint charge $x$, at $h_2$ or the spare a charge $3/11$ and $8t/11\le c+3R/11$.

Otherwise the spare $z$ witnesses both pairs, and $q_3(z)>x$ because $q_4(z)>3/11$ is disjoint from 3 and 6. Opposite labels give $q_3(z)\le t(1-q_4(z))<8t/11$, hence $t>1/2$. First exclude $q_3(h_2)>3/11$. In that case shift $(0,3)$ by two as in the next paragraph for 012034 with $s=M_3$ and a spare in addition. Reset $c=m(1-m)$ and $R$ to the displayed maximum in that argument. At the spare $q_4>3/11$ charges the sum and $q_2<8s/11\le c+3R/11$ since $R\ge(s-c)/x$. This excludes that case. Now $q_3(h_2)\le3/11$. Resume the shift of $(1,4)$ by two with $c=3/11$ and $R=(t-c)/x$. At $h_5$, $q_3\le1/4$. The paired owners pay $x$, and at $z$ use $8t/11\le c+3R/11$ and $q_4>3/11$.

### 01001000 with owners 012034

Shift $(0,3)$ by two. Put $s=M_3$, $m=M_5$, $c=m(1-m)$. At $h_5$, $q_2\le c$ by early mismatch. At $h_2$ the witness $q_3>3/11$ gives $q_2/m+q_5<1-3/11$, since 2 and 5 mismatch at offset 2 and 3 differs from both at 1. All other states spend $x$ away from 2 and 5. Thus $q_2\le c+R(1-q_2-q_5)$ globally with
$$R=\max\{(s-c)/x,(s-c)/(3/11+s(1/m-1))\}.$$
In the second term we used that $(q-c)/(3/11+q(1/m-1))$ increases with $q$. The first term gives the ordinary contradiction. For $m\le4/5$ the other denominator is at least $x$. For $m\ge9/10$, $c\le1/11$ and $(s-c)(1-x-s)$ decreases from $(x-c)3/11$ on $s\ge x$. In the intermediate range the denominator exceeds $3/11+x/9$, $c\le4/25$ and
$$(s-c)(1-x-s)/(x-c)\le(1-x-c)^2/(4(x-c))<3/11+x/9,$$
by convexity and testing $c=0,4/25$. Hence $R(1-x-s)\le x-c$ throughout, a contradiction.

### 0101011 with either ownership pattern

This calculation works for a collision $(0,2)$ witnessed by $h_4$ if all the remaining states are $h_1,h_3,h_5$ or $h_1=h_3,h_5$ and one spare. Write $p(z)=q_6(z)$ for the probability of emitting 1. Put
$$
t=M_2,\quad b=M_4,\quad m=M_5,\quad
a=x-\frac{(t-x)(b-t)}{x+2t-1}.
$$
The shifted witness gives $A=q_2(h_4)>a$ and $A>3/11$, so $b<8/11$. As in the four-state run test, $a+b<1$ implies $a>3/11$, hence $a>b(1-b)$. Define
$$
r_0=1-a/b,\qquad P=\frac{b(1-b)}a,\qquad R=b+1/16,\qquad H=a+Rb.
$$
We use the following inequalities, checked below for all $x\le t<1-x$, $t\le b<8/11$.
$$
b>(1+r_0)^2/4,\quad P<x+t,\quad
H>\max\{(1+R)^2/4,\ (1-R)b+R(1-x),\ P(b+R(1-b))\},
$$
$$
P>x/t\implies H>b+R(1-x-t).
$$

**First score.** From $h_4$ emit 01 and score $q_4+r_0 p$. The unconditional expectation is $A+r_0 b>b$. A state reached on this block must therefore supply the required score after multiplication by $1-p(h_4)$, an upper bound on successful block mass.

* At $h_4$ itself, $(1-p(h_4))(b+r_0p(h_4))\le b$ as $0\le r_0<b$.
* At $h_0$ the disjoint probabilities $q_0,q_2$ leave less than $1-2x<b$.
* At $h_5$, with $p=p(h_5)\ge m$, the score is at most $m(1-p)+r_0 p\le(1+r_0)^2/4<b$.

So another state must have $p<P$, since $q_4+r_0p\le1-(1-r_0)p$.

**Second score.** From $h_4$ emit 0 and score $q_3+R q_5$. Its expectation is $A+Rb>H$. Here $0<R<1$. At $h_0$ and $h_4$ the score is at most $p$, bounded by $1-x-t$ and $1-A-b$ respectively. Both are below $H$ by $a>3/11$ and $b\ge x$. At $h_5$ the mismatch between 3 and 5 at offset one gives $q_3\le m(1-m)$, hence the score is at most $(1+R)^2/4$. At $h_1$ we have $q_3\le b$ and $q_3+q_5\le1-x$. These states all fail the score test.

Any state with $p<P$ fails as well, since $q_3\le bp$ and $q_3+q_5\le p$ give a score below $P(b+R(1-b))$. For owners 010123 this covers the spare because $h_1=h_3$ already has $p\ge M_1+M_3>x+t>P$. For owners 010234 we need only consider $h_3$ when $h_1$ has $p<P$. Then $p(h_1)\ge M_1/t>x/t$. Shift $(0,2)$ by one. The average of $q_1+q_3$ exceeds $x+t$. Only $h_3$ can do this, since $h_1$ has $p<P<x+t$ and all other states pay a disjoint first-six charge $x$. Hence $q_5(h_3)<1-x-t$ and its score is bounded by $b+R(1-x-t)<H$. This is the contradiction.

**Arithmetic.** The function `pair_case` in `positive.py` substitutes $t=(4+7r)/(11(1+r))$ and $b=(t+(8/11)s)/(1+s)$ with $r,s\ge0$. It clears positive denominators and proves the five strict comparisons on finite $r,s$ by the coefficient test above. For the implication it checks one of the alternatives $P<x/t$ or $H>b+R(1-x-t)$ on each region. Both excluded endpoints $t=7/11$, $b=8/11$ are already impossible by the strict witness bounds.

### 00100101 with owners 012034

Put $t=M_3$, $b=M_4$, $m=M_5$, $p(z)=q_7(z)$, the probability of a first 1. The witness for $(0,3)$ is either $h_1$ or $h_4$.

**Witness $h_1$.** The weighted test for $(0,3)$ shifted one step must be passed by $h_4$. The owners $h_0,h_2,h_5$ pay a disjoint $x$ on $q_1+q_4$. At $h_1$ we have $q_3>3/11$, so $q_1+q_4<8/11$ and $q_1\le t(1-q_3)<8t/11$ by the mismatch at offset one. These bounds exclude the weighted test by the quadratic comparison in “Shifting further”. Thus at $h_4$, $A=q_1(h_4)$ exceeds
$$
a=x-\frac{(t-x)(b-t)}{x+2t-1}
$$
and $A>3/11$ so $b<8/11$. Use exactly $r_0,P,R,H$ from the 0101011 calculation with these values of $t,b,a$.

From $h_4$ emit 010 and score $q_4+r_0 p$. Its expectation is $A+r_0 b>b$, and as before the score after multiplication by $1-p(h_4)$ is too small at $h_4$ or $h_5$. At $h_0$ the pair 0,3 leaves less than $3/11$. At $h_1$ the disjoint charges $q_1>x$ and $q_3>3/11$ leave less than $x$. Therefore $h_2$ must supply $p(h_2)<P$. From $h_4$ emit 0 and score $q_2+R q_5$ with expectation $A+Rb>H$. At $h_5$ the early mismatch gives $q_2\le m(1-m)$, so the score is at most $(1+R)^2/4$. At $h_2$ use $q_2\le t p\le bp$ and $q_2+q_5\le p$ to bound the score by $P(b+R(1-b))$. All other states pay $x$ and have $q_2\le b$, giving at most $(1-R)b+R(1-x)$. The arithmetic already checked excludes all three.

**Witness $h_4$.** Here $a=q_3(h_4)>3/11$. First note $q_4(h_2)\le3/11$. Otherwise use the proof for 01001000 with owners 012034 with the charge $q_4$ in place of $q_3$. Suffix 4 is incompatible with both 2 and 5 at offset zero, and the 2 and 5 mismatch still has offset two. All other states except $h_5$ pay $x$ away from 2 and 5. Also $q_4(h_5)\le1/4$ by the early mismatch.

After shifting $(0,3)$ one step only $h_1$ can give $q_1+q_4>x+t$ because $h_4$ pays more than $3/11$ and the other states pay $x$. Put $B=q_4(h_1)$, so $B>x$ since $M_1\le t$. Let $p_1=p(h_1)$, $p_4=p(h_4)$ and $r_0=1-x/B$, so $0<r_0<B$.

Emit 010 from $h_1$ and score $q_4+r_0 p$. The expectation is $M_1+r_0 B>B$. At $h_1$ the scaled score $(1-p_1)(B+r_0 p_1)$ is at most $B$. At $h_2,h_5$ the score is at most $3/11+(8/11)r_0<B$ since $B(1-B)\le1/4<8x/11$. At $h_0$ the pair 0,3 leaves less than $3/11$. Thus
$$
B<(1-p_1)(b+r_0p_4).
$$

Choose $a_0=\min(a,x)$ and $R=1-a_0/b$, so $r_0\le R<b$ by $a_0>1/4$ and $B\le b$. From $h_4$ emit 0 and score $U=q_4+R q_5$ with expectation $a+Rb\ge b$. At $h_1$,
$$
U\le B+R p_1<(1-p_1)(b+r_0p_4)+R p_1\le b+R p_4.
$$
At $h_4$ itself $U\le b+R p_4$. Since $p_4>0$ by the positive-kernel convention, both scaled scores $(1-p_4)U$ are strictly below $b$. At $h_0$ the charge for 0,3 suffices. At $h_2$ we have $U=(1-R)q_4+R(q_4+q_5)\le3/11+Rx<b$ by $b\ge x$, $a_0>3/11$ and $(b-x)(b-3/11)\ge0$.

It remains to bound the score at $h_5$ by less than $b$. At $h_4$, the events 01 and 00 are disjoint and the probability of 00 is at least $a/m$. The weighted test on 3 and 6 therefore gives
$$
a(1-\lambda(1/m-1))> x-\lambda(1-x-t) >
\frac{(2+\lambda)^3}{27(1+\lambda)^2},
\qquad \lambda=\frac{t-x}{2x+t-1}.
$$
To check the last inequality, substitute $t=(4+7r)/(11(1+r))$, $\lambda=3r/(1+4r)$, $r\ge0$. Clearing positive denominators gives
$$
20+269r+444r^2-2026r^3+6527r^4>0,
$$
by the negative discriminant of the quadratic after factoring $r^2$ from the last three terms. The fraction on the right is the maximum of $(m-\lambda(1-m))(2-m)^2/4$ on $0\le m\le1$, at $m=(2+4\lambda)/(3+3\lambda)$ by differentiation. The coefficient of $a$ is positive by the same inequality. Hence $a>m(2-m)^2/4$. The same holds for $x$ since this last expression is at most $8/27$. It follows that
$$
a_0>m(2-m)^2/4\ge b(2-m)-b^2/m,
$$
by completing a square. Thus $U(h_5)\le m(1-m)+Rm<b$, the last contradiction.

### 011101111 with owners 012203

Write $A,B,C,C,A,D$ for the owners in order and $Z$ for the spare. Put $b=M_2$, $t=M_4$. At $C$ the initial blocks 11 and 10 give $q_2/t+q_3\le1$, so $b\le t(1-b)$. From $b>x$, $t<1-x$ it follows that $t>4/7$ and $b<7/18$.

Emit 1 from $C$ and score $q_3+q_4$. The expectation is $M_2+M_3>2x$. Each of $A,B,C,D$ owns another first-six suffix, so $q_3(Z)+q_4(Z)>2x$. Hence $q_1(Z),q_2(Z)<3/11$. At $A,D$ we have $q_1,q_2\le1/4$ and at $C$ we have $q_1\le1/4$, all by early mismatches.

Suppose $q_5(B)>x$. Then $q_2(B)<3/11$ since 1,2,5 are mutually incompatible. Emit 1 from $B$ and score $q_2+q_6/4$. At $C$ the score is at most $b+(1-2b)/4<4/9$ since 6 is incompatible with 2 and 3. Elsewhere $q_2\le3/11$, so the score is at most $3/11+(8/11)/4=5/11$. This contradicts the expectation $q_1(B)+q_5(B)/4>5/11$.

Thus $q_5(B)\le x$. Finally emit 0 from $A$ and score $q_1+q_5/4$. Outside $B$ the score is at most $5/11$ by $q_1\le3/11$. At $B$ it is at most $b+x/4<95/198$. Both bounds contradict the expectation $M_0+t/4>x+1/7=39/77$.

## Conclusion

Every shortest obstruction contradicts $M_0>4/11$. The factor reduction and convexity in the initial distribution now give the asserted bound on the full binary record, including for a distribution prepared by a previous calibration. The proof uses the same transition matrices on every use. A timed external input or a machine retaining additional memory falls outside the theorem.

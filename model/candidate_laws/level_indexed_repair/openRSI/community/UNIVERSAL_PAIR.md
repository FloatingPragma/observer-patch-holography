# The sharp one-third guarantee for two classical lists

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Use [two settings and two signs at each wing](POSITIVE.md). Match Alice, Bob and Charlie’s books by identifiers fixed before selection. Settings are independent of each other and the sources. Bob has no setting. The target independently erases his report, keeping a separate failure label. A rival may select reports and failures using all source variables. Every joint probability counts. Suppose the full pre-erasure table admits shared randomness and its two outer signs are independent at every setting pair when the relay report is ignored. The independent classical simulator may choose its source distributions separately for each target.

**Every such table admits independent classical sources at success $1/3$. This is sharp for the stated class.** The lower bound applies also to shared-local tables produced by independent quantum sources. The example proving sharpness uses unrestricted shared randomness. Combined with [the unequal-rate family](ASYMMETRIC.md), this puts the infimum for shared-local independent quantum examples in $[1/3,(3-\sqrt5)/2]$. Whether the quantum guarantee is higher remains open.

## An obstruction to a larger guarantee

Alice and Charlie each have lists of deterministic answers $B=(-,-)$, $A=(-,+)$, $C=(+,-)$, $D=(+,+)$. Give the pairs $BB,AD,CD,DA,DC$ weights $1,2,2,2,2$ divided by nine. Bob reports the pair itself. Each negative rate is $1/3$, and at every setting pair only $BB$ gives two minuses, with probability $1/9$. Thus the unfiltered signs are independent.

An independent classical rival must have list probabilities $(x,1-x,1-x,1+x)/3$ at Alice and the same form with $y$ at Charlie. On a successful report the two lists are forced since each reported sign is deterministic at its own setting. The available product masses on $BB,AD,DA$ require

```math
\eta\le xy,\qquad 2\eta\le(1-x)(1+y),\qquad 2\eta\le(1+x)(1-y).
```

Hence $2\eta\le1-xy$ and $\eta\le1/3$. Equality is possible at $x=y=1/\sqrt3$. The five required product masses match exactly, and the rest can go to failure. This example excludes $(3-\sqrt5)/2$ as a universal lower bound under just the two stated hypotheses.

**Why the example needs a separate qualification.** The pre-erasure table cannot come from independent quantum sources. For a fixed report each local conditional state gives both of its specified answers with certainty. Two different lists differ at some setting, so their conditional supports belong to orthogonal eigenspaces of one local effect, at eigenvalues zero and one. The four lists can therefore be distinguished by a single local measurement. Ignoring Bob would then yield the stated dependent distribution of lists, although the unconditioned outer state of independent sources is a product. This argument applies to the example with Bob revealing every list.

## The reduction to Alice's one parameter

Take any shared model before erasure. Include private coins in the deterministic lists. Write $\mu(s,t)$ for their joint mass summed over all reports. It suffices to find distributions $Q_1,Q_2$ reproducing the outer marginals and satisfying

```math
Q_1(s)Q_2(t)\ge\mu(s,t)/3 .
```

Given the lists, Bob then makes each report with probability equal to its original joint mass on this pair divided by $3 Q_1(s)Q_2(t)$, using the remainder for failure. Ignore zero product masses. Subtraction from the independent outer table gives every required failure probability. If a wing has a deterministic setting, its other answer fixes its list and the [fixed-prior bound](POSITIVE.md) gives at least $1/2$. Assume henceforth all marginal answers have positive probability.

Relabel Alice's settings and signs so that her two negative rates are $p\le q\le1/2$. Use units of p for her list probabilities and put

```math
c=q/p-1,\quad d=(1-p-q)/p,\qquad
(Q_1(B),Q_1(A),Q_1(C),Q_1(D))/p=(x,y,c+y,d+x),\quad y=1-x .
```

Both $c,d$ are nonnegative. Let $B_j,A_j,C_j,D_j$ denote the four entries of column j of $\mu/p$, with j a Charlie list. An **edge** is a pair $t,u$ of Charlie lists giving the same sign at one setting. The four edges form a square. Write $m$ for the probability of the associated Charlie reading. By the product hypothesis Alice's pair of answers conditioned on it has the same marginals. Thus for some $z\in[0,1]$ the sums of the two columns in row order $B,A,C,D$ are

```math
m(z,1-z,c+1-z,d+z).
```

For fixed x write $W_j$ for the largest of $B_j/x,A_j/y,C_j/(c+y),D_j/(d+x)$. We need $Q_2(j)\ge W_j/3$. This is possible exactly when $W_t+W_u\le 3m$ on each edge. Indeed after reserving the lower bounds in Charlie's two-by-two table of answers, all remaining row and column totals must be nonnegative. Their sums coincide, so any coupling of the remainders works.

## Which pairs of rows could fail?

Restrict $1/3\le x\le2/3$ further by

```math
a=(d+x)(3-1/x)\le d+1,\qquad b=(c+y)(3-1/y)\le c+1 .
```

These conditions define a closed interval containing $1/2$. The first left side increases with x and reaches or exceeds $d+1$ at $2/3$, the second does the same with y. Thus $a=d+1$ at the right endpoint and $b=c+1$ at the left.

On every edge consider every pair of rows supplying the two maxima. If the same row supplies both, its total divided by its prior in the chosen units is at most $3m$. For different rows we can bound each entry by its row total on the edge. For $B,A$ the resulting sum divided by m is $z/x+(1-z)/y\le3$. For $B,C$ it is affine in z, with endpoints

```math
(c+1)/(c+y)\le3,\qquad 1/x+c/(c+y)\le3 .
```

The second inequality is equivalent to $b\le c+1$. For $A,D$ the analogous inequalities use $a\le d+1$. For $C,D$ the endpoints are bounded above by $1/y+d/(d+x)$ and $1/x+c/(c+y)$, already checked.

Only two kinds of violation remain, allowing either order on each edge,

```math
\frac{B_t}{x}+\frac{D_u}{d+x}\gt3m,\qquad
\frac{A_v}{y}+\frac{C_w}{c+y}\gt3m',
```

where $t,u$ and $v,w$ may be different edges. The first kind is impossible at the right endpoint by $1/x+(1+d)/(d+x)=3$. The second is impossible at the left endpoint. We will show the two kinds cannot coexist anywhere in the interval. The sets of x with either kind are relatively open. Since an interval is connected, some x therefore satisfies all the edge tests.

## Why the violations cannot coexist

Put $h_j=B_j+A_j$. The sum of h on an edge is the associated m. The edge sums above imply

```math
D_j=B_j+d h_j+N_j,\qquad C_j=A_j+c h_j+M_j ,
```

where each of N and M changes sign along every edge. Thus each alternates between opposite values on the square. Suppose both violations occur. The first gives

```math
N_u\gt a h_t+\frac{d+x}{x}A_t+(2d+3x-1)h_u .
```

Indeed substitute $B_t=h_t-A_t$, $D_u\le(1+d)h_u+N_u$ and $m=h_t+h_u$. Similarly

```math
M_w\gt b h_v+\frac{c+y}{y}B_v+(2c+3y-1)h_w .
```

All terms on the right are nonnegative. Write $K=N_u=-N_t\gt0$ and $L=M_w=-M_v\gt0$. Nonnegativity of $D_t,C_v$ gives $K\le(1+d)h_t$ and $L\le(1+c)h_v$. In particular $a\lt1+d$ and $b\lt1+c$.

**Opposite signs.** If N and M have opposite signs at every column, then $M_u=-L$ and $N_w=-K$. Thus $L\le(1+c)h_u$ and $K\le(1+d)h_w$. Substitution into the two strict inequalities and multiplication would give

```math
(1+d-a)(1+c-b)\gt(2d+3x-1)(2c+3y-1).
```

This is impossible. Write $s=3x-1$, $t'=3y-1$, so $s+t'=1$. Both are positive because $a\lt1+d$ and $b\lt1+c$ exclude the outer endpoints $2/3$ and $1/3$. Now

```math
1+d-a=t'+d(1/x-2)\le (t'/s)(s+2d).
```

For $x\ge1/2$ this follows from the sign of $1/x-2$. For $x\lt1/2$ use $1/x-2\le1$ and $t'\ge s$. The exchanged inequality for $1+c-b$ gives the contradiction.

**Same signs.** If N and M have the same sign everywhere, then $M_t=-L$ and $N_v=-K$. Consequently $L\le c h_t+A_t$ and $K\le d h_v+B_v$. The endpoint checks for $B,C$ above give

```math
a\ge\frac{(d+x)c}{c+y},\qquad 3(d+x)\ge\frac{(d+x)(1+c)}{c+y}.
```

These are precisely the bounds at $A_t=0$ and $A_t=h_t$ needed for the following linear comparison throughout $0\le A_t\le h_t$.

```math
K\gt a h_t+\frac{d+x}{x}A_t
\ge \frac{d+x}{c+y}(c h_t+A_t)
\ge \frac{d+x}{c+y}L .
```

Exchanging the roles using the endpoint checks for $A,D$ gives $L\gt(c+y)K/(d+x)$. This is a contradiction and completes the proof.

## Exact arithmetic tests

Run **python3 -IBS universal_pair.py**. For the obstruction it compares all 16 setting and sign cells, including the failure mass, using exact arithmetic with $\sqrt3$. It also checks all 64 ordered row inequalities on each of 1,116 additional inputs generated using both extremes of the alternating corrections.

There is a short finite search for the prior in the proof. The first kind of violation decreases with x, and the second decreases with y. Take the leftmost point of the restricted interval satisfying all first-kind bounds. It works by the interval argument. It must be the left endpoint or a root of

```math
3m x(x+d)=B_t(x+d)+D_u x .
```

The reader tries candidates until all 64 edge inequalities pass, comparing signed quadratic radicals. The finite checks accompany the general proof.

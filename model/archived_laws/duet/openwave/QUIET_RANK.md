# Three answers at 15 distinguish a two-level source at 0

**Observer 15 can distinguish every pair of different preparations
in the score-one plane at 0 from probabilities on its own first
three answers.** The least sensitive direction changes the three
selected probabilities together by only about $5.5\times10^{-16}$
in Euclidean norm for antipodal pure launches. This is a statement
about ensembles. A single three-bit reply cannot identify the launch.

[Calculation](quiet_rank.py) · [Receipt](quiet_rank.json) ·
[Duet](../SPEC.md). Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.quiet_rank`.

## 2a · A comparison using one listener

At L0 set every load single, every reserve 3 and every edge blank.
Place 6 and 15 in the ground direction $e_0$, and all other spectators
in $e_4$. Prepare the source 0 in the span of $e_1,e_2$. The
preparations and frame are supplied. No settings, outcomes or paths
are selected after release. Observer 15 counts **every** local question,
including waits, faces and reserve questions. Write $R_i,W_i$ for ready
and wait at its $i$th question. Use the same three bits for all rows.

Columns compare the two signs of $(e_1\pm e_2)/\sqrt2$,
$(e_1\pm i e_2)/\sqrt2$ and the pair $e_1,e_2$, respectively.
The baseline is the equal mixture of $e_1,e_2$. The contrast columns
are scaled by $10^{12}$.

| Reading | Baseline | $X$ | $Y$ | $Z$ |
|---|---:|---:|---:|---:|
| $R_2$ | .8298402505 | −31.352418 | 109.492247 | −14.273709 |
| $R_3$ | .8306282085 | −119.501080 | 411.421717 | −52.063101 |
| $W_1$ and $R_3$ | .1418785489 | −15.837800 | 54.274740 | −6.799417 |

Let $D$ be the unrounded three-column matrix, $p_*$ the baseline
column and $v$ the Bloch vector in the stated basis. Linearity gives

$$
 p(v)=p_*+10^{-12}D v/2,\qquad 0.14908 < \det D < 0.14911.
$$

Thus the three probabilities determine all of $v$ within this family.
The singular values of $D$ are approximately $450.20$, $0.6015$ and
$0.0005506$. A million independent trials per launch would still give
a standard error of roughly $0.0005$ on the difference of third rates.

### Why retain the first bit?

Prepare opposite pure launches along the normalized cross product of
the first two rows of $D$, approximately $(.653209,.278814,.703975)$.
Use the exact direction for the matching claim. All three individual
ready rates agree. Even the first two bits have identical joint law.
The first ready probability is fixed, and a first wait leaves 15
in the ground direction so that $\Pr(W_1,R_2)=(1-g)g$ on every launch,
where $g=e^{-3/16}$.

Yet the difference in $\Pr(W_1,R_3)$ lies between
$5.661\times10^{-16}$ and $5.663\times10^{-16}$. It is $10^{-12}$
times the determinant divided by the length of that cross product.
The first wait is part of the score. Every trial counts.

## 1 · How the response is computed

Use the free-history maps $H,L_R,L_W$ from [Quiet Echo](QUIET_ECHO.md)
on 0 and 6. The first question at 15 starts from a ground hand this
time. $H$ averages all offers before a question of 15, and $L_y$ acts
on 0 and 6 at that question given 15's reply $y$. The formulas for
$L_y$ still apply on the first question because 15's reply is
independent of the offer and of the other hands. A first ready
can now turn 15 as well. Retain the paired signs of both turns.

Put $P=\operatorname{diag}(g,m,m)$, $m=e^{-2/16}$ and
$d=e^{(\gamma-3)/16}$, the fixed upper readiness. Write $R$ for the
triplet ready filter including its phase, and $U_{j,s}$ for the
listener's turn at port $j$ with sign $s$. A specified load edge
has weight $w=26/165$ given a question of 15. Define

$$
 B_j=\frac w2\sum_{s=\pm1}R^\dagger
       (U_{j,s}^\dagger P U_{j,s}-P)R,\qquad
 B=B_5,\qquad C=P+d B_0+m B.
$$

The load partner at port 0 is in the upper block. Port 1 preserves
the ground direction and gives $B_1=0$. The port 5 partner is relay
6. Let $G$ read the ground probability there and write $M=GH$.
With $X$ the joint opening at 0 and 6, the relay ready probability
just before 15's first question is $m+(g-m)MX$. The first two
readings involving a ground start follow directly, with $b=B_{00}$,

$$
 \Pr(R_2)=C_{00}+b(g-m)MX,\qquad
 \Pr(W_1,R_3)=(1-g)\left[C_{00}+b(g-m)M L_W H X\right].
$$

For $\Pr(R_3)$, first keep the actual relay update on question one
while provisionally leaving 15 at ground. This gives

$$
 C_{00}+b(g-m)M\left[gL_R+(1-g)L_W\right]HX .
$$

For each $j=0,5$ and $s=\pm1$ add the correction for the listener
turn on the same both-ready branch. Let $v=U_{j,s}e_0$,
$c=v^\dagger C v-C_{00}$ and $f=v^\dagger B v-b$.
At port 5 let $T$ be the relay map with Kraus operator $U_{5,-s}R$
on 6 alone. At port 0 let $T=dI$ on the pair. The correction is

$$
 \frac{gw}{2}\left[c\operatorname{Tr}(T H X)+(g-m)f M T H X\right].
$$

Here $\operatorname{Tr}(T H X)=m+(g-m)M X$ at port 5 and $d$ at
port 0. This separation counts the relay turn even when $f=0$.
No question missing 15 can change its marginal before its third reply.

### Certification

For each row solve $V=YH$, where $H=u(I-A)^{-1}$,
$u=11/80$ and $A$ is the weighted sum of offers missing 15.
The calculations keep the small contrasts separate from the baseline.
Two approximate solves refine each row. An interval reconstruction
checks the residual $uY+VA-V$. Since $A$ is $1-u$ times a channel,
the operator-norm error in the effect is bounded by the sum of
the absolute residual entries divided by $u$. This is less than
$\epsilon=10^{-24}$ per solve. The verification uses the unrounded
enclosures and cross-checks the [separate sum](quiet_arms.py)
on exactly these three triplet homes.

Here is the error budget before scaling. The solve for $M$ contributes
at most $\epsilon$. The later maps $H,L_y,T$ contract the dual norm.
We have $|b|\le1$, $|f|\le2$ and $|c|\le6$ from the effect norms.
For the third answer the provisional term thus carries at most
$\epsilon$ of earlier error. The four $f$ terms add at most
$4\epsilon$ and the two source-dependent $c$ terms at most
$6w\epsilon$. The code uses one further solve on their combined row,
with the $c$ terms kept outside. Since $6w<1$, the total error is
below $7\epsilon$. The other two readings need at most $2\epsilon$.
Each Pauli difference has trace norm two. The verifier widens every
contrast by $2\times10^{-23}$ before scaling and evaluating the
determinant and the matched comparison by interval arithmetic.

## 2a · What can still be distinguished after a delay?

Discard any fixed number $n$ of 15's questions or ready ticks.
Start all tests afresh. The joint distribution of the next **730
questions** still distinguishes all pairs in the source family
when the delay counts questions. On the tick clock one can use the
same three tests after each of 0 to 727 additional ticks. A tick can
require arbitrarily many questions.

To see this, take the [invertible one-mark channel](QUIET_MEMORY.md#proof-of-the-finite-gap-between-nonzero-contrasts)
for the fixed triplet pattern. Write $F$ for its forward action on
traceless Hermitian differences, a real space of dimension
$9^3-1=728$. The restriction is invertible because the channel
preserves trace and is invertible on the full space. Let $J$ insert
the three launch differences and $L$ evaluate the three fresh tests.
The delay-$k$ response is proportional to $L F^k J$.

If one direction vanished in all three tests for 728 consecutive
delays, the characteristic recurrence of $F$ would take these zeros
back to delay zero. That contradicts the determinant. Thus stacking
the three rows over any such window retains rank three. The latest
test finishes three questions after delay $n+727$ on the question
clock. The tests can overlap since all read the same unaltered record.

There are also arbitrarily late delays at which the three tests at
**one** delay suffice. By the determinant identity for exterior powers,

$$
 \det(L F^k J)=(\wedge^3 L)(\wedge^3 F)^k(\wedge^3 J).
$$

The middle map is invertible in dimension $\binom{728}{3}=64\,039\,976$.
The same recurrence argument excludes that many consecutive zero
determinants. This loose bound says nothing about a useful minimum
contrast. The [finite-accuracy limit](QUIET_MEMORY.md) still applies.

**2b · Scope.** The three launch coordinates refer to a supplied
two-level frame. The detector reads the order of its own answers.
The calculation establishes neither a shared travel time nor three
spatial polarizations. Local directions updated by classical readiness
messages remain compatible with all these probabilities.
The [finite field test](QUIET_WAVE.md) uses the third question
on the two $Y$ launches to check a free Maxwell interpretation.

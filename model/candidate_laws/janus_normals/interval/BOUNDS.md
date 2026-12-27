# How much variation do the latch and turn require?

**2a · Additional analysis.** Home 0 reads the latch and the last verdict
in the [Janus Normals variant](PLAN.md) with a supplied private service.
How often must the exposure exceed four if both readings share it? The
final law remains open. Calling the exposure proper time would require
an independent calibration of the rates.

Work in the untruncated model. For split and bundled separately, assume
one common exposure distribution independent of the recorded directions
$u,r,Q$ and latch sensitivity. Use independent trials and a fresh terminal
probe. This matters because a turn about an aligned input is invisible.
If longer exposures occur only on such inputs, an unconditional latch
frequency and the projected phase need not describe the same population.
Given a finite exposure $T\ge0$, let the turn and latch opportunity counts
be independent Poisson draws, each of mean $T$. A latch of sensitivity
$s$ retains each opportunity independently with probability $s$. Thus
for $G(t)=\mathbb E[e^{-tT}]$ the full and thin clear probabilities are
$P=G(1)$ and $p=G(1/4)$. A turn contributes angle $\pi/5$, so the mean
cosine and sine read through the verdict give $C+iS=G(h)$ with
$h=1-\exp(i\pi/5)$. These statements allow any distribution of $T$.
The [implementation](law.py) caps each stage at 512 polls. Each poll
stops its stage with probability $1/20$. With the same draws the cap
can change outcomes with probability at most $2(19/20)^{512}$.

## A lower bound on long exposures

The four population readings imply

$$
\Pr(T>4)\ \ge\ 0.98-1.55p-0.35P+0.8C-0.45S.
$$

For the split and bundled laws $G(t)=1/(1+At+Bt^2)$ with
$(A,B)=(3,1)$ and $(4,0)$ respectively. Their bounds exceed 7.58% and
17.58%. The two clear probabilities alone allow zero in both cases.

**Proof.** Write $h=a-ib$, $x=e^{-t/4}$ and

$$
f(t)=0.98-1.55x-0.35x^4+
e^{-at}(0.8\cos(bt)-0.45\sin(bt)).
$$

For every $t\ge0$ the last term is at most $0.92x^{19/25}$ since
$4a=3-\sqrt5>19/25$. The tangent to this power at $x=1/25$ bounds it
above by $0.92\cdot0.087(6/25+19x)<0.02+1.55x$.
Here $25^{-19}<0.087^{25}$. Thus $f(t)<1$.

On $[0,4]$, $|f''|\le1.55/16+0.35+0.92|h|^2<0.8$. At the 17 points
$t=j/4$, $0\le j\le16$, each value is below $-0.0076$. To check with
rational arithmetic, replace $h$ by $0.19098-0.58779i$ and use
$\sum_{k=0}^{20}z^k/k!$ for each of the three exponentials, taking the
real and imaginary parts of the third. The largest sum for $f$ occurs
at $j=16$ and is below $-0.0077$. Changing $h$ costs under $0.00004$
since the exponential has derivative of modulus at most one on the
left half-plane. Each series error is at most $4^{21}/21!<10^{-7}$.
Linear interpolation costs at most $0.8(1/4)^2/8=0.00625$.
Thus $f(t)<0$ throughout this interval. Taking expectations proves the bound.

## Sharp variation bound from the latch alone

Let $\mathrm{CV}$ denote standard deviation divided by mean. Assume a
positive finite mean and finite variance. Put $X=e^{-T/4}$. Since
$p^4\le P<p<1$, there is a unique $u\in(0,p]$ with

$$
1+u+u^2+u^3=\frac{1-P}{1-p}.
$$

The sharp lower bound is

$$
\mathrm{CV}(T)\ge\mathrm{CV}(1-X)\ge\sqrt{\frac{p-u}{1-p}}.
$$

For the first inequality divide $T$ and $1-X$ by their respective means.
Their difference has mean zero and changes sign at most once, from
negative to positive, since $(1-e^{-t/4})/t$ decreases. Multiplying
the difference by the increasing sum therefore gives nonnegative mean.
For the second inequality expand
$(1-X)(X-u)^2(X+1+2u)\ge0$ and use the defining equation for $u$.
This gives $\mathbb E[X^2]\ge p(1+u)-u$.

Put probability $(p-u)/(1-u)$ at $T=0$ and the rest at $-4\log u$.
This matches both latch readings and attains both inequalities.
The split and bundled floors are about 0.437 and 0.470. The corresponding
positive exposures are about 3.053 and 3.773, both below four.

## Why there is no upper bound on the mean

Even finitely many exact readings of $G$ at arguments with nonnegative
real part leave the mean and coefficient of variation unbounded for
either law if the exposure distribution is free. Collect the real and
imaginary kernels in a bounded vector $v(t)$. Each law has positive
density on $t>0$. The bundled exposure is exponential of mean four and
the split exposure sums two independent exponentials of means
$(3\pm\sqrt5)/2$.

Thus $m=\mathbb E[v(T)]$ lies inside the convex hull of $v(t)$ relative
to its affine span. Any supporting plane through $m$ would have to contain
the whole curve by continuity and positive density. Choose a small box
around $m$ in that span and express its vertices as finite mixtures.
Put probability $\delta$ at any large $L$. For sufficiently small
$\delta$, $(m-\delta v(L))/(1-\delta)$ stays in the box uniformly in $L$.
Use the fixed finite support of the vertex mixtures for the remaining
probability. All readings agree exactly. With $L=\delta^{-2}$ the mean
grows as $1/\delta$ and the coefficient of variation as $1/\sqrt\delta$.

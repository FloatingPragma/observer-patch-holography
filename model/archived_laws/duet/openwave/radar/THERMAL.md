# Two clocks test a fresh gate

**Can one measured readiness replace the entire history of a
triplet?** A fresh gate predicts a relation between the sender's
ready ticks, questions and return ports. The same comparison in
Duet measures how a second trip depends on the first.

[Scalar calculation](thermal.py) · [Native test](REVERSAL.md)
· [Thermal preparation](../DISTANT_CLOCK.md)
· [Full sender clocks](ENDPOINT.md) · [Duet](../../SPEC.md)

## 2a · Preparation and calibration

Start with singles, blank edges, reserve three everywhere and one
extra half at 0. Put upper hands everywhere except at $b$, chosen
from 2, 9, 18 and 13. At $b$ prepare a mixture $\tau$ of the three
lower score levels with weights proportional to
$(1,e^{-1/16},e^{-1/16})$. Omit the early answers. On the first
successful departure from 0 record the receiving neighbour $i$.
Run freely until the first payment back to 0, via $h$. Count all
ready answers at 0, or all its questions, **excluding departure and
including receipt**. No order of disjoint questions enters either
clock.

For a fresh preparation, floor readiness is

$$
 d=e^{(\gamma-3)/16}\quad\text{on the upper pair},\qquad
 \omega=\frac{3}{e^{3/16}+2e^{2/16}}=.86392412949\ldots
 \quad\text{at } b.
$$

Holding the half multiplies either rate by $z=e^{-1/32}$.
The unnormalized ready part at $b$ is a multiple of identity,
even at the higher price. Thus a quiet turn on approval preserves
that part. Adding the wait branch recovers $\tau$ when the answers
are ignored. Before departure, no transfer from 0 can involve
$b$. For each fixed address the ignored answers preserve this
prior, and the successful transfer uses only upper hands. The
same prior therefore applies at release conditional on $i$.
Conditioning on earlier answers at $b$ can change it.

The control uses an independent Bernoulli response with this
calibrated rate on every question at $b$. It matches a single
question on that ensemble at either price. It omits the dependence
of later answers on a previous ready or wait, including the
selection made by a successful payment involving $b$.

## 1 · First and second moments of the control

Rows and columns use ports 1, 4, 6 in order. For each clock $T$
the three matrices have entries
$E[T^k\mathbf{1}_{H=h}\mid i]$ for $k=0,1,2$. Thus the first
matrix $P$ gives probabilities. The others $M,S$ retain the
probability of the indicated receipt. Here is the entry launching
via 1 and receiving via 1. The checker prints all entries.

| $b$ | $P$ | Ready $M$ | Ready $S$ | Questions $M$ | Questions $S$ |
|---|---:|---:|---:|---:|---:|
| 2 | .639880953 | 198.1731 | 305808.18 | 202.9569 | 320767.45 |
| 9 | .633940844 | 200.8343 | 310140.58 | 205.6825 | 325311.72 |
| 18 | .633805842 | 201.5766 | 311153.15 | 206.4428 | 326373.80 |
| 13 | .633535837 | 201.6242 | 311264.79 | 206.4915 | 326490.90 |

On the [recovered contacts](FORCED.md) let $p_b=\omega$ and
$p_j=d$ elsewhere. In lottery weights out of 1200 a directed
transfer has weight $W_{jk}=2zp_jp_k$ on an edge, zero otherwise.
Let $L$ be the weighted Laplacian with row and column 0 removed.
Let $E$ select the three port columns of the 19-dimensional
identity. All return edges have weight $w=2zd^2$, so $R=wE$.

While the half is away the mark weight is $m=165d$ or $165$.
Only the return transfer both moves the half and marks 0's list.
The diagonal $C_{jj}=m-W_{j0}$ counts marks without movement.
Summing the next question gives the port generating matrix

$$
 F_m(t)=E^\top[L+(1-t)C]^{-1}tR .
$$

Every home has a path to 0 with positive rates, giving finite
moments. Solve $LX=R,\ LY=R+CX,\ LZ=2CY$. Evaluation and two
derivatives at one give $P=E^\top X$, $M=E^\top Y$ and
$S=E^\top(Y+Z)$. All are symmetric in the scalar control.
Averaging the launches uniformly and summing over receipts gives
$\overline M=19m/(3w)$ and
$\overline S+\overline M=2m^2\mathbf1^\top L^{-1}\mathbf1/(3w)$,
using $L\mathbf1=R\mathbf1$. The pooled mean is therefore
552.11031 ticks or 565.44936 questions at every placement.

## 2a · A test without fitting a rate

Since $C=mI-RE^\top$, the first moment is
$M=P+m E^\top L^{-2}R-P^2$. Consequently the fresh gate predicts

$$
 M_{\rm ready}-d M_{\rm questions}=(1-d)(P-P^2).
$$

**Duet has a potentially different last term.** Write $P,M$ now
for Duet's own readings. Let $K_{ih}$ be the chance of a second
return via $h$ if, after the first receipt via $r$, the half
immediately departs again via that same $r$. Carry the hand at
$b$ through the receipt. Sum over all first return ports. Then

$$
 M_{\rm ready}-d M_{\rm questions}=(1-d)(P-K).
$$

To see this, score each question at 0 by its ready bit minus $d$,
times the indicator of eventual receipt via $h$. Except for an
offer returning the half, the answer at 0 cannot change that
event's probability. All three neighbours of 0 are upper. Quiet
turns preserve their readiness and any shared face with $b$ is
stable. Its other answers are independent of 0's reply given the
prior record. Such questions contribute zero in expectation.

On a possible transfer $r\to0$, let $u_h$ be the chance of eventual
receipt via $h$ if the transfer fails. The triplet is untouched and
the relevant record then continues with the half at $r$. The two
approval chances are $zd$ and $d$. The expected score on this offer
is therefore

$$
 (1-d)zd^2(\mathbf{1}_{r=h}-u_h).
$$

Sum over the offers before and through receipt. The factor $zd^2$
weights each possible return offer by its success probability.
Exactly one succeeds. Restoring the half immediately to $r$ leaves
the same continuation for $u_h$ as a failed offer. Thus the two
terms sum to $(1-d)(P_{ih}-K_{ih})$.

The immediate second departure defines a comparison, with no
relaunch required for the first-trip clock measurements. In a
replay one can select an accepted departure along the reverse edge
on the very next proposal. Its weight $w/1200$ is independent of
$r$ and of the triplet. Requiring only the next local question
at 0 would permit intervening operations at $b$ and give a
different protocol. The fresh control forgets the approach at
fixed $r$, giving $K=P^2$. A measured discrepancy tests that
memory assumption. Equality alone cannot certify independence or
identify a physical clock rate.

## The same test from one sender list

There is a direct way to read the replay quantity $K$ without
selecting the next proposal. Let $C_r$ count every load question
0–$r$ while the incoming reserve at $r$ reads seven halves, including
waits. This is a local [contact record](../../SPEC.md). Then

$$
 K_{ih}=\frac{w}{26}\sum_r
 \mathbb E[C_r\mathbf1_{H=h}\mid i].
$$

At any history with holder $r$ these questions have weight 26.
They leave the holder and the triplet unchanged. Both upper hands
keep their future readiness even when they turn. The continuation
probability of receipt via $h$ therefore equals the probability after
an immediate return and restoration at $r$. The successful return
instead has weight $w$ at this same history. Summing over all
histories proves the identity. This comparison needs only one
trip and its terminal name.

At $b=2$ the [two independent calculations](REVERSAL.md) give
$K_{11}-(P^2)_{11}$ about $1.35191\times10^{-6}$ and the
two-clock residual about $-3.18919\times10^{-8}$ ticks.
The numerical checker inserts the contact counts into the first
trip independently of the clock subtraction. The sign also follows
from the certified clock residual and the count identity.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.thermal
~~~

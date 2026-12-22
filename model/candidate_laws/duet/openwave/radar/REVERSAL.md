# Balanced payments can have an order

**On the very same local clock, launch through 1 and return
through 4 has a different probability from launch through 4 and
return through 1.** Moving one stationary hand from 2 to 15
reverses this difference. A [stationary current](../CIRCULATION.md)
counts crossings of a single edge. It still vanishes on every edge.

[Preparation and location](LOCATE.md) · [Fresh control](THERMAL.md)
· [Certified bounds](reciprocal.json) · [Forward solver](bounds.py)
· [Backward solver](reciprocal.py) · [Occupation](Occupation.lean)
· [Reversal](Reversal.lean)

## 2a · Two names and two counts

Keep the launch neighbour $i$ and receipt neighbour $j$ on 0's list.
Let $P_{ij}$ denote the probability of $j$ **given** launch through $i$.
Put $Q_{ij}=\mathbb E[H\,\mathbf1_j\mid i]$ for the sender's question
count $H$ and $R_{ij}=\mathbb E[N\,\mathbf1_j\mid i]$ for its ready
ticks $N$. Exclude launch and include receipt. Use the
[single triplet preparation](THERMAL.md#2a--preparation-and-calibration)
and let $d$ be an upper hand's floor readiness. The last column
tests the independent gate prediction
$D=R-dQ-(1-d)(P-P^2)=0$.

| Triplet | $P_{14}-P_{41}$ | $Q_{14}-Q_{41}$ | $D_{11}$ |
|---|---:|---:|---:|
| 2 | −1.6820 × 10⁻¹¹ | +8.8823 × 10⁻⁸ | −3.1892 × 10⁻⁸ |
| 9 | −1.0583 × 10⁻¹² | +1.0990 × 10⁻⁸ | −1.6478 × 10⁻¹⁰ |
| 18 | +2.1520 × 10⁻¹³ | −7.3377 × 10⁻⁹ | −2.5258 × 10⁻¹¹ |
| 13 | +1.0256 × 10⁻¹⁴ | +4.1084 × 10⁻⁹ | −2.1559 × 10⁻¹² |

The forward calculation encloses each entry in a strict interval
of width $10^{-26}$ using 160-bit ball arithmetic in geometric
coordinates. The separate backward calculation uses score coordinates
and double precision. The signs come from the intervals. These are
theorem predictions for the stated preparation. A sample of 512
trips would have probability noise of order hundredths.

The same study distinguishes two other kinds of memory. A fresh
independent gate with the same single-question rate has $D=0$ and
a symmetric return matrix. Keeping the filters but removing the phase
or the quiet turns also gives symmetry. History dependence alone
does not force a directional difference. A classical process with
memory in the ordered transitions remains an alternative.

## 1 · Summing all paths

A single spare identifies the traveller. All loads remain single,
the faces stay blank and no hand changes home. Only the triplet
has a variable readiness at fixed price. Retain a three by three
effect $F_h$ at that hand for each possible holder $h\ne0$. Put
$F_0=0$ in the continuation. In lottery weights out of 1200 write
$A=1200(I-K)$, with $K$ the one-proposal continuation killed at
receipt. Let $\mathcal R_h,\mathcal W_h$ be the triplet ready and
wait pullbacks $X\mapsto M^\dagger X M$ for this holder, and
$\mathcal D_h=\mathcal R_h+\mathcal W_h$. An upper hand at $k$
has readiness $p_k=d z^{[k=h]}$, $z=e^{-1/32}$.
For the triplet home $b$,

$$
\begin{aligned}
(AF)_h={}&165(I-\mathcal D_h) F_h\\
 &+\sum_{k\sim b}13p_k\mathcal R_h
 (2I-\mathcal U_{bk}-\mathcal U_{bk}^{\dagger})F_h\\
 &+\sum_{k\sim h} C_{hk}(F_h-F_k).
\end{aligned}
$$

Here $\mathcal U$ is the quiet turn pullback. The two choices have
equal weight 13. A specified directed transfer has weight 2 before
approval. Consequently $C_{hk}=wI$ with $w=2zd^2$ on ordinary edges
and $C_{hk}=2zd\mathcal R$ on edges at $b$, where $\mathcal R$
is the floor ready map. The latter expression works in both directions
because $\mathcal R_b=z\mathcal R$. The first line includes waits
even when other participants failed. Every holder has a path of
at most five moves home. The finite minimum ready probability is
positive, so each five-proposal block has a uniform positive chance of
receipt conditional on survival. This justifies the inverse and all
moments.

Let $E$ project onto holders 1, 4, 6 and $H_j$ equal $wI_3$ at holder
$j$ and zero elsewhere. Let $S_h=165I+f(\mathcal D_h-I)$ with $f=25$
per face shared by 0 and $b$. Only these faces can ask both homes
at once. The mark operator for a continuing question at 0 is
$M=S-wE$ and for a continuing ready answer it is $M=dS-wE$.
Solve separately for each clock

$$
 AV=H,\qquad AY=H+MV,\qquad AZ=AY+2MY.
$$

These give zeroth, first and second raw moments by evaluating the
launch blocks against the thermal mixture $\tau$. The formula counts
the successful terminal payment exactly once. The forward check
propagates unnormalised mixtures in the opposite direction with the
factor 1200 divided out.

## Why the means agree

Evaluate effects against $\tau$ at every transient holder and sum.
The first line of $A$ disappears by invariance. The second disappears
because the ready part is proportional to identity. Each internal
transfer cancels with its reverse. Only the three terminal losses
remain. Thus if $\nu$ averages the three launch evaluations and
$\mu$ sums all 19 evaluations times $1200/(3w)$, then
$\mu F=\nu F+\mu(KF)$. All three launch weights are equal. Summing
over ignored answers before departure preserves $\tau$ even
conditioned on the launch name.

For a reward $r$ with total value $F=r+KF$, this yields $\nu F=\mu r$.
A particular receipt therefore has probability $1/3$ after averaging
launches. The pooled means are $19(165d)/(3w)$ ticks and $19(165)/(3w)$
questions. Every row and column of $P$ sums to one, so

$$
 P_{14}-P_{41}=P_{46}-P_{64}=P_{61}-P_{16}.
$$

[Occupation.lean](Occupation.lean) checks these implications from
the balance, equal terminal masses and reward equations. The operator
identification above is the application to Duet.

## Reversing every bin by changing one placement

Weight each history by $u^H v^N$. A receipt is already killed and contributes only to the right-hand
side. The continuing question weight is $S-wE$ and the continuing
ready weight is $dS-wE$. Hence the system used for the joint reading is

$$
 A(u,v)=A+(1-u) (S-wE)+u(1-v)(dS-wE),\qquad
 A(u,v)V(u,v)=uvH .
$$

Take real $0<u,v\le1$. Factor the left side as $A_++\mathcal R_+ T$,
using the same floor map at every holder. Put the quiet turns and
triplet incident transfers in the second term. Their remaining weights
are real, each turn is paired with its inverse and the incident
weights are equal in both directions. Thus $T=T^\dagger$. The other
terms commute with $\mathcal R_+$, being diagonal on score matrix units
or symmetric scalar transfers. Reversing the ready phase replaces
$A_+,\mathcal R_+$ by their adjoints and leaves $T$ unchanged.

Left multiplication by $\mathcal R_+^{-1}$ therefore gives a system
whose reversed version is its adjoint. The transformed boundary
blocks are the same real multiple of $\tau$ in both cases since
$\mathcal R_\pm^{-1}I_3\propto\tau$. Evaluating at the launch with
$\tau$ takes the adjoint of this boundary insertion up to the same
constant. [Reversal.lean](Reversal.lean) proves the resulting matrix
identity from the factorization. Real return probabilities transpose.
Equality of generating functions implies equality for **each pair
of clock counts**. Zero phase is its own reverse. Removing the
turns leaves only the diagonal scores relevant, also giving symmetry.

Phase reversal is a changed instrument. There is a second check
**using only Duet**. The contact rotation fixing 0 with
$(1,4,6)\mapsto(6,1,4)$ sends 2 to 15. At that remote home the three
quiet axes exchange 0 and 5 while 1 stays fixed. The
[port vectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) have equal pairwise dot
products $1/\sqrt5$. Reflection exchanging the two vectors fixes
the score axis 1. For $P_n=(I-nn^\top-i[n]_\times)/2$, reflection
together with complex conjugation sends $P_n$ to the corresponding
reflected projector. It reverses each turn sign, already averaged
fairly, and conjugates the readiness phase. All other hands have
scalar response. Thus, after matching names, the matrix at 15 is
the transpose at 2, in every bin. The cyclic permutation preserves
the order of the three ports, so the unmarked difference in the
table changes sign even in the original names.

A second rotation taking 2 to 7 preserves all three local axes and
the ordered readings. The checker also tests 9 to 10 and the
reflection fixing 13. These comparisons use the port settings of
the specified law in addition to the recovered contacts.

## 2b · What remains open

This distinguishes two ordered histories using a single local list.
It supplies no identification of a port cycle with a physical magnetic
axis. OW-05 needs the stationary dipolar response and a precession
reading in a common normalization giving the required moment.
OW-27 needs a calibrated source, proper delay and bearing. OW-29
needs the independently followed transverse field. A paid walk with
memory can still account for the order effect.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.reciprocal
~~~

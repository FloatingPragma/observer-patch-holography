# How much can later answers tell us about the launch?

**Observer 6's ready probability depends on the launch phase of
a sign arriving from 0. After enough turns, a forecaster who
never learned that phase can predict new answers with arbitrarily
small mean error using the intervening records.**
This holds even if the reader chooses a different test after seeing
each record. Earlier answers can keep revealing the launch.

[Executable](triplet_memory.py) · [Numbers](triplet_memory.json) ·
[Free mobile sign](row_04/MOBILE.md) · [Fixed detector limit](CLOCK_LIMIT.md).

## 2a · A phase that a moving sign can reveal

On the 20-home [Duet](../SPEC.md) sphere start with one double
at 0, all other loads single, blank edges and every reserve 19.
Repeat with a vacancy in place of the double. All other hands
start in $e_4$. The two launches are opposite circular rays in
the score-one plane, $(e_1\pm i e_2)/\sqrt2$ in the detector
frame. For the sign convention take the positive launch on the
triplet projector opposite to port 1 and the negative launch
on port 1 itself. Both have identical initial ready probabilities.

Use the ordinary lottery. Require the first question touching
either 0 or 6 to be a successful move from 0 to 6. Sum all
work and phase answers. At 6 read the ready bit on its **next**
question of any kind. Its first answer used the old hand. The
matching rate is the same in both arms,

$$
 (13/250)\exp[(1+\gamma-38)/16]=0.00606400724 .
$$

The fraction is the weight of the moving setting divided by the
weight of touching either home. Earlier unrelated questions leave
both homes unchanged. The exponential gives both ready answers.
Repeat with 4 or 1 in place of 6.

| Receiver | Positive launch | Negative launch | Difference per opening |
| --- | ---: | ---: | ---: |
| 6 | .33479188 | .33381914 | .000005899 |
| 4 | .33479188 | .33381914 | .000005899 |
| 1 | .33495804 | .33495804 | 0 |

The two middle columns are conditional probabilities. The last
column scores every miss as zero. Both signs of the load give the
same table. Each arrives at reserve 18.5. A turn on port 0 or 5
moves different weights of the two rays to the ground score.
The axial turn on port 1 moves neither. Indeed, for the two
nonaxial ports the ground weights are
$(2-\sqrt3)(2/5)(1\mp1/\sqrt5)^2/4$. The factor $2/5$ is the
overlap with the ground and $(1\mp1/\sqrt5)^2/4$ the overlap
with the launch, both squared, of the turning ray. Both
follow from the [port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
The code sums the
[branch operators](../quantum/instrument.py) and checks a direct
native read at each receiving home. These are calculations of
probabilities, with errors below $10^{-12}$ between the two
methods. No frequency estimate is claimed.

## 1 · What remains on the moving hand

Start again with either sign at 0 and use the ordinary lottery
without the first-question selection. Supply any initial ray
in the triplet T, keeping the other hands fixed and independent.
Follow the transfer keys between holders. Include
every wait. Count a ready reply at the incoming holder as a tick
even if its partner waits. Count a **turn** for the bound below
only when a load comparison actually rotates the signed hand
on port 0 or 5, including both holds and moves. After turn $k$,
stop at the next holder tick. The count does not require
synchronized clocks. The [recurrence argument](row_04/MOBILE.md#1--why-a-single-sign-lasts-and-travels)
guarantees these stops almost surely at the stated opening
budget, since a move across a nonaxial edge can recur.

For a complete stopped history $h$ the transported input vector
$u$ becomes $K_h u$, unnormalized. Thus its history probability
is $P_u(h)=\|K_hu\|^2$. Include square roots of proposal and peer
probabilities in $K_h$. In a move the sharply measured single
carries the *other* hand. On the signed hand the link is scalar
within T. The [single sign factorization](CARRIED_CURRENT.md#1--an-upper-bound-for-every-history)
therefore leaves only a product of ready or wait filters and
known port turns on T, up to a scalar. For a fixed history all
other hands have the same conditional preparation for every
initial $u$.

### Loss of distinguishability at one question

Take orthogonal unit launches $u,v$ and write

$$
 A_h=\|K_hu\wedge K_hv\|,\qquad
 w=\|P_L e_0\|^2,\qquad L=\operatorname{span}(K_hu,K_hv).
$$

Here $A_h$ is the area spanned by the two unnormalized vectors,
the square root of their Gram determinant. Ignore zero-weight
histories. The two-dimensional span survives because the
filters on the sign are invertible.

At incoming reserve $Q$ put $p=\exp[(1-Q)/16]$ and
$c=1-\exp(-1/16)$. The ready effect restricted to $L$ has
eigenvalues $p$ and $q=p(1-cw)$, since its ground correction
has rank at most one. Thus the sums of child areas on ready
and wait are respectively $A_h\sqrt{pq}$ and
$A_h\sqrt{(1-p)(1-q)}$ conditional on the offered question.
Turns preserve area and scalar branch probabilities sum to one.
Questions missing the holder also preserve the summed area.

Multiply the ready contribution by $f(w)=(p+q)/(2\sqrt{pq})$.
The new sum cannot exceed $A_h$ by the arithmetic and geometric
mean inequality on the wait term. With $z=cw$ the derivative of
$\log f$ with respect to $z$ is $z/[2(1-z)(2-z)]\ge z/4$.
Thus $\log f(w)\ge c^2w^2/8$ at **every** price.

### Why the score-one plane cannot hide indefinitely

The ready filter changes $w$ to $w\exp(-1/16)/(1-cw)\le w$.
A wait increases or preserves $w$, since it attenuates the ground
less than score one. On a nonaxial turn $U$ the transfer out of
the ground is

$$
 \tau=1-|\langle e_0,Ue_0\rangle|^2
     =(2-\sqrt3)\frac6{25}.
$$

Indeed the [triplet projector](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) has ground
weight $(1-(n_1\cdot n_p)^2)/2=2/5$ for $p=0,5$. The ground is
parallel to $n_1$ in the original triplet frame. The turn gives
that projector phase $\pm\pi/6$.

Let $L'$ be the plane just after readiness and before this turn.
The sum of squared projections of $e_0$ and $U^\dagger e_0$ onto
$L'$ is at least $b=1-\sqrt{1-\tau}$. The perpendicular line can
capture at most $1+|\langle e_0,U^\dagger e_0\rangle|$, the largest
eigenvalue of the two ray projections added together. Thus the
values of $w$ **before** the turning tick and before the next tick
sum to at least $b$, even with intervening waits. Their squares
sum to at least $b^2/2$. Each tick enters at most two such pairs.
It follows on every stopped path that $\sum_{\rm ticks} w^2\ge kb^2/4$.

The sum of $A_h$ multiplied by all the ready factors on its path
is at most one on any stopped partition. First truncate the tree
at a finite proposal count and discard unfinished paths. Then
increase that count. The area estimate gives

$$
 \sum_h A_h\le \exp(-\lambda k),\qquad
 \lambda=c^2 b^2/32=1.22571357\,10^{-7}.
$$

The local calculation checks 36 cases of the instrument, varying
the plane, price, port and setting. At $w=0$ a single readiness
test loses no area. Only axial turns on this plane would preserve
that equality. Removing score discrimination would also set
$\lambda=0$.

## 2a · A forecast without the launch

Let $F_u(h)$ denote the conditional distribution of a new reading,
or any finite sequence of new readings. Choose the test using $h$,
with the **same** choice on the two arms at the same $h$. Total
variation (TV) is the largest difference in probability of an event.
It is at most the trace distance of the conditional rays, since
every such event has an effect between zero and identity. For pure
rays this distance is the sine of their angle, hence

$$
 \sqrt{P_u(h)P_v(h)}\,{\rm TV}(F_u(h),F_v(h))\le A_h .
$$

Replacing the square root by the smaller probability and summing
bounds the extra success probability of any equal-prior binary
decision over the best decision using the prefix alone by
$\exp(-\lambda k)/2$. Indeed only the overlapping probability
mass at each prefix can improve that decision.

There is also a **single forecast** valid for every launch. Take
the uniform triplet $I_3/3$ at opening. Use each observed history
to update it to $K_hK_h^\dagger/\operatorname{tr}(K_hK_h^\dagger)$.
Write $F_*(h)$ for its predictions. Then

$$
 \sum_h P_u(h)\,{\rm TV}(F_u(h),F_*(h))\le\exp(-\lambda k).
$$

To see this, extend $u$ to an orthonormal basis $u,v,w'$.
At each history the uniform forecast mixes their predictions
with weights $P_i(h)/\sum_j P_j(h)$. For $i=v,w'$ the coefficient
of the corresponding area in the weighted TV bound is
$\sqrt{P_u(h)P_i(h)}/\sum_jP_j(h)\le1/2$. Sum the two bounds.
The result for mixed launches follows by mixing the joint records
before conditioning. It suffices to have **56,357,011** nonaxial
turns for an error at most .001 in mean. This is a conservative
upper bound with no practical deadline.

For a fixed preparation the forecast error even goes to zero
almost surely along these stops. For any fixed positive error
threshold, Markov's inequality gives a summable sequence of
exceedance probabilities. This controls the difference between
the forecasts. The actual readings need not converge.

## 2b · Which records must be shared?

* **Next answer of the signed hand.** Its holders need the incoming
  price, ready or wait, any actual port and signed turn, and the
  handoff keys. These determine the normalized product on T.
  The price after the last event fixes the next readiness effect.
  A prospective reader can compute this probability from those
  records alone.
* **Joint future.** The forecast uses the full model, including the
  ledger and other hands. At a complete prefix those other inputs
  are common to both forecasts. If only the holder record is known,
  each compatible history has $K_h=a_h L$ with the **same** $L$ for
  that record. The distribution of hidden histories conditional on
  this record is therefore proportional to $|a_h|^2$, independent
  of the launch. Averaging predictions requires these weights and
  the corresponding peer preparations. Convexity preserves the
  bound. The holder's matrix alone cannot forecast a joint result.
* **Coarser records.** If the product itself is ambiguous, a later
  reply can reveal a missing part of the history. For a coarse prefix
  $s$ one must add the TV distance between the two conditional
  distributions of full prefixes given $s$, averaged with the true
  weights $P_u(s)$. This follows by first averaging both forecasts
  with the true conditional weights and then changing those weights
  to the forecaster's. No vanishing bound on that extra term is
  claimed. Likewise, a rare selected history can have a large
  conditional contrast.

### An archive check

On the [archived T release](row_04/MOBILE.md) with $e_0$ at 0,
compare the informed and uniform predictions for **every** next
holder answer. Every wait contributes. There were 3,071 holder
questions, 1,263 ticks, 89 moves and 124 nonaxial turns. The
mean absolute probability difference was .005484 and the maximum
.016496. The log likelihood of the informed forecast minus that
of the uniform forecast was −.545 nats on this record. The code
checks the likelihood ratio by the independent identity
$3\|K_h e_0\|^2/\operatorname{tr}(K_hK_h^\dagger)$ at the end.
This is one short record, far from resolving the late bound.
The packet order used for replay leaves the product fixed under
reordering of disjoint events, as in the
[flight comparison](FLIGHT_LIKELIHOOD.md).

**OW-03 and OW-05.** The early phase response and the adaptive
limit both concern the same transported sign. The limit extends
the [fixed test result](CLOCK_LIMIT.md) to the additional
information in new answers, and complements the
[between-block bound](PHASE_LIMIT.md). A phase reconstructed
from the past, a beat generated afresh, a collective excitation
or a stationary preparation without these turns can still give
different predictions. There is no independent rest energy,
magnetic dipole calibration or Larmor identification here.

From the repository root run
`python -B -m model.candidate_laws.duet.openwave.triplet_memory`.

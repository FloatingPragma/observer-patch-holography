# Can a faster clock recover the same signs at long distances?

**Yes, if its frequency has no upper bound.** Take the four
320-home Spindle settlements. Keep at least 99.9% of each
proposed distance. At almost every common scale in that range,
one sufficiently fast clock can reproduce the sign probabilities
as closely as desired across all four histories and all three
[radar charts](RADAR.md). This includes the final signs. The
argument gives no practical rate for the first such recurrence.

There is a large gap between ordinary rates and those examples.
On each history the recorded signs challenge continuous free
flight through the proposed appointments even when the frequency
and the distance scale vary **together**. The numerical search
below reaches 79 low turns per home period near full scale.
A [proposed experiment at home 0](#a-different-local-measurement)
could put an upper limit on the frequency.

[Joint search](joint_coast.py) · [Exact chart checks](free_turns.py)
· [Drive](together.py) · [Cross-checks](test_free_turns.py)
· [Lean arithmetic](FreeTurns.lean)

## 2a · What the receivers compare

Use the [Spindle deliveries](manifest.json), SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Homes 0 and 319 can check the same active reports. Each home
also sees its own seal. The probability bound includes even
the hypothetical pooling of every private sign. The observer
has no access to the random seed. Keep the preparations, port
and link actions, transfer decisions, resets and independent
binary draws of the [continuous clock test](COAST.md).
Condition on the settings and trigger mask. Signs have no
feedback into them. Agreement on sign probabilities also
bounds every comparison of the resulting copies.

Use the same [supplied locations and offsets](../unison_loom/cutoff_events.json),
SHA-256 `0402d104b7946412efe5c524b38ffa10752dd480524e93ce236cb80685085588`.
At scale s multiply all spatial coordinates by s and move
each internal optical offset y in a write of length b to
$(1-s)b+sy$. Wait at home for the first fraction $1-s$,
then use the timelike geodesics between appointments. At each
exchange follow the hand to the other itinerary. Assume aligned
write boundaries and one proper period per home write in this
description. Nothing here calibrates that period independently.

For each history the 4,640 required inequalities per active
write hold at $s=1$ even with optical length 0.84, the least
allowed. At $s=0$ internal events coincide with their closing
boundaries and no arrow points backwards. Interpolation gives
strict inequalities at every positive s. The neighbour relays
during final delivery need less than 0.8, available through
the last seal. Each hand stays home during delivery.

Keep also the proposed absence of direct light from opposite
homes across the two early intervals of two writes. With
$b_n=b_0 q^n$ the original distance multiplied
by s must exceed $b_2+\max(b_1,b_3)$. This
holds at $s=0.999$ by integer comparisons on each chart.
The active deliveries alone do not establish physical misses.
The same qualifications on admission and consent as in
[Radar](RADAR.md) apply throughout.

### Testing rate and scale together

Use only signs one write after preparation or reset, selected
before reading the outcome. Keep every such sign through active
write 52 or the earlier stop. This gives 3,869 of the 7,425
signs in the numerical window. Some hands change homes several
times in that write. Their individual gates stay in order.

Let x be the low angular rate, $\rho=(3+\sqrt5)/2$ and $\rho x$
the high rate. The reference gives the ordinary opening turn
of $\pi/6$ in the low component. Compare it with free evolution
throughout each proper duration at the proposed rate pair.
For each value of q start at the infimum scale for the
opposite misses, including the endpoint in the search.
Scan $0\le x\le 8\pi$ up to full scale and $0\le x\le158\pi$
throughout the part with $s\ge0.995$. On the expanding and
steady charts the second search covers the entire first one.

The entries are lower bounds rounded down on the log likelihood
advantage across 215,033 terminal rectangles in total. The first
three columns of results extend to 79 turns. The last covers the
whole contracting range down to about 84% scale.

| Sphere | Signs | Expanding | Steady | Contracting from 99.5% | Contracting through 4 turns |
|---|---:|---:|---:|---:|---:|
| L2-6093 | 895 | 4.619 | 4.655 | 4.629 | 4.635 |
| L2-7093 | 955 | 4.611 | 4.606 | 4.616 | 4.647 |
| L2-8093 | 1,033 | 4.611 | 4.612 | 4.623 | 4.679 |
| L2-9093 | 986 | 4.610 | 4.622 | 4.618 | 4.640 |

Every retained rectangle gives a likelihood ratio above
100 in favour of the ordinary clock. For a fixed true alternative
the expected ratio is at most one. Rejecting a union requires
rejecting the member that generated the observations. These
are exploratory comparisons with a specified choice of signs,
instruments and charts. The threshold gives no error guarantee
across the choice of analyses.

**Bound on a rectangle.** Let R and h be its half widths in
x and s, and X its upper rate. For one exposure let a be its
age and t the total proper duration at the centre. Write
$u_j$ for each duration including the wait on each departure.
The [duration derivatives](COAST.md#geometry-and-the-two-calibration-searches)
give $\sum_j|u_j''|\le0.012a$. Thus
$C=\sum_j|u_j'(\mathrm{centre})|+0.012ah$ bounds the sum
of absolute slopes. The total duration is at most
$\min(a,t+hC)$, since motion cannot beat the comoving duration.

Along any straight path from the centre to a point of the box
in one unit of parameter, subtract the middle of the spectral
range as a common phase. The sums of the norms of the first
and second phase derivatives are at most

$$
v=\frac\rho2[R\min(a,t+hC)+XhC],\qquad
w=\frac\rho2[2RhC+0.012Xah^2].
$$

The product rule through fixed unitary gates gives amplitude
derivative bounds $v,v^2+w$. For the observed probability p
the Taylor remainder is at most $2v^2+w$. Take
$B=p+2v^2+w+10^{-7}$ at the centre. The tangent of log at B
gives a lower bound for the joint log advantage

$$
\sum_i\log(p_{\mathrm{ordinary},i}/B_i)
-R\left|\sum_i p_{i,x}/B_i\right|
-h\left|\sum_i p_{i,s}/B_i\right|.
$$

The code bisects until the lower bound passes or reports an
open box. The numerical allowance is empirical. Checks against
the full paths and finite differences cover both derivatives.
An independent integration with all five components checks
78.5 turns at scale 0.999 on every chart and 3.5 turns at
scale 0.851 on the contracting charts. All 15,476 probabilities
agreed within the allowance. There is no interval proof of
machine roundoff.

## 2b · What happens without a frequency ceiling?

List every free duration $u_j(s)$ in all four settlements
on all three charts. There are 492,240 segments per set of
four histories including home periods through the seals.
The [formula for each duration](COAST.md#geometry-and-the-two-calibration-searches)
is real analytic on a neighbourhood of $[0,1]$. At zero
scale its value $t_j$ is one for departures and quiet
delivery periods, zero otherwise. The initial wait and the
first leg have no gate between them. The corresponding
turns reproduce exactly the opening prescription. Zero scale
here is an evaluation of a function. The proposed opposite
misses require a positive scale.

Put $F(s)=(u_j(s),\rho u_j(s))_j$, in pairs of turns.
For integer vector k and integer z, either $k\cdot F(s)-z$
vanishes identically or it has isolated zeros. Remove the
latter zeros for all k and z, a countable set. At every
remaining s, any integral relation $k\cdot F(s)=z$ also
holds at zero with the **same** z. Consequently

$$
y=(F(0)-F(s))/12,\qquad
k\cdot F(s)\in\mathbb Z\ \Longrightarrow\ k\cdot y=0.
$$

There are arbitrarily large positive integers m with
$mF(s)$ arbitrarily close to y modulo one in every coordinate.
Here is a direct proof. Average

$$
\prod_{i=1}^{D}\cos^{2M}(\pi(v_i-y_i))
$$

over $v=mF(s)$ for successive m. Expand each power by the
binomial theorem. In the limit only integral relations survive
the geometric sums. For each of them the translation by y
contributes phase one. All surviving coefficients are
nonnegative, and the constant term is at least
$(2M+1)^{-D}$ since the central binomial coefficient is
the largest. Outside any fixed coordinate neighbourhood
of radius $\epsilon\in(0,1/2)$ on the torus the product is
at most $\cos^{2M}(\pi\epsilon)$. This contradicts the mean
for sufficiently large M if the neighbourhood is never
visited after a finite prefix. The proof also works when
$k\cdot y$ is any integer for each surviving relation.

Take $x=2\pi(m+1/12)$. Every free turn now differs from
its opening target by less than $\epsilon$ turns modulo one
in both components. The same m works for all appointments,
homes, histories and charts. Each operation changes by at
most $2\pi\epsilon$ in operator norm. Telescoping the product
preserves this bound times the number of segments, regardless
of which gates commute. Squaring amplitudes costs at most
a further factor two. Summing the binary probability errors
bounds the total variation of the independent draws.
The list is finite, so this tends to zero with $\epsilon$.
Thus **any decision from the signs** can have arbitrarily
similar probabilities. This does not give equality of exact
probabilities or evaluate the likelihood of a particular
late sequence.

**An explicit scale for the steady chart.** Take
$s=1-\sqrt[3]{2}/10^9$. Each duration is affine in s with
coefficients in a field generated by finitely many square
roots of rationals, including $\sqrt5$. That field has degree
a power of two. The chosen s has degree three by the rational
root test and lies outside it. A relation with nonzero slope
cannot vanish there. So the argument works at this specific
scale for all four steady histories.

### What if the steady placements are fixed exactly?

Here $q=s=1$. The same signs can still agree in distribution
to **within 0.000588 in total variation**, pooled over all
four settlements. There is a small obstruction to matching
each individual free rotation arbitrarily well.

In millionths of a period each of the 5,120 distinct leg
addresses has duration $c\sqrt d$ for an integer c and a
squarefree d. The [integer check](free_turns.py) finds
5,119 classes. The list excludes 1 and every pair $d,5d$.
The repeated class belongs to two interior legs with zero
opening target. The class 5 occurs just once, on the third
leg at home 158 on L2-6093, with duration
$u=2657\sqrt5/B$, $B=500000$.

For all other classes put $v_d=\sqrt d/10^6$.
The numbers $1,\rho,v_d,\rho v_d$ taken together are
rationally independent. Indeed the squarefree parts of
$d,5d$ across these classes are all different and avoid
1 and 5. Square roots of distinct squarefree integers are
independent. To see this, adjoin the square roots of their
primes successively. If a new prime already had a square
root, each earlier sign flip would send it to itself or
its negative. In the basis of products of earlier roots
each joint sign pattern occurs once, so it would be a
rational multiple of one such product, contrary to prime
factorization. The new extension therefore doubles the
basis and admits both signs. This proves the claim by
induction.

Take $m=245954+Bk$ with k a positive integer. Require
$m\rho$ to approach 120060 modulo B. For each other class
require the two quantities $m(v_d,\rho v_d)$ to approach
$(1,\rho)(t_j/c-v_d)/12$ modulo one. The repeated class
has $t_j=0$ on both legs. These targets are compatible by
the averaging argument above applied to the increments
$(\rho,Bv_d,B\rho v_d)_d$, with the first coordinate
listed once. There is no nonzero integral resonance.
This also matches the quiet periods.

On the remaining leg use $\sqrt5=2\rho-3$ and
$\rho\sqrt5=3\rho-2$. The [two congruences](FreeTurns.lean)
give limiting errors in turns

$$
(2657\sqrt5/12-494)/B,\qquad
(2657(5+3\sqrt5)/24-1296)/B.
$$

Both lie strictly between zero and $2.21\cdot10^{-6}$ by
squaring rational bounds on $\sqrt5$. Include the zero
component and centre the phase range. The angular cost
per occurrence is at most $\pi$ times its width in turns.
If $c_i$ counts occurrences between reset and sign i, the
[product bound](COAST.md#2a-and-2b--what-the-entire-finite-record-permits)
gives limiting total variation at most
$\pi\cdot2.21\cdot10^{-6}\sqrt{\sum_i c_i^2}$. Forward
transport and an independent backwards trace give
$\sum_i c_i^2=7147$. The bound is strictly below 0.000588,
so finite windings attain this tolerance.

Conversely, if every free phase were within e turns of
its target, $Bu=2657(2\rho-3)$ ties this interior leg to
the two quiet phases. Its target is zero. The quiet targets
are $1/12,\rho/12$. Therefore the distance of $2657\sqrt5/12$
to an integer would be at most $(B+5\cdot2657)e$. That
distance exceeds 0.1027, so $e>2\cdot10^{-7}$. This lower
bound concerns individual rotations. Cancellations in the
measured signs may reduce their discrepancy further.

## A different local measurement

**Proposed apparatus.** At home 0 on a replica of L2-6093
prepare the triplet axis $n_1$ of the [Spindle hand](law.py).
Measure whether it leaves this ray. Use a quiet interval
of T home periods with a constant port 0 drive of integrated
strength $\pi$. Require the local clock and drive to act
together, with the finite operation
$\exp(-iTxG+i\pi H_0)$. A second reader at 319 should
receive the setting, all outcomes and any failed preparations.
None of these trials has been made. This changes the preparation,
projector and coupling to the clock. It assumes a controlled
interval with no other kicks. The same x must apply at home
and in the proposed free flights for a rate limit to transfer.

The [available port](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) has triplet projector
$P_0$ with $n_1^\dagger P_0 n_1=2/5$. Starting along $n_1$,
only this ray and the orthogonal part of $P_0 n_1$ participate.
In this basis the generator divided by $\pi$ has diagonal
$-2/5,z-3/5$ and off-diagonal magnitude $\sqrt6/5$, where
$z=Tx/\pi$. Subtract the mean diagonal and square to get
$D/4$ times the identity. Thus the probability to leave is

$$
D=(z-1/5)^2+24/25,\qquad
p_T=\frac{24}{25D}\sin^2(\pi\sqrt D/2).
$$

At the ordinary rate $D=173/180$ for $T=1$ and $21/5$ for
$T=12$. The first square root lies between 0.98 and 1, the
second between 2 and 2.05. The sine bound gives $p_1>0.997$
and $p_{12}<0.002$. For **every** $x\ge2\pi$,
$D\ge21/5$ already at $T=1$ and $p_1\le8/35$.

Preselect four short trials and two long ones. Require four
departures and two retentions, respectively. Count any missing
reading as failure. Allow one percentage point total probability
error in either direction at each trial conditional on every
prior result, including preparation or reporting failures.

* At the ordinary rate the probability to pass exceeds
  $0.987^4\,0.988^2>0.926$.
* At any rate of at least one full low turn per period it is
  below $(8/35+0.01)^4<0.004$ under the simultaneous drive.
* A single separate kick before or after the turn gives
  $4(2/5)(3/5)=0.96$ for either duration. The long trials
  then bound the chance to pass by $0.05^2=0.0025$.

**A finite sequence of alternating kicks can restore the
ambiguity.** With N equal substeps, shifting x by $2\pi N$
leaves each triplet step unchanged for both integer T. Even
very good agreement at the ordinary rate cannot validate a
uniform high-frequency bound for such a replacement. The
[calculation](together.py) checks the single exponential
against the two-level answer and the [tests](test_free_turns.py)
exercise the split controls. A successful result would test a
class of clocks under this extra instrument. Proper time on
other routes, the identity of a moving charge and its rest
energy still need independent evidence.

## Replay

From the repository root with the [model dependencies](../../../requirements.txt)
run the commands below. The joint search takes several minutes.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.free_turns"
python -B -m "$p.joint_coast"
python -B -m "$p.together"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_free_turns.py
~~~

# What two clocks and a reunion tell us about work

**2a · Observer measurements.** Send two halves out and ask where
they meet. In the population limit the launch pairs, reunion counts
and residence times at 13 and 0 determine the entire work profile
of a [separately prepared displacement](DIPOLE.md). This prediction
uses the specified clock scale. Its experimental check uses all clocks
for precision. Physical range and electric strength remain open.

## What the observers read

Use the same 240 [upper-hand histories](../geometry/CLOCK.md).
The 5–19 preparation and booked payments leave two halves on a
specified contact. Release to unrestricted proposals until they first
pool at one home. All twenty observers receive the record.

* $A$ has one row per opening contact with a one at each starting home.
* $B$ gives the distribution of the final receiving home on each row.
* $M$ gives the mean ticks each observer counts while holding a half.
  Count from arrival through departure, excluding the arrival mark.
  At reunion count both holders. Include a local ready mark even when
  the partner waits. Each observer sums separate visits on its own clock.

Across the trials the [reader](split_exit.py) recovers 4,656 transfers
and 133,362 holder ticks in reversed storage order. To predict the
displacement from 0 to 13 solve for the zero-mean vector $U$ using

$$(A-2B)U=\kappa(M_{13}-M_0),$$

where the subscripts denote columns. Use the [single-half calibration](HOLDER_RATE.md).
No intermediate destinations, probe payments or fitted distances enter
this inversion. It requires the distribution of all reunion labels,
even though only two clocks are needed. Eight repetitions per contact
do not give those probabilities exactly.

## Why the inversion is unique

In the free interval write $L$ for the 20-home contact Laplacian.
An oriented transfer to an empty neighbour has probability $j=pq/600$
per proposal. If the other half is there the probability becomes
$zj$, where $z=q/p=\exp(-1/32)$. For a test value $f(i)+f(k)$
assigned to the two holders, either reunion direction changes the sum
by the negative of the other direction's change. The two contributions
cancel at **any** common closing rate. Thus the mean change is
$-j[(Lf)_i+(Lf)_k]$. Each holder expects $11q/80$ ready ticks per
proposal. Connectivity gives a positive chance of closing within a
bounded block from any start. Finitely many starts give finite mean
duration. Summing until reunion gives the identity

$$A-2B=\kappa M L.$$

To see its rank, form the symmetric Laplacian on the 190 distinct
unordered pairs using only moves that keep them separate. This graph
is connected. On a spanning tree, fix a leaf to its target occupancy
by bringing the nearest particle or vacancy along the tree, then
remove the leaf and repeat. Eliminate all nonadjacent pairs. The
resulting Schur complement $S$ on the 30 contact starts has only
constants in its kernel, since its energy is the minimum over
extensions to the connected graph.

For a final reward $f$ the two possible closures on a contact give
the right side $zAf$ in the harmonic extension equations. Hence

$$B=z(S+2zI)^{-1}A,\qquad A-2B=(S+2zI)^{-1}SA.$$

If $Af$ is constant, values of $f$ alternate across contacts. An odd
pentagon and connectivity force a constant. Thus the rank is 19.
The smallest positive singular value is about .5512. The numerical
check also changes $z$ to .5 while holding the other rates fixed.
An exit probability changes by .0662, yet the recovered potential
agrees within $10^{-11}$. Reversing the two clock columns reverses
its sign.

## Independent work comparison for OW-20

Since $LU=e_{13}-e_0$ gives the unique solution, the resulting shell
values from 13 through 0 are
$7/12,1/4,1/12,-1/12,-1/4,-7/12$. All six agree with the separately
calculated [mean probe work](DIPOLE.md) on six shortest source
routes. A source simply placed at 13 gives zero away from it.
A single route can leave circulation. This equality connects two
preparations of one rule. It does not make the work a universal
static field of a final charge.

For a finite comparison pool the equivalent directions of all
twenty residence clocks. Use [bearings](../geometry/ball.py) fixed
by earlier contacts. For their Gram matrix $C$, the three odd
projectors $P$ are $3C/20$ and the projectors onto the two positive
eigenspaces of the entrywise cubic kernel $(5C^3-3C)/2$.
On each, $L$ acts by a scalar, as can be checked by multiplication.
Its reciprocal is estimated by the ratio of matrix inner products
$\kappa\langle AP,M\rangle/\langle AP,A-2B\rangle$.
Apply the three gains to the projections of $e_{13}-e_0$.
The ratio estimates can be biased in small samples. We delete one
trial at a time within each of the 60 archive and opening groups,
retaining equal group weights, for approximate standard errors.

| Reading | Population | Archive ± SE |
| --- | ---: | ---: |
| Three gains, first | 1.3090 | 1.4781 ± .1563 |
| Second | .3333 | .3964 ± .0753 |
| Third | .1910 | .0677 ± .0947 |
| Positive pole | .5833 | .6223 ± .0659 |
| First ring | .2500 | .3154 ± .0395 |
| Second ring | .0833 | .0753 ± .0234 |
| Second / first | .3333 | .2388 ± .0669 |

A common change to the clock scale rescales all three gains together.
It leaves the ring ratio unchanged. Swapping residence tapes with
their antipodes negates every odd gain by construction. The samples
leave substantial uncertainty in the ratio. They cannot select a
physical ruler or resolve an inverse-distance force.

## 2b · Does isotropic diffusion explain the bearings?

Let $n$ be the 20 by 3 matrix of unit bearings. Compare the reunion
direction with the unit bisector of the two starting bearings.
The mean projection is **.45533 ± .03655** in the archive.
The population prediction is **.47614**. In fact
$SAn=\sigma An$ with $\sigma=(15831-1977\sqrt5)/6119$
by [exact elimination](schur.py) on the regular dodecahedron
([receipt](schur.json)). With
$R=\sqrt{(1+\sqrt5/3)/2}$, the projected mean is
$2zR/(\sigma+2z)<.484$ for every $0<z\le1$.

Assume instead that the two bearings define a single midpoint at
areal radius $R$, that the reunion is a first exit at radius 1, and
that the motion is drift-free diffusion on one monotone branch of

$$ds^2=dr^2/(1-Kr^2)+r^2d\Omega^2,\qquad K\le1.$$

Allow any positive scalar change of clock permitting almost sure exit.
For an unbiased report the regular dipole harmonic predicts

$$F_K(R)=R^{-2}
\frac{\int_0^R u^2(1-Ku^2)^{-1/2}\,du}
     {\int_0^1 u^2(1-Ku^2)^{-1/2}\,du}.$$

Substitution gives $(r^2 W F'_K)'=2F_K/W$ for $W=\sqrt{1-Kr^2}$.
The integrand ratio for higher to lower curvature increases with $u$,
so the normalized mass below $R$ decreases. The flat, earlier raw
curvature and hemisphere predictions are .93417, .87943 and .63656.
The last is the minimum. For independent projections in $[-1,1]$
the one-sided Hoeffding bound at the archived mean is .01942 for
this unbiased comparison. This is a retrospective diagnostic.

**Nearest-home binning.** Reporting the nearest of the twenty bearings
also leaves a lower bound above .57658. In the frame of bisector,
normalized difference and their cross product the absolute coordinates
are $(R,s,0),(0,R,s),(s,0,R),(c,c,c)$, with
$s=\sqrt{1-R^2}$ and $c=1/\sqrt3$. At a fixed longitude the axial
coordinate of the nearest home increases weakly with true projection
$t$ since selection maximizes a linear score in $t/\sqrt{1-t^2}$.

The [integer check](nearest.py) brackets all scores in 256 longitude
intervals per quadrant at the lower ends of 96 positive axial bins.
It keeps the lowest possible winning projection and rounds the
longitude weights down. For the mean report $D(t)$ over longitude,
[these bounds](nearest.json) give
$\int_v^1 D(t)\,dt\ge .905787\int_v^1t\,dt$ for every cap.
Between grid boundaries the integral difference for the bounding
step functions is affine. Oddness covers negative cutoffs.
The round exit density per unit area increases weakly in $t$.
Reflect two small patches across their central bisector plane. Before
the first encounter with that plane only the patch on the launch side
can be reached. After the encounter their chances are equal by
reflection. Thus the density is a positive mixture of cap indicators
and the cap inequality applies. This argument concerns population
means. The unbiased sampling bound above does not apply to this detector.

**What survives the test?** A spherical cap extending beyond the equator
fits the first moment at $K\simeq .96728$ with the same launch on the
inner branch and the rim on the other. In angular distance use
$\pi-\arcsin\sqrt K$ at exit. That curvature was fitted. An independent
radius, a response to the separation direction or drift also changes
the comparison. No gravitational lapse or light bending follows.

A further check compares the squared projection along the opening
difference with that along its transverse normal. A rotationally
symmetric exit with unbiased second moments gives zero. Duet predicts
.03835 and the archive gives .06630 ± .02674. Discrete binning can
also break that symmetry. Across all 190 possible separate placements,
75 pairs of predicted mean vectors agree to $10^{-10}$ and 90 pairs
of second moments agree. Taken together the minimum joint Euclidean
and Frobenius separation is .00570. These are numerical distinctions
between distributions. Only adjacent starts were sampled.

Run `python -m model.candidate_laws.duet.openwave.split_exit`
from the repository root to verify the [results](split_exit.json).
The additional arithmetic checks run as `python nearest.py` and
`python schur.py` in this directory. The latter requires SymPy.

**Independent archive check.** The [second reader](caps.py) selects
the home with final price 8 by its own local versions. The seven
projection bins have [counts](caps.json) 11, 13, 9, 37, 21, 46 and
103 in increasing order. For independent readings $X_i$ with means
at least $\mu$ the nonnegative statistic
$\int_0^1\prod_i[1+\lambda(\mu-X_i)]\,d\lambda$ has expectation
at most one. Integer bounds give at least 334 for $\mu=.57658$
and 5,988,238 for $\mu=.63656$. The reciprocal bounds the upper
tail of this statistic by Markov's inequality. The choice of statistic
was retrospective. This describes a discrepancy under the specified
detectors. It gives no correction for exploring other interpretations.
Run `python -m model.candidate_laws.duet.openwave.caps`.

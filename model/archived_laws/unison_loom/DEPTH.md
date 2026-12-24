# Do Loom's surface comparisons determine depth or gravity?

The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
has separate hypotheses for two depth channels, static clocks and
gravitational response. Here is a way to pass an exact test of the
two channels while missing an essential hypothesis. It concerns
the [Loom field reader](SURFACE.md) alone.

[Record test](channels.py) · [Numbers and first coordinates](channels.json)
· [Checks](test_channels.py) · [Hand comparison](HAND_CLOCK.md)
· [Entropy calculation](RIM.md)

For a time-dependent continuation and its flat control, see the
[observer’s sky](SKY.md) and [modular clock](MODULAR_CLOCK.md).

## 2a · Which two readings?

At the first active write use the first two angular bands of the
central coordinate \(X_0=P^Tz_0\) defined in [the field test](SURFACE.md).
Here P denotes the matrix of eight orthonormal seam vectors. Count
one opening per settlement. Each contrast is standard normal and
admission precedes the draws. Hence the eight coefficients are
independent standard normals in the ideal law. At a unit direction
n on the same chart, let
\[
 \phi(n)=\sum_{j=1}^8 X_{0j}Y_j(n)/\sqrt8,\quad
 D(\mu)=E[\phi(n)\phi(n')]=[3\mu+5(3\mu^2-1)/2]/8,\quad \mu=n\cdot n'.
\]
The addition formula gives local variance one. Read
\[
 A=\sqrt2(\phi^2-1),\quad B=\frac{4\pi}{\sqrt3}(\phi^4-6\phi^2+3).
\]
For jointly Gaussian pairs the Hermite generating function gives
\(E[H_j(\phi)H_k(\phi')]=\delta_{jk}j!D^j\). Thus
\[
 E[AA']=4D^2,\qquad E[BB']=128\pi^2D^4=8\pi^2 E[AA']^2,
 \qquad E[AB']=0.
\]
These identities hold for *every* unit-variance Gaussian kernel.
The same calculation on the present records' law gives zero for
both autocorrelations at the separated angle with
\(\mu=(\sqrt{84}-3)/15\). The quiet inverse-distance kernel in
**lem:two-readings** gives nonzero correlations there if extended
to a sphere by chord distance. A finite angular cutoff changes even
the desired kernel, so compare like bands before drawing a conclusion.

## A test on the same two bands

Take inverse chord as a specified round equal-time comparison. This
extra chart assumption extends the paper's local flat formula. By
expanding \(1/\sqrt{1-2t\mu+t^2}\) in Legendre polynomials and taking
the limit from \(t<1\), its coefficient variance is proportional to
\(1/(2\ell+1)\). Its quadrupole to dipole variance ratio is 3/5
even after restricting to these bands. Loom's opening gives one.
A different mode weighting can impose 3/5. The same weighting would
have to predict the electric, loop and clock comparisons too.

Across the eight openings the two sums of squares are 20.72 and
43.56. The per-mode variance ratio is 1.261. For independent
Gaussian modes of fixed variances across these layouts the ratio
divided by its population value has the F distribution with 40 and
24 degrees of freedom. The central 95% interval [0.588, 2.531]
includes **both** 0.6 and 1. Dropping the common amplitude separately
at each opening gives only 1.86 nats for one over 0.6. This finite
sample does not settle the choice.

**Control.** Project every fresh contrast in the same way, starting
each comparison before looking at the new draw. On 420 active writes
the per-mode ratio is 1.019. The sum of log likelihood ratios for
the directions alone favours equal variance by 42.91 nats over
fresh, independent inverse-chord draws. If a and b are the two
sums of squares in one write and \(r=3/5\), the contribution is
\(2.5\ln r+4\ln[(a+b/r)/(a+b)]\), from the scaled F densities.
These later contrasts measure new comparator noise. They do not
give 420 independent initializations of the evolving field.

The two separated-point formulas, the timelike spectral densities
\(1/q,q\) and the long-history limit of **prop:history-filter**
are stronger requirements than the moment identity. A fixed set
of eight free modes has only discrete frequencies. A finite
polynomial of that free field still has a discrete spectrum.
The sourced histories contain other frequencies but establish no
quiet spectral limit. This calculation leaves open other record
readers, refinement, and a depth prediction tested by a separate
measurement.

## 2b · Clocks, areas and gravity

On the [eight deliveries](manifest.json), receivers 0 and 79 or
319 can reproduce the active order and the comparisons above.
The [three-dimensional Fisher chart](RULER.md) describes distinguishable
preparations of the detector. The [counter](TICK.md) reproduces
a static-patch relative rate in a repeated fixed preparation.
Its readings do not show that such preparations correspond to
the same spatial locations in the surface reconstruction. The
[withheld hand signs](HAND_CLOCK.md) favour the original fixed
turn by 198.06 nats over scaling by height on all L2 hands. For
176 stationary hands the difference is −1.06 nats, too small
to distinguish those rates. Neither observer has inferred expansion
from a matched series of independent ranges.

The [stationarity proof](Rim.lean) does give an exact first
variation against statistical area. For **thm:regional-einstein-bound**
one would need the same regions at fixed proper volume, with
entropy derivative \(s_u\), area derivative \(a_u\) and ten
independent observer directions through one event. The record
comparisons must bound
\[
 |s_u-2\pi C_\ell T_{ab}u^a u^b|,\qquad
 |a_u+C_\ell(G_{ab}u^a u^b-\Lambda)|,\qquad
 |s_u+\eta a_u|.
\]
Only an analogue of the third expression has been proved here.
Changing the bit-routing gain changes the inferred coefficient
without changing a single raw Loom measurement. No unique coupling
follows from these records by that argument. Two agreeing receivers
also do not supply the ten calibrated frames. The [finite tensor
bound](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
can be used when those comparisons refer to the same source and
events. There is no inference of physical gravity or a de Sitter
hologram from this test.

# Does the observer's ruler give the area required by the entropy count?

**The one-sided opening gives a native conditional perturbation.
The statistical ruler tested here fails the fixed-volume sign test.**
This is a test of a specified identification of two record
comparisons on Unison Spindle. It leaves other measurements of
area open. The final law has not been found.

[Design](PLAN.md) · [Precision](POWER_PLAN.md) · [Records](records.json) ·
[Responses](geometry.json) · [Enclosures](enclosures.json) ·
[Repeat](REPLAY.md)

## 1 · What changes at a fixed stop?

Use the [previous selection](../conditional_entropy/README.md)
on all 176 L2 histories. A central encounter splits an odd total
into consecutive loads. One or both endpoints have a final
appointment with a neighbour, called the tip, also at its last
appointment. On one central outcome every child pair enters
equal. On the other each pair enters with consecutive loads.
The transaction record then distinguishes which child received
the larger load. Both branches preserve the histogram and the
stop on that write. Select the first eligible group using
disjoint appointments, preceding loads and the other tips,
without using the selected answers. Never select write one.

Use the [one-sided observation](../../unison_loom/RIM.md).
Let $r$ be the bit at the lower address that makes the children
quiet. Keep the lower address opening $l$ minus the preceding
closing $c$ as a single number. Withhold the other opening, the
closing separately and the transactions that disclose the branch.
Given earlier transfers, earlier contrast settings and eligibility,
the two openings share a mean. Their fresh errors have variance
six each. The previous closing has that same mean and an independent
error of variance three. Thus the contrast $l-h$ has variance
12 and covariance 6 with $l-c$, whose variance is 9. Its conditional
mean is $2(l-c)/3$ and its conditional variance is 8. Therefore

$$
 z=(2r-1)(l-c)/\sqrt{18},\qquad
 p=\Pr(\text{quiet}\mid z)=\Phi(z).
$$

The central comparison is unbiased before this reading. Varying
the disclosed value gives a two-sided family with full support
around $z=0$. This is conditioning on a measurement under the
same law. No agent dialled a probability or prepared a second
universe at the same volume. The inference would change if a
receiver conditioned on the complete packet.

| Held-out central result | Groups | Quiet | Sum of forecasts | Log gain over fair | Reverse orientation | Use average opening |
|---|---:|---:|---:|---:|---:|---:|
| Before the last active write | 13,621 | 6,827 | 6,812.89 | 1,603.64 | −5,865.60 | −2,153.64 |
| On the last active write | 111 | 61 | 54.80 | 13.30 | −43.04 | −22.04 |

The last two columns use the same fair reference. The average
control uses $((l+h)/2-c)/\sqrt{12}$ with the same orientation.
It is independent of the contrast. These are conditional forecast
scores in an archive, including panels reused from earlier work.

With $k$ children there is one quiet transaction of probability
$p$ and $2^k$ exposed ones of probability $(1-p)/2^k$. At fair
reference the [finite count](../conditional_entropy/INCIDENCE.md)
is exact. With $H_2$ the binary entropy in nats, the transaction
entropy $S$ and mean log number of hidden child sign words $K$ obey

$$
 S=H_2(p)+(1-p)k\log 2,\quad K=pk\log 2,\quad
 S'(1/2)=-k\log 2=-K'(1/2).
$$

See [stock_slope](../conditional_entropy/Stock.lean). At the final
cut the other transactions can stay fixed through the stop. They
contribute no additional slope. Earlier groups have future
consequences and only the local formula is used there. This
register forgets the analogue readings, hand answers and hidden
signs. Revealing the full sign word changes the entropy.
Of the 111 final groups, 109 have one child and two have two.

## 2a · A second consequence of the same branch

Use the first child. Require equal entering loads at both earlier
appointments of its tip on this write. There are 103 qualifying
groups. Let $a=0,1$ say whether the tip enters with the smaller
or larger member of the pair. Let $\sigma_j$ be the sign of
the opening difference from the tip's side and $x_j$ its magnitude
divided by $\sqrt{12}$. Before the child transaction all eight
orientations have equal probability at fixed magnitudes. The
tip's load changes exactly on the exposed branch with
$\mathbf{1}_{\sigma_3>0}\ne a$. This predicts **all 28 resets**
and 75 non-resets. A reset also writes a shared active sign.

At the tip's own seal ask for the sign of its hand. From the
last preceding reset propagate using earlier local settings
and the free turn up to these three appointments. Use the
[three gates](DIRECTIONS.md#a-shared-prediction) with signed
inputs $\sigma_j x_j$ and the owner's parity detector after
its recorded delivery lag. On a reset use the specified reset
hand followed by the same delivery turns. The lag depends on
the route of the final reports and is unchanged by the
selected branch. See the [delivery rule](../../../archived_laws/unison/versions.py)
and [all-owner seal check](../../unison_loom/seal_clock.py).

**Seal answers are private.** Each of the 103 owners can score
its answer. Across owners, the [conditional forecast](records.py)
gains 38.60 nats over always resetting, 14.60 over always
carrying locally and 67.30 over stopping the free turn in
delivery. All sign forecasts have the same symmetric
$10^{-8}$ contamination. The pooled comparison threshold is
$\log(500/0.01)=10.82$. The 103 signs do **not** individually
resolve the three magnitudes in aggregate. The gains for omitting
one magnitude at a time are 1.49, 1.13 and 0.41. Erasing all three
gives 3.60. These are insufficient for that claim.

| Other L2 measurement | Signs | Omit 1 | Omit 2 | Omit 3 | Omit all |
|---|---:|---:|---:|---:|---:|
| Private seals, nonadjacent equal pairs | 21,599 | 457.21 | 464.21 | 437.40 | 1,062.15 |
| Shared later sign, equal pairs | 36,313 | 825.54 | 804.83 | 848.44 | 1,905.84 |
| Shared later sign, earlier tips | 1,469 | 27.60 | 16.65 | 16.59 | 50.99 |

For private calibration keep eligible homes in increasing address
order, blocking neighbours. For the [shared tests](active.json)
use [disjoint responses](DIRECTIONS.md) through write 24. Of the
1,469 tips, 568 reset and 1,455 answers are at a different home.
The active threshold is $\log(3200/0.01)=12.68$. No single L2
sphere resolves all three magnitudes at its designated threshold
in any of the three panels. The eight matched Loom histories give
only four qualified final tips. The panels overlap and supply
different information. No pooling transfers sensitivity to the
103 individual seal measurements.

## 2b · Define the statistical ruler

Fix the earlier preparation, owner, detector and lag. Keep the
sign orientation and reset flag as known questions. Ask only
for the seal sign. The raw magnitudes are the parameters of this
experiment, excluded from its answer. Let $P_i(x)$ be the
unsmoothed carry probability at orientation $i$ and put
$\psi_i=2\arcsin\sqrt{P_i}$. Let $J_i,H_i$ denote its gradient
and Hessian for $\psi_i$. For fixed $p$ the Fisher information
per offer in the three magnitudes is

$$
 g=J^\top WJ,\qquad
 W_{ii}=\begin{cases}p/8&\mathbf{1}_{\sigma_3>0}\ne a,\\
 1/8&\text{otherwise}.\end{cases}
$$

The reset forecast has zero derivative in these inputs.
The [calculation](geometry.py) averages over the actual random
questions under the law. It fixes the common scale to one.
It assumes this family is a candidate ruler and asks which
area response would follow. No optical distance has been
identified with that scale.

The [paper's ruler](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1749)
instead optimizes over a specified family of questions. Allowing
only the eight orientations as freely chosen binary questions
would give the maximum of eight squared linear forms in each
tangent direction. That maximum cannot equal a positive definite
quadratic form in three dimensions. In coordinates making that
form the identity, each linear form would have norm at most
one and attain magnitude one on at most two unit vectors.
Finitely many such pairs cannot cover a sphere. Even approximate
matching of lengths to relative error $\epsilon$ needs
$\epsilon\ge 1/15$. For a uniform unit direction the fraction
where a given absolute projection of a unit vector exceeds
$7/8$ is $1/8$. By taking a threshold just above $7/8$ and
passing to a limit, some direction has all eight projections
at most $7/8$. Therefore $1-\epsilon\le(7/8)(1+\epsilon)$.
This restriction concerns that finite menu. Other questions,
joint readings and prescribed mixtures have different information.

## Hold the volume fixed

At fair reference all 103 metrics and all 103 derivatives
$g'=J^\top W'J$ are positive definite by the [interval
calculation](enclosures.json). The local density at fixed chart
coordinates increases with $p$. A comparison at fixed coordinates
would also be changing the volume.

For an intrinsic geodesic ball with proper radius $\rho$ in a
smooth three-dimensional metric, the radial Jacobi matrix is
$\rho I-\rho^3 R_n/6+O(\rho^4)$ on a normal plane, by its
differential equation. The trace of $R_n$ is $\mathrm{Ric}(n,n)$,
whose directional mean is $R/3$. Integrating the determinant
and then integrating radially gives

$$
 A=4\pi\rho^2(1-R\rho^2/18+\cdots),\qquad
 V=(4\pi/3)\rho^3(1-R\rho^2/30+\cdots).
$$

At $V=4\pi\ell^3/3$ this means $\rho=\ell(1+R\ell^2/90+\cdots)$.
Hence the first curvature correction to area is
$-4\pi\ell^4 R/30$. At fixed centre $x$ and volume the leading
area slope has sign opposite to $\partial_pR$.

**How the derivative was checked.** For $h=g^{-1}$ and
$N=W-WJhJ^\top W$ the Gauss equation for $\sqrt W\psi$ gives

$$
 R=\sum_{ij}N_{ij}
 [\mathrm{tr}(hH_i)\mathrm{tr}(hH_j)-\mathrm{tr}(hH_i hH_j)] .
$$

Differentiate with $h'=-hg'h$ and
$N'=Q^\top W'Q$ for $Q=I-JhJ^\top W$.
A [second calculation](enclose.py) rebuilds the tip path from
the packet with 640-bit interval arithmetic and analytic port
projectors. It differentiates the gate product by positions
and uses the first-kind Christoffel products. For $D=\det g$,
$D^3R$ is a polynomial of degree at most eight. Two adjugates
contribute at most four powers and the normal contraction
multiplied by $D$ contributes at most four. Nine equally spaced
values therefore suffice for exact polynomial differentiation.
The intervals cover evaluation at the delivered numbers treated
as exact under the ideal calibration. They do not cover instrument
miscalibration or a different platform's settlement.

| Two-child example | Owner | Last active write | Delivery lag | Actual $p$ | Outcome | $\partial_pR$ at fair reference |
|---|---:|---:|---:|---:|---|---:|
| L2-108093 | 276 | 34 | 24 | 0.564 | Exposed, reset | +1,018.58 |
| L2-471093 | 237 | 26 | 22 | 0.720 | Quiet, carried | −33.88 |

**Consequence.** The [stationarity condition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
requires $S'+\eta A'=0$. With $S'<0$ and positive price
$\eta$, the leading area slope must be positive. Only 42 cases
give the required sign. The other 61 exclude this universal
identification in the small-ball limit. Even reversing the price
for all cases fails by the [opposite sign argument](Survey.lean).
The calculation uses the conditional family at $p=1/2$. A finite
difference between repeats was never measured. No claim
equates the entropy of a discrete group with the amount of
matter in an arbitrarily small physical ball. A calibrated
region, a finite-radius remainder bound and a source that also
predicts range or motion remain open before the
[gravity implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
can be applied.

## Could a varying clock calibration rescue the sign?

**Even a common differentiable change of the length unit fails.**
Two owners give a direct check. Both enter immediately after
a reset on the preceding write. Both have one child, stake one,
ports 0, 1, 5 in that order, an odd detector address and 23
delivery turns. Their entrance vectors coincide. Both actually
record the quiet branch without a reset. The final seal signs
are opposite. The obstruction uses the different recorded
magnitudes at the same instrument, independent of those answers.

| Sphere | Home | Active write | Seal write | $R$ | $R'$ |
|---|---:|---:|---:|---:|---:|
| L2-478093 | 139 | 61 | 84 | 95.08993 | 45.97055 |
| L2-792093 | 263 | 94 | 117 | −0.91775 | 0.33938 |

These are two actual preparations in separate histories. Evaluate
each family at the fair reference. Rescale all lengths by $L(p)>0$
uniformly in the setting coordinates. The metric becomes $L^2g$.
Scalar curvature becomes $R/L^2$, so the required negative
curvature slope means $R'-2uR<0$ with $u=L'/L$ at that reference.
The first owner requires $u>0.241$ and the second $u<-0.184$.
The [interval test](test_survey.py) checks these strict bounds,
and [common_scale](Survey.lean) checks the implication. Even
separate constant positive area prices cannot resolve the signs.
The pair was found by comparing the 103 contexts after the
initial sign test. This is a counterexample to a universal
identity for this prescribed ruler. A scale varying across the
three coordinates, a different set of joint questions or a
different entropy region would require another test.

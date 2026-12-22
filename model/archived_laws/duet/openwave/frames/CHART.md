# A local angle fits. Does the sign return with the predicted orientation?

**The angle between neighbouring turns selects a particular round
chart under a geometric interpretation of the three axes. That
interpretation fails on a closed route.** The chart predicts a
rotation of .74744 radians. The [calibrated loop](AXES.md) returns
each polarization unchanged after cancelling the individual turns.

[Geometry calculation](chart.py) · [Numbers](chart.json) ·
[Finite sign and radius proofs](Frame.lean) · [Free detector comparison](FREE.md)

## 2b · The proposed measurement of curvature

Use the contact directions $n_i$ reconstructed from a
[separate delivered record](../../geometry/ball.py) on the same L0
sphere. Adjacent directions have dot $d=\sqrt5/3$. Two neighbours
of 0 have dot $1/3$. A spatial calibration would have to justify
using these bearings for the moving sign. Put the homes on a rim
of unit areal radius in the [round chart](../../README.md), with
sectional curvature $0<K\le1$ in these units. In the embedding of
the corresponding unit three-sphere write

$$
x_i=(\sqrt K n_i,\sqrt{1-K}),\qquad
t_{ij}=\frac{x_j-(x_i\cdot x_j)x_i}{\sqrt{1-(x_i\cdot x_j)^2}} .
$$

Suppose each turn axis is the line of the corresponding outgoing
geodesic. The common cosine between outgoing unit tangents is

$$
c(K)=1-\frac{2/3}{(1-d)(2-K(1-d))}.
$$

An axis reversal changes two of the three local pairwise signs,
leaving their product fixed. The three measured cosines are negative.
The common tangent cosine must then be negative and equal to
$-1/\sqrt5$. Substituting gives **$K=3/4$**. One pair at 0 suffices
for the fit once signs are resolved. The other 59 local angles in
the contact chart satisfy it. The [detector survey](AXES.md) checks
five homes. The common rim radius remains supplied.

At this value the one-edge central angle is $\pi/5$ and the angle
between two of 0's neighbours is $\pi/3$. The predicted shortest
length ratio is $5/3$. The [separate phase experiment](STAR.md)
gives 2 for a **route** through 0. Those arms use different
preparations. Calling each path a shortest segment would create a
second disagreement.

## Transport is a separate prediction

Parallel transport on the unit sphere along the shorter arc from
$x$ to $y$ sends a tangent vector $v$ to

$$
v-\frac{v\cdot y}{1+x\cdot y}(x+y).
$$

This fixes the subspace perpendicular to both endpoints and carries
the forward tangent to the forward tangent on arrival. It follows
also by rotating the arc plane while fixing its orthogonal complement.
Multiply the five maps around 0→1→2→3→4→0, restricting the initial
space to the tangent plane at 0. The following traces use three
tangent dimensions.

| Origin of curvature | $K$ | Neighbour cosine | Return trace | Rotation in radians |
|---|---:|---:|---:|---:|
| Uncentred movement tensor | .708204 | −.438749 | 2.529384 | .700233 |
| Local turn axes | .75 | −.447214 | 2.466861 | .747442 |
| Centred movement tensor | 1 | −.500000 | 2 | 1.047198 |
| Measured compensated loop | — | −.447214 | 3 | 0 |

For this test a hold removes the local rotation imparted by the
move. The hypothesized spatial transport remains. Let $C$ be the
baseline matrix at 0 and $P$ the loop matrix of tag-4 probabilities.
The trace is $\operatorname{tr}((2P-\mathbf1\mathbf1^T)C^{-1})$.
Changing the common readout basis cannot change it. Even permitting
a different orientation at the start, at least one predicted
double probability must miss by at least
$(3-2.466861)/(2\sum_{ij}|(C^{-1})_{ij}|)>.0324$ at the fitted
curvature with exact baseline. With the proper frames used in the
free comparison, preparation and analysis both on 4 give .336483
against .533305 at reader 6. Finite calibration errors in $C$
would also have to be propagated.

## The second direction

Compare the component of the 0→6 axis perpendicular to 0→1 with the
component of the 1→2 axis perpendicular to 1→0. These are two separate
port readings. For the double, first hold at 0 on 0–1, then move
to 1. Use the same preparation columns at 0 and analysis rows at 1
as in the [local calibration](AXES.md). Cancel across 1–5.
The extra table measures the combined step directly.

In each local frame project the other generator $L$ off the axial
generator $E$ by subtracting $E$ times their measured cosine. Divide
by the remaining norm using the same trace pairing. Compare one
transverse generator with the transport of the other. The rim
prediction follows by projecting the tangent vectors and applying
the displayed parallel map. Proper frames at 0 and 1 give
$-(1+\sqrt5)/4$. Even the **absolute** cosines disagree.

| Comparison | Absolute transverse cosine |
|---|---:|
| Round rim, local angles fixed | .809017 |
| Hold then move | 1 |
| Move alone | .866025 |
| Same hold setting, but 1 waits, then move | .866025 |

For example the first preparation and analysis give probabilities
.034995 and .176072 at 5 for the two trials with the hold setting.
Thus the second direction is resolved independently of the choice
of sign on the segment. Parallel transport reverses just the
forward tangent relative to the far observer's outgoing bearing.
It need not reverse the transverse frame.

## Why flipping the axes cannot repair all five edges

The [Lean proof](Frame.lean) allows every home to choose separate
orientations for its three axes. With negative measured cosines and
equiangular outgoing tangents, their orientations relative to the
outgoing tangents have to agree at that home. Call the common sign
$s_i$. The native transfer preserves the axis in the two endpoint
dictionaries. Geodesic transport maps the outgoing tangent at $i$
to the **negative** of the outgoing tangent back from $j$. Thus
$s_i=-s_j$ on each edge. Five such comparisons give $s_0=-s_0$.
This obstruction does not require constant curvature. It requires
the local equiangular interpretation, the same segment both ways and
preservation of its axis, even if the traveller twists about it.

## What if the destination is a split pair?

The actual [two-bearing chart](../../README.md) puts a split at
$P=(n_i+n_j)/2$, inside the rim. The sign and the two reserve halves
are different preparations. Test separately the hypothesis that the
same port direction governs the first step of this split.

With three transverse azimuths spaced by $120^\circ$, common radial
component $x$ and transverse magnitude $b$, the measured angle would
require $x^2+b^2=1$ and $x^2-b^2/2=-1/\sqrt5$. Hence $b=.982247$.
The split radius $r=\sqrt{(1+d)/2}=.934172$ is smaller.
In any spherically symmetric spatial metric
$A(r)^2dr^2+r^2d\Omega^2$, a unit-speed geodesic in a central plane
conserves $r^2\dot\phi$, since the metric is independent of $\phi$.
At launch its magnitude is $b$. At the split it is $r$ times a
component of magnitude at most one. The [radius proof](Frame.lean)
excludes this combination. It leaves other radius assignments open.
For instance normalizing the spherical sum $x_i+x_j$ would instead
place the geodesic midpoint at $r/\sqrt{1-K+Kr^2}=b$ at $K=3/4$.
That differs from the registered midpoint and still leaves the loop test.

For a static optical metric with lapse $N$, the optical circumference
radius is $r/N$. The same conservation law requires

$$
\frac{N_{\rm split}}{N_{\rm rim}}\le\frac r b
=\sqrt{\frac{5+\sqrt5}{8}}=.951057\ldots .
$$

No identification of the readiness rate with lapse has been made.
This is a conditional target for two independent clocks and a
propagating optical signal. The [proper clock premise](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean#L10)
and the [radar comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1873)
remain open. Internal polarization, different routes and additional
torques are still compatible with the readings.

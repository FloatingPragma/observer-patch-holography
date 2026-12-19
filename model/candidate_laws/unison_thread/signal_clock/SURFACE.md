# Can a smooth surface reproduce the arrival table?

**2a · 2b. Yes, at any positive time tolerance.** One static, smooth
two-dimensional surface with proper clocks can approximate all 5,760
[conditional first responses](FRONT.md) simultaneously. A three-dimensional
product space gives exactly the same comparisons. Their first integer
samples can even agree with every label if arrivals are latched. Neither
geometry follows uniquely from the records.

## Which comparisons?

On the L3-1663001 ordinary opening, homes 0 and 1279 compare sealed
deliveries from separate matched interventions. The [independent
check](test_surface.py) reconstructs a weighted graph directly from
the triangles. It checks **all** measured transfer differences in
the common history, including later differences. In the table the launch
set alone gives the same first possible closing times as the full sequence.

| Launch write | Initial seams | Latest first label | Ideal onsets proved | Numerical closings first unequal there |
|---|---|---:|---:|---:|
| 16 | 742, 1883 | 37 | 1,920 | 1,790 |
| 110 | 730, 1882 | 131 | 1,920 | 1,743 |
| 174 | 4 | 198 | 1,920 | 1,731 |

The ideal counts use the [nonidentity proof](nonzero.json) conditional
on each pair of [positive-probability prefixes](FEASIBLE.md) separately.
The last column compares floating-point readings. A detectable signal
in a single receiver's history requires a separate calibration.

The two [corner controls](CORNER.md) also agree. Seam 1439 at write
2 reaches 159 in one graph step. For the reverse preparation on 3,
the distances from 156 and 159 to 1439 are 2 and 1, giving minimum 1.
There is no difference there through 3. The [longer recorded closing
array](corner_view/receipts.json) first differs on 4. In these two
controls the certified transfer comparison extends only through 3.

## A surface construction

Each of the 1,920 seam addresses marks the midpoint of an edge of
the spherical triangulation. Give each half-edge length $1/2$.
Two seams on a common ring meet at a triangulation vertex in two
half-steps. Conversely every graph route between marked points alternates
between marks and vertices. Hence the graph distance $d_G$ between
marks equals the ring-step count exactly. For a launch set take the
minimum over its marks.

Embed this finite graph $G$ in a smooth sphere, with smooth edge
interiors. Start with a scaled round metric, making every half-edge
shorter than $1/2$. Add disjoint positive smooth bumps to the length
factor, one supported near an interior arc of each half-edge and away
from every other half-edge. Scale each bump to make that arc's
**whole half-edge** have length $1/2$. Call the resulting metric $h$.

Choose a smooth function $q\ge0$ vanishing exactly on $G$. For instance,
sum positive bumps on a countable cover of the complement with supports
disjoint from $G$, each scaled to have derivatives through its index
bounded by $2^{-i}$. Set

$$
 h_N=(1+Nq)^2h,\qquad g_N=-dT^2+h_N .
$$

At rest, each station measures $dT$ as proper time. Grant a common unit
per active write and choose zero offsets. Light travel in this model
takes the spatial distance $d_N$. These are supplied clock and
propagation assumptions, independent of how the labels were generated.

For each pair of marks $d_N$ increases monotonically and is at most
$d_G$ because all graph paths retain their length. Parametrize minimizing
paths on $[0,1]$ at constant $h_N$ speed. Their $h$-Lipschitz constants
are at most $d_G$, so a subsequence converges uniformly. The limit
lies in $G$. An excursion off $G$ would require the approximants to
cross a fixed annulus of positive $h$ width with $q$ bounded below
away from zero, at unbounded cost. Length in $h$ is lower semicontinuous
under uniform convergence by its definition using finite partitions.
Thus for the limiting curve $c$,

$$
 d_G\le L_h(c)\le\lim_N d_N\le d_G.
$$

There are finitely many marks, so for any $\epsilon>0$ choose **one**
$N$ with $d_G-\epsilon<d_N\le d_G$ throughout. Minima over emitters
preserve this bound. For $\epsilon<1$ a detector that remembers arrival
until its next integer sample would read $\lceil d_N\rceil=d_G$.
That latch is an additional assumption. The [exact obstruction](CORNER.md)
identifies continuous travel time directly with the recorded integer.

Adding $dz^2$ to $g_N$ and taking all marks at $z=0$ preserves these
distances by projection. This construction describes arrival times
alone. It supplies no amplitude, matter motion, stress or expansion.

**Curvature cost.** No uniform curvature or regularity bound is imposed.
Indeed for sufficiently large $N$ this family violates null convergence.
In local conformal coordinates about a regular point of $G$, write
$h_N=e^{2w_N}(dx^2+dy^2)$, $w_N=w_0+\log(1+Nq)$. If Gaussian curvature
were everywhere nonnegative, $\Delta w_N\le0$ and the center value would
bound each small circle average from above. The center value is fixed,
while a circle arc off the graph has $q$ bounded below by a positive
constant, so that average diverges. At a negative-curvature point the
ultrastatic spacetime has $\mathrm{Ric}(k,k)=K|k_{\rm surface}|^2<0$
for a null ray with nonzero surface component. This argument concerns
this family only.

## A finite test with a regularity bound

The [four-station plan](TETRA_PLAN.md) uses stations 4, 328, 529, 1914
with all six graph distances 14. In the known arm launched on 174
all three other closing readings first differ on 188. For stationary
reciprocal propagation, averaging opposite label delays cancels constant
station offsets. The clock scale, source and receiver latency, response
law and timing errors still need calibration. Consider a **total**
error budget placing all six physical distances in $[13,15]$.

* **Regular surface control.** Assume the four stations and their
  minimizing paths lie in a normal geodesic disk of radius $R$,
  with $|K|R^2\le9/16$. In geodesic polar coordinates the metric
  is $dr^2+J^2d\theta^2$, with $J''+KJ=0$, $J(0)=0$, $J'(0)=1$,
  $J>0$ away from the center. Put $a=3/(4R)$. Comparing with
  $S=\sin(ar)/a$ and $H=\sinh(ar)/a$ gives $S\le J\le H$.
  Indeed $(J'S-JS')'=(a^2-K)JS\ge0$ and
  $(J'H-JH')'=-(a^2+K)JH\le0$. The initial ratios are one.
  On this disk $29/32\le J/r\le32/29$ by the sine lower
  bound $1-(ar)^2/6$ and the hyperbolic sine series bounded
  by the geometric series with ratio $(ar)^2/6$.

  Compare a straight coordinate chord and an actual minimizer.
  The Euclidean separations in this disk would all lie between
  $13(29/32)$ and $15(32/29)$. Their ratio is strictly below
  $\sqrt2$. Four distinct planar points require ratio at least
  $\sqrt2$. A convex quadrilateral has an angle at least
  $90^\circ$, and a point inside a triangle sees a pair of corners
  separated by at least $120^\circ$. Collinear triples already give
  ratio at least two. Apply the cosine law in each case.
* **Three-dimensional control.** Any six distances in that box admit
  a Euclidean tetrahedron. Their squared-distance matrix $M$ has
  off-diagonal entries $197\pm28$ and zero diagonal. For any centered
  vector $v$, $v^TMv\le(-197+3\cdot28)\|v\|^2$ by
  $2|v_iv_j|\le v_i^2+v_j^2$. With $P$ the centering projector,
  $-PMP/2$ is a Gram matrix of rank three, positive on the centered
  subspace with eigenvalues at least $113/2$. Its four vectors have
  the prescribed pairwise distances, as seen on $e_i-e_j$.

This would discriminate two named geometric descriptions. The
regularity and calibration conditions require separate evidence.
Four points alone cannot choose a volume over unrestricted curved
surfaces or establish that gravity causes the delays.

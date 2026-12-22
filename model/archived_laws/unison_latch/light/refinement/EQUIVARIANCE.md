# Can changing the bearings rescue the round arrival rule?

**2a · Observer 8.** If 8–11 records an influence by write two
from each of 72, 66 and 119 and later than two from both 74 and 73,
no choice of bearings respecting the usual icosahedral rotations
can explain those bins by prompt direct motion on one round shell.
This local implication assumes a common launch time and cadence.

**2b · Agreed readings.** If the same inequalities hold in both
directions, the exclusion allows arbitrary fixed offsets between
the clocks. The turn argument uses only the contact labels and the
[planned comparisons](PLAN.md). The [exact calculation](equivariance.py)
and [tests](test_equivariance.py) use no response values. Applying
the implication requires the actual measured comparisons at the
stated sensitivity on one preparation.

## The six contacts

Take the parent vertices in the [L1 subdivision](../../../chime/sphere.py)
and label each new vertex by the parent side it bisects. The triple
$(a,b,c)$ denotes the contact joining the midpoints of $ab$ and $ac$.
Contact numbers are zero based in lexicographic order of corner pairs.
Each triple in the table goes around its parent face in the same
orientation. A proper icosahedral rotation therefore sends the triple
of 61 to each indicated triple. All six contacts are between two
hexagons. The last column counts steps through shared polygons.

| Contact | Homes | Parent triple | Steps from 61 |
| --- | --- | --- | ---: |
| 61 | 8–11 | 0, 7, 1 | 0 |
| 72 | 17–19 | 10, 0, 11 | 2 |
| 66 | 2–3 | 5, 11, 0 | 2 |
| 119 | 32–35 | 10, 6, 7 | 2 |
| 74 | 18–19 | 11, 10, 0 | 3 |
| 73 | 1–3 | 11, 0, 5 | 3 |

As examples, take the unit direction of the sum of the two corner
vectors at each contact, or use the sum of the directions of the
two home centres. In the latter convention each home centre is the
normalized sum of three corner vectors. The angles at the sphere's
centre relative to 61 are 72.00° or 71.99° for 119, and 68.79° or
68.95° for 74. In either convention 119 is farther away. The next
argument also covers other choices of direction.

## An identity for every choice of bearing

Let $e_j$ be the unit vector of parent corner $j$ in the regular
frame. Distinct adjacent corners have dot product $c=1/\sqrt5$.
The other dot products are $-c$ or $-1$ for an antipodal pair.
Write the unknown unit direction of 61 in the basis of its parent face,

$$
n_{61}=x e_0+y e_7+z e_1.
$$

Equivariance means that turning a contact also turns its direction
by the same proper rotation. Thus the contact with triple $(i,j,k)$
has direction $x e_i+y e_j+z e_k$. No reflection or prescribed
midpoint is needed. Set $q_i=n_{61}\cdot n_i$ and $S=x^2+y^2+z^2$.
The dot products in the table give

$$
\begin{aligned}
Q&=(q_{72}+q_{66})/2=c x^2+(1+c)x(y+z)/2,\\
q_{119}&=cS+(1-c)yz,\\
W&=(q_{74}+q_{73})/2=cS+(1-c)x(y+z)/2 .
\end{aligned}
$$

With $\alpha=(1-c)/(1+c)=(3-\sqrt5)/2$ strictly between zero and one,

$$
\alpha Q+(1-\alpha)q_{119}-W=-c\alpha(y-z)^2\le0.
$$

For direct arrivals monotone in angular separation, each of the
three earlier contacts must have larger $q$ than **both** later
contacts. The left side would be strictly positive. Changing
the latitude or the scale cannot fix this contradiction. Even if
different contact orbits have different radii, these six belong to
the same orbit.

## What timing assumptions enter?

Suppose a common spherical centre and a common radial history for
this orbit. Assume the first sampled response registers causal reach
without extra processing time, missed pulses or earlier signals.
In a round geometry with

$$
ds^2=-N(t,r)^2dt^2+B(t,r)^2dr^2+R(t,r)^2d\Omega^2
$$

and positive lapse, any allowed path between stations in a given
time window permits a path to a smaller angular separation. Keep
the same $t,r$ and replace the angular track by a shorter great-circle
arc traversed in proportion to its original angular length. The
angular speed only decreases. A route through a regular centre can
exit at any bearing. This establishes monotonicity even for a varying
scale factor or a radial delay common to all directions. It assumes
the measured front follows this causal reach.

Take the launch at 61 as zero, its second close as time 2 and
another station's offset as $\delta$ in this common time convention.
For reciprocal trials the two travel windows are $[0,2+\delta]$
and $[\delta,2]$. One lies inside $[0,2]$ and the other contains it.
By spherical symmetry the two points can exchange roles. If both
directions arrive by the second close, the shorter window suffices.
A reversed window would already contradict these early readings.
If neither arrives by then, even the larger window fails. With
timelike station histories allowing waiting, reachability on $[0,2]$
therefore separates the two groups for any fixed offsets.

The consequence concerns one interpretation of the thresholded
closes. Relay propagation, direction-dependent speeds, unresolved
signals, unequal processing delays or a source breaking the proposed
rotational symmetry remain possibilities. The argument does not
identify a spatial dimension, a stress source or an expansion rate.

From the repository root run
`python -m model.candidate_laws.unison_latch.light.refinement.equivariance`
and `python -m pytest model/candidate_laws/unison_latch/light/refinement/test_equivariance.py`.

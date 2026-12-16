# Can more markers save a range comparison?

**Sixteen distinct pairs are necessary and sufficient** among the ten 1235
markers in the [shared slot convention](survey_rank.md). The observers must
recover the trace for every symmetric spatial curvature change while
cancelling arbitrary first-order motion of each marker. Count one calibrated
squared-range slope per pair. The result assumes this local expansion and
the shared electric-slot registration. The direct colour convention changes
Z. The witness `12356XY` avoids Z, but the lower bound over all ten markers
does not transfer automatically. No physical range or curvature has been
measured by this count.

## Two targets

Let $x_i$ be the integer coordinates from `survey_rank.points()` and
$v_{ij}=x_i\times x_j$. With the common curvature factor removed, weights
$w_{ij}=w_{ji}$ must satisfy

$$
\sum_{j\ne i}w_{ij}(x_i-x_j)=0,\qquad
\sum_{i<j}w_{ij}v_{ij}v_{ij}^T=G,
$$

where $G$ has unit diagonal and off-diagonal $-1/\sqrt5$. The first equations
cancel independent endpoint shifts, since the blank Gram matrix is invertible.
The second tests every component of the curvature matrix in dual coordinates.
If two inputs agreeing on the sampled slopes must agree on the trace, the
trace kills the kernel of this linear observation map and therefore has such
weights.

All columns are integral. Any rational row dependence annihilating the
columns must separately annihilate the diagonal and off-diagonal parts of
the target by irrationality. Hence any feasible support admits weights
$D-E/\sqrt5$ with rational $D,E$ solving those two systems. The
[test](test_survey_minimum.py) gives the explicit sixteen pairs with $2D,2E$
and checks each deletion.

## Excluding fifteen

Take a sparsest solution. Degree one contradicts equilibrium. At degree
two the marker must lie at $x=(1-t)x_a+t x_b$. With incident weights
$p,q$, equilibrium gives $pt=q(1-t)=z$. Remove both edges and add $z$
to pair $ab$. This preserves the endpoint forces and the curvature moment
since $pt^2+q(1-t)^2=z$. Thus every used marker has degree at least three.

For $n$ used markers and at most fifteen pairs, at least $4n-30$ vertices
have degree three. Each has coplanar incident vectors with no parallel
pair, since no four markers are collinear and no edge has zero weight.
Choose that many vertices, enumerate compatible triples and allow **all**
edges among the remaining vertices. Discard only panels in which some
degree cannot reach three. This covers every possible minimizer with eight
or more markers. Panels may overlap.

| Markers | Panels checked | Feasible panels | Least support |
|---|---:|---:|---:|
| 6 | 210 | 0 | — |
| 7 | 120 | 56 | 16 |
| 8 | 17,804 | 388 | 16 |
| 9 | 19,130 | 0 | — |
| 10 | 3 | 0 | — |

At six and seven use complete panels, padding smaller sets with unused
markers. The last three rows concern the sparse candidates only.
[Exact row reduction](survey_minimum.py) leaves at most one free edge in
each feasible panel. Every varying edge vanishes at just one value of the
free pair $(D,E)$. Counting coincident values, including $(0,0)$ for the
free edge, gives the maximum simultaneous deletions.

The short tests replay six, seven and ten markers plus selected eight-
and nine-marker sets. Regenerate the [full counts](survey_minimum.json)
from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.survey_minimum`.

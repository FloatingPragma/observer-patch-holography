# Can a linear ruler identify the two three-coordinate readings?

[Seven observers](../../holography/receivers/README.md) ·
[Coordinates](../../holography/receivers/glue.json) ·
[Signed circuit axes](README.md) · [Exact calculation](ruler.py)

**The quotient radius has a measurable geometric
cost if interpreted as Euclidean distance.** For
the base placement the smallest possible worst
relative discrepancy over the 21 observer pairs
is 13.53375%. In the alternative placement the
infimum is 7.17968%. These are exact optimization
results reported to the displayed precision. Both
placements reproduce all the shared counts.

## What is being tested?

Use the published coordinates of the seven receivers
on the Level 202 overlap of job `20261216-v5-r13952-02`,
seed 2026120202, shot 0, radius 13,952 with 96 halo
rings. The run manifest has SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The code reads the [published receipt](../../holography/receivers/glue.json)
with SHA-256
`28959fa3d6a335108fa468ef0ede83f97ef386cd9828403a764b646a7b8facfa`
and checks its joined digest, panel and base anchors.
It uses the two reported placements. It does not
rerun the large archive.

A receiver retains three coordinate differences.
For a difference $v$ of two such triples, write

$$
r(v)=(\max(0,v_1,v_2,v_3)-\min(0,v_1,v_2,v_3))/2.
$$

This is the least possible infinity norm after
adjusting the common offset. It bounds a count.
Suppose one also wants it to equal the length in
a common Euclidean chart such as that used for
the circuit triplet. Allow any fixed invertible
linear transformation, including shear and a free
unit. This is equivalent to choosing any positive
definite $G$ and using $\sqrt{v^t Gv}$. No charge
measurement at Level 202 enters this test. The
interpretation as a ruler is the hypothesis under
test, beyond the [count theorem](../../holography/README.md).

## A bound for both placements and their full segment

Use panel indices in receipt order. The first four
are 1597151118, 1597151106, 1597151119 and 1597151113.
In either placement they give $0,-2e_1,-2e_2,-2e_3$.
The three incident radii are one, while each pair of
outer points has radius two. For any Euclidean
images $a_i$ relative to the centre,

$$
\sum_{i<j}|a_i-a_j|^2
=3\sum_i |a_i|^2-|\sum_i a_i|^2.
$$

With relative tolerance $\delta$ this requires
$12(1-\delta)^2\le9(1+\delta)^2$, hence
$\delta\ge(2-\sqrt3)/(2+\sqrt3)$. This part
allows even nonlinear placements in any Euclidean
dimension. Equality forces a planar triangle
centred at the origin. It is impossible for a
nonsingular linear chart on these three axes.

In the alternative placement, $G=I/2-\mathbf1
\mathbf1^t/6$ with $\mathbf1=(1,1,1)^t$ has rank
two. All 21 ratios $v^tGv/r(v)^2$ lie between
one and $4/3$, attaining both ends. Adding a
positive multiple of the identity tending to zero
and rescaling approaches the stated infimum.

## Sharp bound on the base placement

For each pair $ij$ form the row
$L_{ij}=(a^2,ab,ac,b^2,bc,c^2)/r(v)^2$ for
$v=(a,b,c)$. Its dot product with
$(G_{11},2G_{12},2G_{13},G_{22},2G_{23},G_{33})$
is the squared ratio. Normalize the smallest ratio
to one and call the largest squared ratio $T$.
The [rational check](ruler.py) verifies the identity

$$
432 L_{13}+396 L_{15}+45 L_{26}+108 L_{36}
=45 L_{01}+224 L_{35}+300 L_{46}.
$$

Consequently $981\le569T$. Equality is attained
by the positive definite matrix

$$
G=\frac1{36416}
\begin{pmatrix}
15696&-4218&-3868\\
-4218&13194&-5241\\
-3868&-5241&12984
\end{pmatrix}.
$$

The code reconstructs the matrix from the active
rows, checks the leading principal minors and tests
every pair. Scaling lengths by $2/(1+\sqrt T)$
balances the two worst errors. The optimum is
$(\sqrt{981/569}-1)/(\sqrt{981/569}+1)$.

## Extension to all directions

If a single linear ruler is required on the whole
quotient, the minimum tolerance is
$(\sqrt2-1)/(\sqrt2+1)$, about 17.16%. Represent
$v$ by $(0,v)$ centred to zero mean in four dimensions.
A bound $r^2\le G\le T r^2$ on all vectors survives
averaging over coordinate permutations. The averaged
quadratic form is a multiple of the ordinary squared
norm on the zero-sum subspace, since its diagonal is
constant and its off-diagonal entries are constant.
At $r=1$ the squared norm is at least two by the
two extreme coordinates and at most four by
centering the extrema and then subtracting the mean.
Both values occur, at $(1,-1,0,0)$ and
$(1,1,-1,-1)$. Thus $T=2$ is sharp. This last
claim concerns a continuum of test directions,
without assuming the measured origins fill it.

The calculation excludes an exact direct identification
of these rulers. It leaves independent ranging and
a different metric inferred from calibrated clocks
available. Resolving a charged trajectory requires
matching the same interventions across receivers
and comparing such ranges with the signed detector.

## What would select a placement?

The [inverse](ruler.py) takes eight independent
squared ranges and predicts the other thirteen
without using $r$ as a distance. It tests a static
Euclidean reading on matched events and a common
linear chart in the published interpolation. Supply
round-trip readings on calibrated local clocks,
corrected for the known turnaround and converted
to one length unit by a separate signal calibration.
Require reciprocal agreement at the claimed precision
and check that the anchors are stationary through
the measurement. The first-delivery counts alone
do not supply those observations.

Write $D_{ij}$ for the squared ranges. Take the
six among the first four anchors and $D_{04},D_{24}$.
The three displacements from 0 to its neighbours
give a basis with Gram entries
$G_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$ for $1\le i,j\le3$,
using $D_{ii}=0$. Require positive definiteness.
In this basis the fifth point has coefficients
$(3/2,w/2,2)$ for $4\le w\le1674$. Subtracting
its two squared distances gives

$$
w=(D_{04}+D_{02}-D_{24}-3G_{12}-4G_{23})/D_{02}.
$$

Check the sum as well. A common shift of both
distant readings preserves the difference while
violating this second test. The last two points
have coefficients $(3/2,w/2,1)$ and
$(3/2,w/2+1,3)$. This fixes every remaining
range through $G$. No inference of absolute
orientation or handedness is needed.

If each input square has absolute error at most $e$,
the numerator has error at most $11.5e$ by expanding
the two Gram entries. For a measured denominator
$\widehat D_{02}>e$, the inferred width $\hat w$
has radius at most
$(11.5+|\hat w|)e/(\widehat D_{02}-e)$.
The code gives central forecasts only at nonzero
error. The bound concerns the width alone.
The [tests](test_circulation.py) use synthetic
calibrated ranges in a skew basis at both endpoints
and $w=19.5$. They recover all thirteen withheld
values and reject the equal shift in the exact
case. These data test the inverse. No width is
selected for the actual seven receivers.

    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.ruler

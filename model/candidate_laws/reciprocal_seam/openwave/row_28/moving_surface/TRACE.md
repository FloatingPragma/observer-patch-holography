# Measure the area twice more

The [two-ruler sign](../fixed_surface/ceiling/README.md) only needs an upper bound on this trace for a static vacuum sphere. The [colour comparison](../record_ball/area/README.md) detects unequal stretches at equal area on its statistical geometry.

For a smooth sphere in a time-symmetric Einstein vacuum slice, repeat
the area survey after moving every point by signed proper distance s along
its normal. If the initial spatial bending vanishes, the exact test is

    Λ A(0) = 12π    if and only if    A″(0) = −8π.

This uses spatial distance and the corresponding square units. No cosmic
clock or horizon classification enters.

[Scalar proof checks](Trace.lean) · [Area replay](offset.py) ·
[Area readings](offset.json) · [Angular bounds](trace.json) ·
[Angular replay](trace.py) · [Tests](test_trace.py)

## One displacement setting with either sign

Use the regularity, vacuum and sign conventions of the [two-motion
test](PAIR.md). Work before any focal point or self-intersection of the
parallel surfaces. Write S for the spatial shape operator, H = tr S and K
for intrinsic Gaussian curvature. The logarithmic derivative of area
density is H. In a parallel frame the tangent Jacobi matrix L obeys
L′ = S L and L″ = −M L, where M is the normal curvature operator.
Thus S′ = −S² − M. The second derivative of the density divided by
its original value is

    H² − tr(S²) − Ric(n,n) = 2 det S − Ric(n,n).

The scalar constraint and Gauss equation give Ric(n,n) = Λ − K + det S.
Integration and Gauss–Bonnet yield

    Λ A(0) = 4π + ∫ det S dA − A″(0).

It suffices that the integral of det S vanish. A minimal surface with
nonzero shear contributes a negative term despite zero mean curvature.
A measured nonzero integral also works. On a three-sphere of radius R,
the equator gives A(s) = 4πR² cos²(s/R), with A″(0) = −8π.
The [product vacuum](../vacuum_source/README.md#constructed-controls-with-area-4π)
gives constant area and A″(0) = 0. Central areas can be identical.

Use [A(d) + A(−d) − 2A(0)]/d² for step d. For area errors at most ε
and |A⁽⁴⁾| ≤ M₄, Taylor's theorem bounds the error by
4ε/d² + M₄ d²/12. Position errors at most δ add at most 4Lδ/d²
if |A′| ≤ L on the enlarged interval. Add the uncertainty of the shape
integral when comparing with 12π. Exact equality requires a structural
implication or exact control of the remaining terms. The equatorial
control loses a fraction 4πd²/A(0) to leading order on each side.

## What the electric area detector sees

On the complete Level 2 chart of release `20261203-electric-seams-v1`,
repeat the [electric loop area measurement](../operational_endpoint/README.md)
at observer 0. Put opposite magnetic fluxes −s and s on faces 0 and 1.
Here s is a **field setting**. In two copies of each preparation either
launch a unit circulation on face 1 or leave it parked. Read the signed
electric sum around face 1 separately in both copies. Only then subtract.
The [receipt](offset.json) binds the manifest, Level 2 archive and
differences by SHA-256.

| s | Parked sum after one comparison | Inverse response from 187 differences | Electric area |
|---:|---:|---:|---:|
| −1 | −12/5 | 159/160 | 160 |
| 0 | 0 | 159/160 | 160 |
| 1 | 12/5 | 159/160 | 160 |

Reconstruction from the first seam readings and the prepared zero total
flux recovers both signs. The area signal is identical for **every**
common background on the fixed chart by linearity. An additive constant
on the magnetic field cancels on every seam since the sides have opposite
signs. The zero-flux convention fixes that constant. The earlier
changed-weight control recovers 317/2 despite identical first three
differences. The instrument is sensitive to its area rule.

Varying this background cannot give the required area derivative through
this inverse response. The conversion to proper normal offsets, initial
shape integral and proper area calibration remain open. No zero physical
curvature follows.

## Three nonuniform motions

This alternative follows up the [orientation comparison](README.md#test-without-a-wave-speed-or-a-laplacian-calibration)
on its already selected triangles. Suppose S = 0 initially. Let three
proper normal velocities form a unit vector F at each point, with degree
+1 after choosing the target orientation. These are hypotheses about
calibrated motions. Dividing signals by their norm changes derivatives.

Let h be the three first variations of H. The [shape variation](PAIR.md)
gives h = −ΔF − (Λ−K)F. The Laplacian of |F|² = 1 vanishes, so
F·h = |dF|² − Λ + K. In an oriented orthonormal tangent frame put
u = dF(e₁), v = dF(e₂), J = F·(u × v) and

    C = |u + F × v|² = |u|² + |v|² − 2J ≥ max(0,−4J).

Expand the square with the opposite sign to see the bound.
The degree formula gives ∫J dA = 4π. Consequently

    Λ A = 12π + ∫ C dA − ∫ F·h dA.

One equality of integrals would suffice. A coordinate map of a round
sphere has C = 0. A folded map requires a compensating positive
integrated trace reading to give the same answer.

## How large a correction would the Level 202 signals require?

Use only the four sample rays of each [adjacent pair](record.json)
on the two verified surveys. Assume the directions there are the recorded
rows in an orthogonal, equal-gain launch basis up to a common orthogonal
transformation and positive gains by receiver. Require the two coherently
ordered patches to map to the corresponding radially projected spherical
triangles with their indicated signed areas, for instance by short
great-circle boundaries and no extra wrapping. This hypothesis concerns
the intervening paths. No zero readings elsewhere are normalized.

For three noncoplanar rows x,y,z put
d = |det(x,y,z)|/(‖x‖₁ ‖y‖₁ ‖z‖₁). Their unit directions have
absolute determinant at least d. Radial projection of the flat
barycentric triangle of unit vectors has area density equal to their
absolute determinant divided by the cube of the norm of the interpolated
vector. That norm is positive and at most one. The parameter triangle
has area 1/2, so the solid angle is at least d/2. One patch reverses
orientation under either global orientation choice. With the smaller
d of the pair,

    [Λ A − 12π + ∫ F·h dA]/(12π) = ∫ C dA/(12π) ≥ d/(6π) > 7d/132.

Allow independent absolute errors of 0.001 per signed reading. The
determinant is affine in each entry separately. Its extrema on the box
occur among the 512 corners. Increase each row norm bound by 0.003.
The exact rational [bounds](trace.json) give at least **8.860 parts per
million** over all 23 delays and **0.9810938%** at delay 8. At the
target these are lower bounds on the required integrated trace response
divided by 12π. No physical trace response was observed and no
discrepancy with a cosmological survey follows. An arbitrary change
of launch basis preserves the sign test but can invalidate these numbers.

## Replay

From the repository root with the research environment run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface
d=model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface
python3 -B -m "$m.offset" | diff - "$d/offset.json"
python3 -B -m "$m.trace" | diff - "$d/trace.json"
python3 -B -m pytest -p no:cacheprovider -q "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Trace.lean")
~~~

Lean checks the scalar identities and inequalities given the geometric
inputs. The variation, integration and calibration arguments are above.

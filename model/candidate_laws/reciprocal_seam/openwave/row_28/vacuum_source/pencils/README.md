# Three light pencils can replace the derivatives

For a smooth spacelike sphere Σ on the four-dimensional Einstein vacuum
branch, observers can test **ΛA = 12π** with transverse areas alone.
At every point take the two future null normals and any third future
null direction distinct from both. In each direction, track the same
narrow bundle of neighbouring free rays across three ordered sections
through the region. Each outside area must be **at least the middle
area**. The sphere lies at the middle section. This comparison needs
neither equally spaced timestamps nor a calibrated launch angle.
The physical pencil measurements remain open.

[Design](DESIGN.md) · [Lean](Pencil.lean) · [Receipts](records.json) ·
[Replay](audit.py) · [Controls](test_pencils.py) · [Surface identity](../README.md)

## Why the comparison works

Use infinitesimal proper transverse areas, no caustic, twist-free
congruences and null convergence along each tested segment. The
two normal families must depart orthogonally from the same smooth Σ.
With affine parameter λ and a parallel transverse frame, write J for the
invertible Jacobi matrix of separations, B = J′J⁻¹ and
r = √|det J|. The Jacobi equation gives B′+B² = −R, where R is the
screen tidal matrix. Twist-free means B is symmetric. It can be checked
at one section since JᵀJ′−J′ᵀJ is constant for symmetric R.

    r′/r = tr(B)/2
    r″/r = −((B₁₁−B₂₂)²+4B₁₂²)/4 − Ric(k,k)/2 ≤ 0.

Concavity forces r constant between the three sections. The derivative
identities then give B=0 throughout and R=0. [Lean](Pencil.lean)
checks the secant argument, vanishing matrix and the elimination below.
The optical equation and its application to these observations are
analytic premises.

Use the [surface frame and signs](../README.md). At Σ, the normal
families have shape matrices B₀±B₃, so both vanish. The surface is
totally geodesic. For orthogonal unit tangents v,w set X=R(v,w,v,w),
E=R(e₀,w,e₀,w), P=R(n,w,n,w) and D=R(e₀,w,n,w).
The normal tides give E±2D+P=0. Write the third direction up to
positive scale as e₀+c n+s v with c²+s²=1 and s≠0. Its tide on w is

    0 = E+2cD+c²P+s²X = s²(X−P).

The mixed terms R(e₀,w,v,w) and R(n,w,v,w) vanish by Codazzi,
since the shape operators vanish across the surface. Equivalently
covariant derivatives along the surface preserve its tangent space,
so the curvature of three tangent vectors is tangent. Hence P=X,
Λ=Ric(w,w)=−E+P+X=3X and the Gauss equation gives K=X. Integrate
K over Σ to get ΛA=12π. There is no extra isotropy assumption.
The [independent area calibration](../../operational_endpoint/README.md)
and vacuum stress reference still have to refer to this surface.
A finite set of sampled points needs a proved extension or error control.

**Controls.** In constant curvature the normal tides vanish, and a
totally geodesic sphere and parallel pencils pass. In the unit product
control of the surface test the two normal sheets pass, but the third
pencil has tides ±s². Its initially parallel area ratio at λ=1 is
cosh(s) cos(s), between 0.931 and 0.933 for s=4/5 by alternating series.
Even in flat space the twist-free matrix diag(1+λ,1−λ/2) gives equal
areas at 0 and 1 but 9/8 at the midpoint. With twist the matrix
[[1,λ],[0,1]] keeps area constant despite nonzero deformation. These
checks concern exact areas. Rounding or a finite spread of rays calls
for separate bounds.

## Which records carry the comparison?

* The [small material survey](../../../row_27/BUNDLE_APERTURE.md)
  gives four matched triangles from 13 independent sender/receiver pairs.
  Owners 14,34,74 and 15,35,75 both give sides 3,4,3 in half-return
  versions. Only this pair has equal fitted area. These are two
  endpoint surveys of separately booked transmissions. They supply
  neither the third cut, the twist reading nor a calibrated proper area.
* A separate discrete check uses the [Level 202 windings](../../quantum_words/README.md)
  at 1597151106 and observer 0 (1597151118). The [receipt](records.json)
  carries both release manifest digests. Let Yᵢ be their two signed
  responses to two unit launches at comparison i. A closed recurrence
  Yᵢ₊₁ + bᵢYᵢ₋₁ = LᵢYᵢ with Lᵢ self-adjoint in a fixed positive metric H
  preserves zero skew of Yᵢᵀ H Yᵢ₊₁, since the skew is bᵢ times the
  preceding one. This permits nonuniform comparison gaps. On the
  full field the registered symmetric recurrence has that property
  with identity metric and zero initial magnetic contrast.
* On the two returned sums, three consecutive zero-skew conditions are
  linear in H₁₁,H₁₂,H₂₂. Their coefficient determinant exceeds 0.0076.
  Even an absolute error of 10⁻⁶ in each normalized return changes it by
  less than 0.004033. Each coefficient contains at most four products
  of returns of magnitude at most seven. At error ε its change is at
  most d=4(14ε+ε²). Coefficients have magnitude at most two, so the
  six determinant products change in total by at most 6((2+d)³−8).
  The first two area factors |det Yᵢ| also change from 36 to 544/243.
  These are simulated means. The check excludes the closed discrete
  interpretation of this pair. A smooth Jacobi flow need not obey this
  difference equation on sampled sections. Neither the full-field skew
  identity nor the carrier census identifies physical null pencils.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_source.pencils
d=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_source/pencils
python3 -B -m "$m.audit" | diff - "$d/records.json"
python3 -B -m unittest "$m.test_pencils"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Pencil.lean")
~~~

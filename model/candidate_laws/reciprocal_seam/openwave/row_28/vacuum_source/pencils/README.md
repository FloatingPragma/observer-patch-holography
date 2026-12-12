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

## A shorter check using only three returns

The [same Level 202 counters](records.json) allow a direct test of **continuous** focusing, even if the equally numbered returns occur at unequal affine intervals. Suppose on this interpretation the absolute determinant of each two-receiver response is proportional to the proper transverse area of one pencil of light. Constant changes of source and receiver basis multiply all three areas by the same factor. A gain whose logarithm is affine along the beam is also allowed.

For transverse area A in an invertible twist-free pencil the optical equations above give

    (log A)″ = −tr(B²) − Ric(k,k) ≤ 0.

Adding an affine function to log A preserves concavity. Hence an interior reading cannot be strictly below both neighbours. The [first three determinants](pooled.json) are **36, 544/243 and 91248527/5904900**, approximately 36, 2.239 and 15.453. All stay positive under independent errors of 10⁻⁶ per normalized matrix entry. The middle dip survives. Unknown spacing, constant area gain and exponential drift in affine parameter cannot rescue this interpretation. This test allows continuous optical evolution between the readings and uses no discrete Jacobi update. A caustic, twist, a different area reader or failure of null convergence changes the hypotheses. This is a retrospective check of this instrument alone.

**A single aggregate can suffice given an affine midpoint.** Each station j with each required direction reports only

    Dⱼ = log(Aⱼ(0)² / (Aⱼ(−aⱼ) Aⱼ(aⱼ))).

Here zero is the station's own crossing. The two gaps must agree in an affine parameter on that ray. No common duration, affine scale or absolute detector gain is needed. A linear drift of log gain cancels separately on each triple. Integration gives

    Dⱼ = ∫ (aⱼ−|t|) [tr(Bⱼ²) + Ric(kⱼ,kⱼ)] dt,  −aⱼ ≤ t ≤ aⱼ.

Each Dⱼ is nonnegative. A nonpositive sum with strictly positive weights forces every Dⱼ to vanish, hence every deformation vanishes throughout the interior by continuity. The three directions then give the surface result above. For a smooth surface this requires continuous coverage and positive weight on every open patch, or a separate theorem extending a finite survey. The aggregate reduces the reported numbers, without removing the need for actual proper-area comparisons. The absolute area of the surveyed surface still enters Λ.

On the three measured matrices the outside product divided by the squared middle reading is 821236743/7398400. Even with the entry errors the ratio exceeds 111. If these were affine midpoints the ratio would have to be at most one. In contrast, the flat shearing control above gives 64/81 and a constant-area control gives one. The [algebra in Lean](Pencil.lean) checks the ordered comparison and noncancellation for finite sums. [The replay](pooled.py) propagates determinant errors. [Tests](test_pooled.py) check every corner of the error boxes and both controls under varied gains. A small positive aggregate bounds an integrated deformation. Without a regularity estimate it gives no pointwise bound on the tidal field.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_source.pencils
d=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_source/pencils
python3 -B -m "$m.pooled" | diff - "$d/pooled.json"
python3 -B -m "$m.audit" | diff - "$d/records.json"
python3 -B -m unittest "$m.test_pencils"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Pencil.lean")
~~~

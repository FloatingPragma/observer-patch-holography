# One oblique ray can certify the interior

**Two targets give exactly the same launch direction and opening, yet
their reported arrival angles differ by 43.9°.** A direct ray in a
static spherical region cannot do this. With the [six-side electric
reader](../sky_angles/README.md), the Level 202 angles consequently
fail a comparison that would otherwise suffice to find the effective
vacuum curvature. No grazing ray or comparison of remote clocks is
required.

[Design](DESIGN.md) · [Receipt](record.json) · [Replay](measure.py) ·
[Scalar proof](Bounds.lean) · [Tests](test_measure.py)

**No radius survey is necessary if the two ends compare signal spacings.** The [same-path clock test](FREQUENCY.md) combines that shift with the three directions. The ten available comparisons all exceed the allowed ceiling.

## The observer comparison

A central observer O compares the directions to two supported stations
A and B at independently surveyed areal radii a and b, with u = a/b
strictly between zero and one. Call the opening φ. A launches a direct
outward ray toward B, making angle α to the outward radial direction.
B records incidence β relative to the radial axis, equivalently the
angle between the directions back to A and O. Use the same stationary
paths in both directions, with strictly increasing radius from A to B
and no winding. Take 0 < β < α < π/2 and 0 < φ < acos u.

In the regular static spherical geometry and with the two null
convergence signs of [the shell identity](../vacuum_identity/README.md),

    q_open = tan α (cos φ − u)/sin φ
    q_exit = √[(1−u²)/(1−(sin β/sin α)²)]
    q_open ≤ Q ≤ q_exit.

**Equality of the two readings forces constant curvature through b**
and their common value is the stationary lapse q(a) relative to O.
On the positive branch, q(a) < 1 and Λ_eff = 3(1−q(a)²)/a².
This is local. Bare stress separation, extension to a horizon and
the late observers' calibration each require their own support.

For example, suppose a patch of [loop weight](../operational_endpoint/README.md)
p corresponds independently to shell area 4πa² = A₀p. The electric
calculation gives J_loop/p = 1−p/W at total weight W = 10 × 4²⁰² on
the supplied level. If both angles give q(a)² = J_loop/p, they establish
Λ_eff = 12π/(A₀W). The electric calculation alone supplies neither this
equality nor the shell area. The radius ratio must also come from a
separate comparison.

## Proof

Write the static metric as −q²dt² + dr²/U² + r²dΩ² with q,U positive
and q(0) = U(0) = 1. Put g = q/U, D = 1−U² + rU² ∂ᵣlog q and J = rgD.
The [Ricci calculation](../vacuum_identity/identity.py) gives

    ∂ᵣJ = r²g R_angular + r ∂ᵣg ≥ r ∂ᵣg ≥ 0,     J(0) = 0.

Here R_angular is the null contraction. Radial null convergence gives
the last sign. Use x = a/r on [u,1], writing g(x) for g(a/x). Let G
be its mean, I(x) = ∫ₓ¹g(v)dv, y = 1−I/G, Q = q(a)/G and

    V(y) = (q(a)² − x² q(a/x)²)/G².

The key bound is **V(y) ≤ 1−y²**. Indeed write g = g₁ + h with
g₁ = g(1), h nonnegative and nonincreasing in x. Integrating the
inequality for J gives g(v)D(v) ≥ v∫ᵥ¹(−h′(s))/s ds. Integration by
parts yields

    g(v)(1−D(v)) ≤ g₁ + k(v),     k(v) = v∫ᵥ¹ h(s)/s² ds ≤ h(v).

Differentiating (xq)² gives 2x g²(1−D). With H = ∫ₓ¹ h, it follows that

    G²V ≤ ∫ₓ¹ 2v(g₁+h)(g₁+k)dv
         ≤ (1−x²)g₁² + 2(1+x)g₁H + H² ≤ 2GI−I².

For the cross term use ∫ₓ¹ vh ≤ (1+x)H/2 by opposite ordering.
For the product use vk(v) ≤ ∫ᵥ¹h. For the last inequality multiply
the difference by 1−x to obtain 2I((1−x)G−I) + 2xH² ≥ 0 since g is
nonincreasing. [Lean](Bounds.lean) checks this algebra and the final
squeeze. Equality at x=u forces H=0, hence constant g on the annulus.
Equality in the integral then gives D=0 throughout by continuity. Since
J is nondecreasing from zero, D=0 through b. The same identity forces
g=1 there, so q²=U²=1−K r² by the equation for D.

The conserved angular momentum divided by energy of the ray equals
a sin α/q(a) = b sin β/q(b). Thus V(u) = Q²(1−(sin β/sin α)²), giving
the upper bound. The null path with that same impact parameter gives

    φ = ∫ᵤ¹ dy / √(Q² cot²α + V(y))
      ≥ θ − asin(u sin θ),      θ = atan(tan α/Q).

The equality expression decreases strictly with Q and inverts to q_open.
This proves the lower bound. A common reading forces equality at x=u.

**Two launches can replace B's incidence measurement.** Keep a and b
fixed and suppose two different positive t = tan²α give the same
q_open = q₀ and both satisfy t(1−u²) ≤ 2q₀². Put w = 1−y².
The difference between the actual and trial φ/tan α is the integral of

    (Q²+tV)^(−1/2) − (q₀²+tw)^(−1/2).

If Q > q₀ this integrand increases strictly in t for y<1. For V≤0
differentiate directly. For V>0 use V≤w and the fact that
z/(q₀²+tz)^(3/2) increases on [0,w] under the stated bound. The
integral cannot vanish twice. Thus Q=q₀ and one matching opening forces
V=w everywhere. Both launches may be strictly oblique.

## What the Level 202 detector reports

The [commissioned electric trials](../sky_angles/measure.py) compare
positive, reversed and parked launches on the protected survey of
release `20261203-electric-seams-v1`. The [receipt](record.json) binds
both manifest digests, the survey and the stepper. Rims collect six
signed first changes, using equal gains and 60° axes. Ordered faces
1 and 2 include observer 0. The following pair was selected after
examining the survey. All directions in it have positive response delay.

| O | A | B | α | φ | β | Inferred q(a)² | Allowing about 1° per angle |
|---|---|---|---:|---:|---:|---:|---:|
| 2 | 47 | 50 | 88.677° | 23.413° | 60° | 0.688–0.689 | 0.559–0.851 |
| 2 | 47 | 89 | 88.677° | 23.413° | 16.102° | 0.178–0.179 | 0.157–0.203 |

Even before assuming constant curvature, identical α fixes the same
impact parameter for the same A. The accumulated opening increases
strictly with outer radius on this outward branch, so identical φ forces
the same b and β. The disagreement excludes this interpretation of the
first changes. Each rim is an extended detector. In particular a first
change in one sector need not resolve the direction of direct light.

The last two columns test a necessary consequence **assuming** the
positive constant-curvature branch. Eliminating u from the two equalities
gives q(a) = sin φ sin α/(cos β−cos φ cos α). On α > φ + β this decreases
with α and increases with φ and β by differentiation. The code checks
both extremes for errors up to atan(√3/99) independently in each angle,
using integer rotations and rational comparisons of squared cosines.
This is a sensitivity test. No physical directional accuracy is assigned.

Among 2,652 mutually visible triples of 60 protected hexagons, 222 ordered
choices give α > φ + β with acute positive α, φ, β. Eighteen have O on
a face containing observer 0. All 222 imply q(a)² < 0.992 on that
interpretation. None returns the predicted 1−1/W for a unit loop, even
allowing u to vary. There is no independently calibrated proper u here.
The actual observer comparison remains open for other direction readers.

From the repository root run `python3 -m unittest model.candidate_laws.reciprocal_seam.openwave.row_28.paired_angles.test_measure`.
This replays the exact survey and checks independent integrations in r
for flat, de Sitter, angular focusing and joint focusing examples. From
`Lean/` run `lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/paired_angles/Bounds.lean`.

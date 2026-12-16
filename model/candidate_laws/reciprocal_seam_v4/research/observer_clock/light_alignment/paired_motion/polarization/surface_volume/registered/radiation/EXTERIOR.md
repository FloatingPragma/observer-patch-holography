# Which late surface readings distinguish a sharp charge line?

**The observed patch and even its static gate cost admit
both outcomes.** Extending one exposed seam into a long
path retains a sharp threshold. Extending every exposed
seam in the same way removes its weight in the limit.
The relevant measurement is the late electric return at
the very seams that carried the lower.

[Delivery](HELD.md) · [Exact chart and paths](exterior.py) ·
[Independent matrices](test_load.py)

## 2a · One observer can measure the response

Keep the [field and charge preparations](HELD.md) of
observer 0 and home 1597151106. Let J = ‖j‖² be one
or two. The gate holders record the active difference
yₖ = jᵀEₖ/3 at successive local field writes, starting
at delivery. Choose a memory factor 0 < z < 1 and form

    v = 9(1−z)²/z,
    R(v) = J − (1−z) Σ_{k≥0} zᵏ yₖ.

The [recurrence](HELD.md) gives the series of Cₖ(x)
as (1−z)/[(1−z)²+xz]. Thus with λ = 9x and μ the
same measure expressed in λ,

    R(v) = ∫ λ/(λ+v) dμ.

No continuous time constant enters. With N consecutive
records and error ε on each y, the absolute error is
at most ε(1−zᴺ) + J √(3/2) zᴺ. Indeed Cₖ equals
cos((k+½)ω)/cos(ω/2), bounded by √(3/2) since x ≤ 4/3.
The [test](test_load.py) compares a 192-write reading
on the extended chart with a direct solve. At v = 1/4
and ε = 10⁻⁸ its allowed error is below 2 × 10⁻⁸.

## What must converge?

Write R(0) for the limit from positive v. The permanent
electric bill is [J−R(0)]/12 per field write. The
probability of no extra oscillator quanta is exp(−N₀)
with

    N₀ = (1/12) ∫_{λ>0} dμ / sin ω,
    sin ω = √λ √(1−λ/36)/3.

The second square root lies between √(2/3) and one.
Consequently the weight is positive exactly when

    ∫₀^∞ [R(0)−R(v)] v^(−3/2) dv < ∞.

To see this, integrate the positive difference for each
λ > 0. Substituting v = λ u² gives π/√λ. The tail
above v = 1 is always finite. A static zero mode contributes
only to the permanent bill. For the limiting measure the
same test applies. At imaginary time τ after removing
the static cost the Laplace transform of the extra energy
is exp[−∫(1−exp(−τω)) dν]. Its limit as τ increases
is the atom at zero by monotone convergence. This step
rules out mistaking a vanishing finite vacuum overlap
for loss of an atom when soft quanta merely collapse
to zero energy.

For the extensions below, bounded finite range and
unchanged neighbourhoods at each fixed radius for
sufficiently long paths give convergence of every
moment and hence weak convergence on the compact
spectral interval. At fixed τ the integrand multiplying
dμ in the full Laplace exponent tends to τ/12 at
zero. This is precisely the static contribution. Thus
the limiting transform used above is the limit of the
finite transforms. These arguments concern the
specified linear field and a Gaussian vacuum, with
each charged packet internally free. A positive atom
at threshold permits sidebands arbitrarily close above it.

## Compute a bound from the actual rim

Let C be oriented face incidence, A the area matrix
and r = Cj. The singular value decomposition gives

    R(v) = rᵀ (CCᵀ+v A)⁻¹ r.

Keep only links with both known faces to form the
interior dual Laplacian L. At the 123 faces let K be
the diagonal counts of exposed seams. Their sum is 148.
Every full extension has the same r on this patch and
zero r elsewhere. The response is the maximum over
potentials u of twice rᵀu minus the network energy and
v times the area-weighted square sum. Dropping every
exterior cost increases that maximum. Setting all
outside potentials to zero gives a lower bound. Let
v decrease to zero. Since r has zero sum and the
interior is connected,

    rᵀ (L+K)⁻¹ r ≤ R(0) ≤ rᵀ L⁺ r.

The [rational calculation](exterior.py) solves Lp = r
with one grounded face and checks every equation. It
also solves with L+K. Shift p to weighted mean zero
on the exposed ends. Define V = pᵀKp. The static bounds
and V are fixed before extrapolating any tail.

| Gate | Static cost per write | V |
| --- | ---: | ---: |
| Addition | .059316–.059738 | .0557761 |
| Withdrawal | .056340–.056673 | .0336844 |
| Both | .119451–.120866 | .1696296 |

V is unchanged by adding a current Cᵀw circulating on
faces strictly inside the patch. This changes r by Lw
and p by w up to a constant. Since w vanishes on the
rim, its centred trace is unchanged. Such rerouting
cannot fix the failure below.

## Two extensions with the same static bill

Use reciprocal linear field networks with positive unit
area along added paths and degree at most six times area.
A path here is a row of faces in the dual graph. Consecutive
faces share one signed seam. At a free end the last face
has one incident seam. These comparison networks satisfy
the field hypotheses used in the test. They have no
proved realization as completed Level 202 tilings.
No release dynamics or geometry in the known patch
changes. All static path potentials are constant at
their attachment value. Thus both families have exactly
R(0) = rᵀ L⁺ r. Both also preserve the electric gate
records through the tested three updates.

* **One long exit.** Terminate each exposed link with
  one face except for one path that grows. Shift the
  static solution to zero at that attachment. Set its
  potential to zero along the long path. This gives
  the maximizing static solution with uniformly bounded
  area-weighted squared norm B. Use it as trial potential
  at v > 0. Then 0 ≤ R(0)−R(v) ≤ Bv. The integral is
  finite, including in the limit.
* **All exits long.** Continue every exposed seam along
  its own path of length m. An interior path node obeys
  (2+v)uᵢ = uᵢ₋₁ + uᵢ₊₁. Set η = 2 asinh(√v/2).
  At the free end uₘ₊₁ = uₘ. The solution proportional
  to cosh((m+½−i)η) draws a current at the attachment
  equal to its potential times
  √(v+v²/4) tanh((m+½)η) − v/2.
  At fixed v the coefficient tends to d = √(v+v²/4)−v/2.

In the second limit put pᵥ = (L+d K+v A)⁻¹ r.
Its differences are bounded by the static variational
bound and connectivity. Summing the equations gives
zero mean with weights d K+v A, hence bounded values.
Every subsequential limit solves Lp = r with K-weighted
mean zero, so pᵥ tends to the chosen p. Therefore

    R(0)−R(v) = pᵀ (d K+v A) pᵥ,
    [R(0)−R(v)]/√v → V.

All three measured V are strictly positive. The integral
diverges logarithmically and there is no atom at threshold.
The finite [path computation](exterior.py) evaluates
lengths 256 through 131072 by eliminating the path nodes.
At the last scale the three scaled differences are within
.001 of V. The limit proof takes length to infinity first.

The code also checks paths joining a reflected copy of
the original sheet. Equal and opposite endpoint potentials
give the same admittance formula with tanh(mη/2) and
coth(mη/2) respectively. A drive on just the first copy
averages the two responses. Direct finite matrices check
both reductions. Run `radiation.exterior` using the
[parent commands](../README.md).

The decisive missing input for the persistent gate is the
actual long-range return or a structural bound on that
return for the intended observer surface. Short stop
agreement, charge conservation and a nonzero free charge
gap are consistent with either outcome. This test makes
no inference about stability against all interactions.

The [closed-sphere calculation](surface/SPHERE.md) bounds
the mean over potential links. The [fixed-gate test](surface/LINE.md)
compares thermal and vacuum responses under two specified
extensions of the signed patch.

# Does an unchanged optical speed hide expansion?

**Three links on one launch distinguish a common dilation from a clock
change** under a fixed-normalization, minimally coupled surface scalar.
The first two field writes give equal inferred durations and equal mean
inverse squared scales. This excludes strictly increasing comoving scale
through those writes under that interpretation. Allow a changing field
normalization and arbitrary common dilation becomes invisible.

[Electric readings](surface_scale.json) · [Inference](surface_scale.py) ·
[Checks and controls](test_surface_scale.py)

## 2a · Same observers at successive writes

Use the [balanced launch](../row_26/balanced_signal.md) at t=u=0,
colour 2 at B, on the [BK patch](../row_27/field_clock.md). The
archived Level 202 r3000 contacts come from `20261203-electric-seams-v1`,
shot 0, seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Fresh simulated copies start with zero magnetic flux. GA, CD and EH
exchange, hold their stocks during three free field writes and reverse.
All six transfers retain their zero summed face cost. On each observer's
matched field clock, 0 is just after the outward exchanges.

Follow the six oriented links A→G→X→Y→K→B→A, owners 159717 followed
by 7764, 7767, 7765, 7786, 7787, 7784 respectively. Record each signed
electric increment Dᵢ on write i, and the sums of oriented electric
readings around the centre face C and the opposite face F of each link
just **before** it. Use consistent zeros and a common stable gain. All
faces needed through the third update lie within three rings of C.

Allow the [surface action](../row_26/crossing_action.md) to have a
different inverse kinetic coefficient μᵢ and spatial coefficient λᵢ
at each write. Use one scalar, uniform coefficients on this patch,
fixed incidence and unknown positive, time-independent inverse weights
β per neighbouring face. Set the centre weight to one. With b the
integrated magnetic momentum, the assumed equations are

    b′ = b − λᵢ curl E,        Dᵢ = μᵢ (b′centre − β b′opposite).

Write Γᵢ=μᵢλᵢ, ρ=μ₂/μ₁ and r=Γ₂/Γ₁. Subscripts on C and F below
give the write they feed. Then D₁=Γ₁(βF₁−C₁) and
D₂=ρD₁+Γ₂(βF₂−C₂). Eliminate β separately at each link.

    D₂ F₁ = ρ D₁ F₁ + r D₁ F₂ + Γ₂(C₁F₂−C₂F₁).

Use XY, BA and YK only. The three rows give **ρ=r=1, Γ₂=1/9**.
No magnetic measurement or face area enters. With XY and BA alone
these local equations also admit ρ=.99, r=7981/7900, Γ₂=7819/71100
with positive weights. That fit misses YK by 3/79. This is a control
on the local equations, without claiming a second full-chart solution.

Infer each remaining β from its first increment. The predicted second
increments on GX and KB are **163/81 and −1**. Both agree. The six
inferred weights in rim order are 1,1,1,½,1,½. With those fixed, XY and
BA suffice to repeat the comparison at the third write. Again both
ratios are one. The other four increments agree. Independent replays
at (2,0) and (0,−2) give the same ratios despite different currents.

## 2b · Conditional expansion test

Take a comoving two-dimensional metric with fixed spatial shape scaled
by a(τ), zero shift, unit propagation speed and constant positive
scalar normalization Z. For this test discretize the canonical scalar
action by integrating each Hamiltonian coefficient over the same
proper interval of length Tᵢ, with the kick preceding the drift.

    λᵢ = Z Tᵢ,              μᵢ = ∫ᵢ dτ/(Z a²),
    T₂/T₁ = r/ρ,            a_eff,2/a_eff,1 = √r/ρ.

Here a_eff is the inverse square root of the time average of 1/a².
This finite prescription is supplied. It does not assume that a
continuous wave follows an exact two-step evolution. Monotonic growth
would strictly increase the effective scale unless constant almost
everywhere. For a(τ)=a₀ exp(Hτ) with H positive,

    H min(T₁,T₂) ≤ log(√r/ρ).

Indeed corresponding fractions of the two successive intervals are
separated by at least the shorter duration. Compare 1/a² pointwise
then average. At absolute errors ≤10⁻⁶ per electric reading in thirds
around the t=u=0 records, interval arithmetic gives |T₂/T₁−1|<.000060
and |log(√r/ρ)|<.000041. These are design tolerances. No absolute time
unit enters.

**Sensitivity.** On the second write alone double both proper duration
and constant scale. Γ stays fixed, but the predicted KB increment
becomes −½. Doubling just the duration gives −2. These are alternative
scalar readings of the same first write. If Z also halves in the first
control, both coefficients return exactly to their original values.
More generally dτ→s dτ, a→s a, Z→Z/s preserves the entire update even
with varying s. A lossy momentum update could also imitate drift in μ.

This is a local test on a surface. Its interpretation requires a stable
field standard, comoving holders and the stated scalar action. A static
station can have constant readings in a spacetime with a horizon.
There is no independent identification of a cosmological clock, a
3+1-dimensional volume or a causal reception boundary for observer 0.
No Level-to-Λ conversion follows from the test.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_28.surface_scale`
from the repository root.

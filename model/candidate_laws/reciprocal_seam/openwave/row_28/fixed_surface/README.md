# A clocked volume test for the whole horizon

A [local upper bound on two squared lengths](ceiling/README.md) can identify the horizon even if the candidate might be interior. The [colour measurement](../record_ball/area/README.md) gives that bound on a statistical metric.

**One volume and one area would suffice on a static Einstein vacuum with one regular spherical horizon.** No roundness, preferred radial coordinate or assumption of vanishing Weyl curvature is required. Normalize the static time by a clock where the stationary lapse is greatest. Let V be the proper four-volume swept by the entire static region per unit of that clock's proper duration, using light-distance units. Let A be the proper area of the horizon. Then

    36π V² ≥ A³.

Equality forces ΛA = 12π and locally de Sitter geometry. Even an upper bound at this threshold is enough. A reflection fixing the horizon or a thermal determination of its surface gravity alone would leave an ambiguity.

[Scalar implications in Lean](Volume.lean) · [Geometry controls and electric replay](read.py) · [Readings](record.json) · [Checks](test_strip.py)

## What observers would have to compare

Use the [common vacuum stress reference](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L124-L154). Assume a four-dimensional static effective region with metric −N²dt² + h, Ric₄ = Λg. The spatial section M is smooth, connected and compact with one boundary Σ topologically a two-sphere. N is smooth, positive inside, zero on Σ with nonzero normal derivative, and max N = 1. Take a stationary observer 0 at a maximum. The static region and horizon must be identified for that same observer. There are no excised matter surfaces, interior sources or further ends.

Stationary surveyors can compare their own clock intervals against two successive identified signals from observer 0 travelling on the same stationary route. That ratio is N. Multiply each proper spatial volume by its own N and sum over the spatial region to obtain V = ∫ N dvolₕ. Equivalently take the four-volume between any reference cross-section and its static translate, divided by the translation duration at observer 0. One finite duration suffices. A finite survey needs a bound on the unsampled volume, including the tail near the horizon. A causal diamond between the clock stamps omits part of this strip. A [diamond volume](../volume_readout/README.md) cannot simply replace it.

## The rigidity argument

Let Ric denote the spatial Ricci tensor. For a static metric the only extra connection terms are Γᵗₜᵢ = ∂ᵢN/N and Γⁱₜₜ = N∇ⁱN. Thus Ric₄,tt = NΔN and the spatial components of Ric₄ are Ric − Hess N/N. Consequently

    ΔN = −ΛN,      Hess N = N(Ric − Λ h),      Scal = 2Λ.

On the boundary Hess N vanishes by smoothness. The tangential equation gives a totally geodesic surface. The mixed equation makes κ = |∇N| constant along it. With outward normal ν, ∇N = −κν there. Integration gives ΛV = κA, in particular Λ > 0.

Set E = Ric − (2Λ/3)h and F = |∇N|² + ΛN²/3. E is trace-free with zero divergence by the contracted Bianchi identity. Differentiating F gives two identities

    ∇F = 2N E(∇N, ·),      div(2E(∇N, ·)) = 2N |E|².

On the boundary the Gauss equation for its intrinsic Gaussian curvature K gives K = Λ − Ric(ν,ν). Integrate the second identity, using ∫ K dA = 4π. This yields

    ∫ N|E|² dvolₕ = κ(4π − ΛA/3) ≥ 0.

Hence ΛA ≤ 12π. In the interior div(N⁻¹∇F) ≥ 0. The maximum principle gives F ≤ κ². For example, any positive part above κ² + ε has compact support away from the boundary. Test the divergence against it to obtain zero weighted squared gradient there, and let ε decrease to zero. At a maximum of N this implies Λ ≤ 3κ².

Combining with the flux identity gives A² ≤ 3Λ V². Multiplication by A and the integrated curvature bound prove the stated inequality. Conversely 36π V² ≤ A³ forces ΛA ≥ 12π. Equality makes E vanish everywhere, since N is positive in the interior. In three dimensions Ric = (2Λ/3)h implies sectional curvature Λ/3. The remaining spacetime sectional curvatures follow from Hess N = −(Λ/3)Nh and the static connection. This proves local constant curvature. It identifies the [fixed-area prediction](../static_cap/README.md) if A also equals the calibrated Level 202 area. It does not establish that last identification independently.

The global test even permits a stationary clock whose location relative to the maximum is unknown. If its lapse is q ≤ 1 in the above normalization, the observed volume per unit of its own duration is V/q ≥ V. An upper bound at the same threshold forces q = 1 as well as rigidity. The local optical radius estimate below uses the maximum normalization explicitly.

The result is quantitative. With R = 36π V²/A³ one gets 1/R ≤ ΛA/(12π) ≤ 1. Lean verifies the scalar elimination and the local bound below. The differential geometry, integration and maximum argument are given here.

### A control with the same reflection, area and surface gravity

In units with horizon radius one, use spatial metric du² + r(u)² dΩ² and N = cos u.

* A round hemisphere has r = sin u for 0 ≤ u ≤ π/2, Λ = 3 and V = 4π/3.
* The product solution has r = 1, −π/2 ≤ u ≤ π/2 and Λ = 1. Identify (u,n) with (−u,−n) for n on the unit sphere. This fixed-point-free isometry preserves N and exchanges the two boundaries, giving one spherical horizon. The middle orbit is a projective plane. The volume is half that of the double, V = 4π.

Both have A = 4π and κ = 1. The spatial metric extends evenly through the boundary with the lapse extended oddly, so the boundary is fixed by a spatial reflection in the double. The second example fails the volume test by a factor nine in R. The code checks the radial and angular static equations, flux and integrals exactly. A separate regular-centre or topology hypothesis could also exclude this particular quotient.

## A necessary local comparison

Suppose a fraction p of V lies at optical distances at most u from observer 0. Then

    u⁶ ≥ p² (A/(4π))³.

For the proof, shoot the past or future light cone of observer 0, normalizing the affine parameter λ to unit frequency there. Stationary energy conservation gives dλ = N² du along each optical ray. Thus λ ≤ u. Before the cut of a minimizing ray let j² be the proper transverse area per unit launch solid angle. Here j(0) = 0 and j′(0) = 1. The [twist-free optical equation](../vacuum_source/pencils/README.md#why-the-comparison-works) gives j″ ≤ 0 because Ric₄(k,k) = 0 for a null tangent k. Hence j ≤ λ. On the cone at fixed optical distance the static time is constant, so its transverse area is the proper spatial shell area. The radial proper line element is N du. The contribution to V is therefore N² j² du dΩ ≤ u² du dΩ. Integrate to the requested distance along minimizing rays, truncating at each cut. This uses the ordinary geodesic polar integration formula for the smooth optical metric N⁻²h, ignoring its measure-zero cut locus. It gives pV ≤ 4πu³/3. Combine with the global lower bound.

### What the Level 202 receiver resolves

Use the unit weight loop identified by the [one-transfer reading](../integral_area/README.md). Observer 0 (1597151118) and 1597151119 compare a booked charge transfer with parking. Normalize the signed change by its launch sign. On separate copies reverse the roles of the calling port and each of the other five ports of that loop. All five give the same transfer coefficients in both directions after one free c3 comparison. The three with four distinct endpoints give 1/9, −1/9 and 2/15. Each return uses only the two surveyed faces on the launching seam. The replay uses independent spectator preparations and pins both release manifests. These are simulated comparisons. They time two separate directions, with no claim of an autonomous reply.

Test a proposed identification in which this whole loop contributes its **area share** also as a share of the clocked volume within one light tick of observer 0. The chart weight is one, or 2/n of the total for n = 20 × 4²⁰² supplied owners. Take the proposed area A = n × 1.6309682414 Planck areas and a proper central tick of one Planck time. For p = 2/n the minimum allowed radius from the inequality lies between **1.39044 × 10²⁰ and 1.39046 × 10²⁰ Planck lengths**. Even a share 1/n requires more than 10²⁰. Changing the single common gain of a volume counter has no effect on this fraction. The check uses rational sixth powers and 333/106 < π < 355/113.

This rules out the joint local assignment. A prompt signal between rim ports does not place all the volume represented by the loop near the receiver. A much smaller local volume fraction, for example 1/n², passes the inequality at one tick. An extended bulk contribution can also evade the local test. Neither volume assignment is a declaration of the law. The new positive requirement is an independently calibrated upper bound for the whole strip on the same static domain, with A established separately. The electrical records do not supply it.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/fixed_surface
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.fixed_surface.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Volume.lean")
~~~

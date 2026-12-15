# Fifteen contacts and a prediction for the sixteenth

**A change in the ordering of detector readings can look like a change of light paths.** Two independent pairs on v4 reproduce such a false positive. A resolved mismatch on the last actual arrival after matching the first fifteen would exclude a common conformally flat chart, including de Sitter, regardless of clock scale. The compact source gives a definite sign for that test under the spherical vacuum hypotheses.

[Calculations](four_signals.py) · [Observer rates and predictions](four_signals.json) · [Independent checks](test_four_signals.py) · [Four finite identities](FourSignals.lean) · [Two physical stations](pulse_window.md)

## An exact test and its limits

[Nenashev and Baranovskii](https://arxiv.org/abs/2302.12209) show that for two sets of four distinct events in flat four-dimensional spacetime, fifteen null cross-pairs require the last one too. The local implication carries through conformal changes. Use a common sufficiently small chart with unique direct paths. A pair on a light front is a stronger observation than an order relation or a link with no recorded intermediate event.

Use coordinates (m,x,y,z), with signed offsets about O=C(1,0,R,0), R=3/8 and C=.5/√(1−R²). Multiply all offsets by Cε. Write γ=5/4, b=3/4.

    A,B = ∓(1,0,0,0)            E,F = ±(0,0,1,0)
    C₁,D = ∓(γ,b,0,0)           G,H = ±(0,0,0,1).

All sixteen cross-pairs are null. In the increasing-m convention A and C₁ send to each relay, and each relay sends to B and D. Use matched emissions and receptions with a single identified relay event, or bound and subtract processing delays. For fixed relays a point null to E,F,G is null to H by adding the first two squared interval equations and subtracting the third.

## What two actual detector pairs can distinguish

On Level 202 group 4077605815, radius 13952, release `20261203-electric-seams-v1`, use the [calibrated signs](../row_28/pair_chart.md). The receipt records the manifest digest and homes. These are simulated fresh launches with one terminal choice per copy. Each coordinate tuple is a **preparation**. For each field sector 0 and −1 prepare a block (mI+r·σ)/2 and put the unused probability in the uniform slot. Use equal priors. The [complete response order](../row_28/history_cone.md) puts a comparison on its boundary if the lesser of Δm−|Δr| in the two sectors is zero, with time difference oriented as above. This follows from the positive matrix inequalities on the calibrated coordinates.

Take ε=1/32. Keep every launch except D fixed. With d=1/8 replace D's offset in the two sectors by

    (√(γ²+2d²+2d), b, ±d, −d).

For the four incoming comparisons at D the squared time excesses in centred units are 2(d±d), 2(d∓d), 0, 4d. All first fifteen comparisons lie on the joint boundary. H to D is strictly inside **both** sectors. For the common launch with d=0 all sixteen are on the boundary. After shuffling the field assignment while preserving the mean launch, every comparison at D is strictly inside. The first twelve stay unchanged.

Pairs 02 and 45 independently invert eight sign frequencies for each preparation and predict four other rates at 24. Both find a final gap .00334816 on the correlated launch. The extra 24 readings agree to within 10⁻¹² in the simulation. With exact pilot matrices W, an absolute sign-rate error e costs at most 4(1+√3)‖W⁻¹‖∞ e in a gap. The larger measured gain is below 2,800. The exact zeros follow from the preparations. No noisy measurement is treated as proving equality. The correlations were deliberately prepared. They show how a boundary pattern can arise without any recorded physical light contacts.

## Why adding finitely many such charts cannot give vacuum tides

Suppose at every point of a smooth four-dimensional domain the physical tangent cone is a single Lorentzian future cone. Suppose also that it equals the intersection of finitely many constraints dKⱼ(V) positive semidefinite, with smooth two-by-two Hermitian matrix readings Kⱼ of the events. Then **the Weyl tensor vanishes throughout the domain**.

1. At a point ignore zero differentials. Each null direction must activate at least one boundary constraint. Otherwise every nontrivial inequality is strict on a neighbourhood of the direction. If the determinant quadratic of a differential vanishes identically, its image lies in a null line by polarization and the Lorentz signature. Its cone constraint is a half-space, whose bounding plane covers no open patch of the normalized null directions.
2. On the unit sky a finite closed cover has a member with interior. Thus some nonzero determinant quadratic vanishes on a patch of (1,n), |n|=1. By analyticity on the sphere it vanishes on that whole sky. Comparing opposite n and then axes and bisectors gives a multiple of the Lorentz form. It is nondegenerate, hence the corresponding differential is invertible.
3. In local coordinates take the closed sets where a given pullback has zero trace-free part relative to the metric and the absolute Jacobian determinant is at least 1/k for positive integer k. These countably many sets cover the domain. By the Baire theorem the union of their interiors is dense. On each interior the reading itself gives local flat coordinates up to a conformal factor. Continuity of Weyl gives the result everywhere.

This excludes that particular identification of light fronts with smooth response differences for an exterior with nonzero tides. De Sitter itself passes. The argument does not apply to an independent transport rule for comparing increments that are not differentials of common coordinates. A finite list of preparations alone also cannot establish its hypotheses.

## The distinct test with light

Assume the [compact source and spherical vacuum exterior](../row_26/shell_readout.md) with unit horizon and small mass coefficient μ. Use a chart in which the spatial part is isotropic,

    ds²=m⁻²[−l²dm²+(1+α)⁴ d𝐫²],    w=|𝐫|/m,   α=μ/(2w),   l=(1−α)/(1+α).

Indeed with areal radius x=w(1+α)² and u=log(2m) the radial metric is −Fdu²+2x du dx/l+dx²/l², F=l²−x²=1−2μ/x−x². Completing the square gives the static form since x/(lF) depends only on x. Every blank chord fits the [empty window](pulse_window.md) for ε=1/16,1/32,1/64. The bounds are 1−γε≤m/C≤1+γε and R−ε≤|𝐫|/C≤R+ε. They have strict margins for small smooth variations.

For each leg let L be the blank spatial chord length. Increasing m along the ray, dm/dlength=1+2μm/|𝐫| to first order. The first change of Euclidean length due solely to path bending vanishes at the straight chord. In squared interval units the arrival delay slope at fixed endpoints is therefore

    Uᵢⱼ=4L² ∫₀¹ m(t)/|𝐫(t)| dt,

where t interpolates the blank endpoints. Give each set weights (+1,+1,−1,−1) in the listed order. Form W by summing the U with the products of these weights. Each weighted sum of positions and each sum of weights vanishes. Expanding the sixteen intervals shows that all first-order displacements of the eight common events cancel. Conformal rescalings preserve the fronts. The [exact rational Jacobian check](test_four_signals.py) has rank 15 for the first fifteen constraints, so these contacts can be maintained locally by moving the events, leaving residual W on H to D. This assumes independent control of the required placements. Equivalently use all sixteen residuals with calibrated weights.

For a receiver at D instantaneously at rest in these spatial coordinates, the proper arrival slope is W/(2γCε m_D). At ε=1/32 it is **−.0010015413 per μ**. The last signal is early relative to the fifteen matched contacts. With the [paired balance](../row_26/shell_readout.md), η times the arrival slope per drive is −.00355601 wide or −.00711203 narrow. These are conditional predictions. If each leg's coordinate delay slope has error ≤e, the error after summing and converting is ≤25.70e at this size, before uncertainties in the blank placements, calibration and source.

**Sign check.** Let t run from a tip to a relay. Put A=R²+ε²t², B=2Rεt and f(z)=z⁻¹ᐟ². Define D(p)=f(A+p+B)+f(A+p−B)−2f(A+p). Pairing opposite tips gives

    W=8C²ε²∫₀¹ [D(0)−γ²D(b²ε²(1−t)²)] dt.

D is a triangular integral of f″. Thus D(p)≥[1+p/(R−ε)²]⁻⁵ᐟ² D(0). For the largest ε the bracket is at most 1.0225, and D(0)>0 except at t=0. Hence W<0 for all three sizes. Rotating the radial axis into x exchanges equivalent y and z directions and gives zero exactly.

No common light paths, gravitational coupling or source-dependent curvature have been obtained from the sign records. For a mean free-release test requiring fewer comparisons see [OW-26](../row_26/release_count.md). Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.four_signals` and the linked tests from the repository root.

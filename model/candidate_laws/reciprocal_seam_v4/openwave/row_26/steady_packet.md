# Can a positive Maxwell source look stationary?

**Yes, over a finite interval.** Two receivers can see the same constant positive energy density, isotropic pressure and zero energy flux throughout their shared test region. One later magnetic reading distinguishes two releases with identical early readings and an eightfold difference in total energy. A bound on the time spent in a ball excludes a permanently localized source in this class. It also gives a way to test what additional stress a material excitation would need.

[Predicted hits](steady_packet.json) · [Calculation](steady_packet.py) · [Independent checks](test_steady_packet.py) · [One-sided and integrated bounds in Lean](SteadyBounds.lean) · [Bounded phase detector](sky_pair.md) · [First curvature comparison](first_curvature.md)

## 2a · Two local clocks and a held reading

Use the [limiting free Maxwell comparison](sky_pair.md) in three spatial dimensions, c=ℏ=1. As in `thm:sky-maxwell`, require two calibrated transverse currents at each bearing, a refining positive solid-angle quadrature, the ordered vacuum covariance and agreement on overlapping tests. C marks an event at the origin. D is at rest one light-time away along +x. Supply synchronized clocks, axes, all required calibrated bearings and delay strips for their local field tests, the common vacuum and the coherent pulse preparation. Their readings refer to their own marked times in this common flat reference. This is an effective-field calculation. Delivery by finite v4 records remains open.

On each fresh trial choose a signed electric axis e uniformly from ±x, ±y, ±z. Keep all outcomes. Use a coherent displacement whose classical magnetic field at time zero vanishes and whose electric field is

    E₀(x) = (A/2) curl [g(r) e × x],      r=|x|.
    g=1 on r≤2,      g=0 on r≥4,
    g=1−10u³+15u⁴−6u⁵ between them,      u=(r−2)/2.

Take 0<A<2, nominally one. A separate arm uses g(r/2) with the same A. Both have compact divergence-free data and evolve without currents, walls or a sustaining drive. They have finite one-particle norm. In momentum space the field has finite squared integral, and the additional factor 1/|k| near zero is integrable for the bounded Fourier amplitudes. The ideal pulse requires access beyond a fixed frequency band.

At both sites test one component on a copy with the [quartic window](sky_pair.md) of half-width 1/2 and λ=π/5. The vacuum factor is exp(−1). If the classical window average for +y is Aq, for −y it is −Aq and for the four orthogonal choices zero, the unconditional real phase hit has probability

    P(q) = [1+(2+cos(λAq))/(3 exp(1))]/2.

| Receiver, component and time | q for the first release | Hit at A=1 | Hit at double radius |
|---|---:|---:|---:|
| C, electric y at 0 | 1 | .672230 | .672230 |
| D, magnetic z at 2 | 1148723/630784 | .647994 | .683940 |
| C, electric y at 3 | −927/256 | .582921 | .672230 |

Use the blank and the first reading to determine A on the specified branch. With .0001 absolute error per hit, the blank-minus-pulse difference at the nominal A excludes both endpoints .99 and 1.01 and everything beyond. A .01 error in A changes either forecast by less than .0014 by the cosine derivative. The held D difference exceeds .035. A blank returns .683940. The first release predicts that value for both components at time six, and the larger at twelve. The real pointer alone is blind to the sign of q.

### What produces the hits?

For n=x/r the initial electric field divided by A is

    (g+rg′/2)e − (rg′/2)(e·n)n.

The total energy is πA² ∫r⁴g′² dr/3 = 20480πA²/1001, by angular integration and one integration by parts. Doubling the scale multiplies this energy by eight. Throughout |t|+r<2 the solution is E=Ae and B=0 by finite propagation. The vacuum-subtracted average stress has energy density A²/2, each diagonal pressure A²/6, no shear and zero flux. Independent electric and magnetic components on fresh copies check the early comparison under the specified axis mixture. The larger preparation gives the same readings throughout this domain.

For a check outside the plateau use spherical means Mₜ over the initial data a distance t from the receiver, t>0. The three-dimensional wave solution gives E=∂ₜ(tMₜE₀) and B=−tMₜ curl E₀. At C the electric component for +y divided by A is g+5tg′/3+t²g″/3 evaluated at t. At D the magnetic component for +y divided by A is

    −¼ ∫_{|1−t|}^{1+t} (1+r²−t²)(2g′+rg″/2) dr.

Here the cosine of the sampled radius to +x is (1+r²−t²)/(2r). Azimuthal averaging eliminates the other two unsigned axes for this component. Averaging these formulas in the detector window gives the table. Once the sampling sphere misses the support, the field vanishes. The [test](test_steady_packet.py) integrates independently over angle for D and differentiates the window instead of the field at C.

## 2b · A right derivative suffices for a curvature lower bound

Launch the six-way mixture with probability p, otherwise vacuum. Keep this dial external to the field algebra. The stress slope at p=0 from the right is positive even though each signed field mean vanishes. This differs from varying a coherent amplitude through zero, which has zero energy derivative. On every ball at time zero of radius ℓ<2 the slope is constant. Under the same [conformal ball hypotheses](first_curvature.md), with no extra centre term, its modular slope is exactly

    k = 2π Cℓ A²/2,      Cℓ=4πℓ⁴/15.

For a finite faithful reference ρ₀ and regional pulse ensemble ρ₁, put ρₚ=(1−p)ρ₀+pρ₁. Expanding the traces in relative entropy gives

    pD(ρ₁‖ρ₀) = D(ρₚ‖ρ₀) + (1−p)D(ρ₀‖ρₚ) + pD(ρ₁‖ρₚ).

Dividing by p and using nonnegativity and continuity shows D(ρₚ‖ρ₀)/p→0. Thus the right entropy derivative equals the modular slope. For an infinite algebra this step requires the identity, finite D(ρ₁‖ρ₀) and lower semicontinuity, or controlled regulator errors. The tagged mixture's classical lottery entropy is outside this comparison.

At fixed proper volume a saturated ceiling on S+η Area gives **s+ηa≤0** on an admitted right variation. Equality would need more. For η>0, actual bulk entropy slope s and area slope a, the [one-sided proof](SteadyBounds.lean) uses only the upper inequality. With s≥k−e_b, s+ηa≤e_s and |a+Cℓ G|≤e_a it gives η Cℓ G≥k−e_b−e_s−ηe_a. The region, its volume adjustment, calibrated capacity response, regional algebra and errors must all refer to this pulse and vacuum. No such area calibration is inferred from the flat preparation. This simplifies the sign test for a single contraction. It does not prove two-sided stationarity or a full Einstein equation.

## 2a · A finite test for persistent matter

For the following independent test grant a symmetric conserved stress in flat space with nonnegative density u, energy flux j and spatial stress P. Assume |j|≤u, radial pressure Pᵣᵣ≤u, finite constant total energy E>0 and no uncounted forces. These inequalities hold for the classical Maxwell comparisons and their coherent mixtures. The signed vacuum interference in [the pair test](sky_pair.md) has no such guarantee.

Let C compare the energy inside radius R over duration D on its rest clock. Use X=x inside and X=R x/r outside. Put w=min(1,R/r) and τ=tr P−u. Momentum conservation gives

    d/dt ∫ X·j d³x = ∫_{r<R} (u+τ) d³x + ∫_{r>R} w(u−Pᵣᵣ+τ) d³x.

The multiplier is continuous at R. A smooth outer cutoff can be removed for integrable stress on the finite time interval. The moment has magnitude at most RE. Thus if the mean fraction of E inside is α,

    −∫₀ᴰ dt ∫ w τ d³x ≥ (αD−2R)E.

The [integrated bound](SteadyBounds.lean) takes the moment identity and the two endpoint bounds as premises. If the integrated moment identity has absolute error eM and the energy-time inside is at least αDE−eI, subtract eM+eI on the right.

For Maxwell τ=0, so **α≤2R/D**. There is no nonzero permanently stationary energy inside a fixed ball on this domain. For instance 80% retention over four light-crossing radii would require mean weighted negative trace at least .30E. A stationary isolated system with integrable stress has ∫τ d³x=−E by taking R→∞ in the moment identity. Confining walls, an exterior drive or a traceful material source change the comparison.

This test requires energy fractions over elapsed time and a bound on unsurveyed energy. A few endpoint counts or charge tags cannot certify that average. The [three-group repeat](../row_13/tagged_repeat.md) involves paid changes of contacts with no calibrated stress or spatial radius. Applying this inequality there, assigning a resting baryon mass or inferring a stationary source of excess gravity would require those missing identifications.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.steady_packet"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_steady_packet"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SteadyBounds.lean)
~~~

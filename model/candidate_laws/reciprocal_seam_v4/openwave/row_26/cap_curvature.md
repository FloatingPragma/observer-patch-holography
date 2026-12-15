# The same cap weight for curvature and material

**On a round de Sitter reference, the fixed-volume area response measures exactly the same spatial average of curvature that a geometric conformal generator would measure of stress.** This is a first derivative at any interior radius. The geometry calculation allows non-spherical changes. Neither a field equation nor a measured gravitational pull enters it.

[Geometric controls and forecast](cap_curvature.json) · [Calculation](cap_curvature.py) · [Checks](test_cap_curvature.py) · [Three-cap consequence](cap_force.md) · [Finite algebra](CapForce.lean)

## 2a · The comparison to make

At one event on C's clock use matched copies for the regional entropy, the surveyed area and volume and an independent measurement of the same material through motion, work and momentum flux. Specify the same local rest direction, reference, source change, boundary convention and physical region. Each additional radius requires that same comparison. A common clock event can be reconstructed from reciprocal reports if the reconstruction and errors are established. No simultaneous scheduler step is assumed.

The [G2 and G4 premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L269-L286) are separate. The first compares the regional generator with independently measured material stress. The second includes stationarity of entropy plus η times proper area at fixed proper volume. Use one positive area coefficient η. The finite-cap version of G2 below is stronger than the paper's leading small-ball requirement. In particular it assumes a geometric conformal generator with the stated normalization on the actual register. All quantities use c=ℏ=1.

## 2b · Geometric identity at finite radius

Assume C's reference rest slice is totally geodesic in de Sitter space of horizon length L. Write its spatial metric as γ, its unit timelike normal as n, and use the **reference** areal coordinate r. On the interior ball of areal radius a,

    γ = dr²/q(r)² + r² dΩ²,      q(r) = √(1−r²/L²),     0<a<L,
    f(r) = (L²/a)[q(r)−q(a)],    k = 2q(a)/a.

Here k is the outward mean curvature of the rim and dA₀/dV₀ in physical units. Let δGₙₙ be the derivative of the Einstein tensor contracted with the **moving unit normal**, including the change of normalization. Define

    Z(a) = ∫ [q(r)−q(a)]₊ δGₙₙ dV₀.

For a regular differentiable family through this reference, with spatial metric changes at least twice continuously differentiable,

    δA|V = δA − k δV = −∫_{Bₐ} f δGₙₙ dV₀ = −L² Z(a)/a.         (1)

**Proof.** The Gauss constraint identity gives 2Gₙₙ = ℛ + (tr K)² − |K|² with ℛ the spatial scalar curvature and K the extrinsic curvature of the slice. At K=0 it gives 2δGₙₙ=δℛ for arbitrary first-order changes, including those changing K. On the round slice put r=L sin χ. Then q=cos χ, Hess q=−qγ/L² and Ric=2γ/L². Hence

    Hess f − γ Δf − f Ric = k γ,      f|rim = 0,      ∂ν f|rim = −1

for outward unit normal ν. Write h=δγ. Varying the spatial connection gives δΓⁱⱼₖ=(∇ⱼhⁱₖ+∇ₖhⁱⱼ−∇ⁱhⱼₖ)/2. Taking the two traces in the curvature variation gives

    δℛ = ∇ⁱ∇ʲhᵢⱼ − Δ tr h − Ric : h.

Integrate against f twice by parts. The interior term is k∫ tr h dV₀. The boundary term is ∫ (∂ν f)(tr h−h(ν,ν)) dA₀, since f and all its tangential derivatives vanish on the rim. These terms are 2k δV and −2δA for the fixed domain. An arbitrary normal boundary displacement w adds ∫w dA₀ to δV and k∫w dA₀ to δA, which cancel. A radial correction can keep the volume fixed, since its derivative with respect to proper radius is the positive rim area. This proves (1). Physical use requires an admitted adjustable boundary.

**Radial check.** For a spherical slice with radial coefficient 1/F, the spatial curvature at first order gives δGₙₙ=−(r δF)′/r² around F₀=q². At fixed area δV=−2π∫₀ᵃ r²δF/q³ dr. Integration by parts using (1/q)′=r/(L²q³) recovers (1) at a regular centre. In particular

    ∫_{Bₐ} q(r) δGₙₙ dV₀ = −4π a δF(a).

This last equation needs the spherical interpretation. An angularly varying source can have zero average over every concentric ball.

## Match the material and test the errors

Use the [conditional cap stress reading](cap_stress.md) on the **volume-preserving** variation. This requires the generator to give the indicated change of the material on the reference ball, including control of boundary, collar and reference-subtraction terms. Write

    δS|V = 2π ∫ f δTₙₙ dV₀ + ε₂,       δS|V + η δA|V = ε₄.

Equation (1) now requires

    ∫ f (η δGₙₙ − 2π δTₙₙ) dV₀ = ε₂ − ε₄.                     (2)

The absolute error is at most |ε₂|+|ε₄| plus propagated geometry and calibration errors. A strictly positive measured fixed-volume entropy derivative exceeding |ε₄| forces positive Z. At η=1/(4G) the proportionality is 8πG. Nothing here selects η.

If the exact comparison holds for all nested radii on a common source, put H=η δGₙₙ−2π δTₙₙ. Differentiate the integral of (q(r)−q(a))H over the ball. The rim term vanishes, leaving −q′(a)∫_{Bₐ}H dV₀. Since q′(a) is nonzero for interior positive a, a second derivative of the accumulated integral gives zero spherical mean of H there. This proves the local normal component for a continuous spherical perturbation. It leaves angular structure and other tensor components to independent centres and rest directions. A finite list of noisy measurements supports weighted comparisons, with no derivative bound without extra regularity.

## What the existing v4 readings would predict

Use [C's joint BCD sign word](cap_stationarity.md) in the Level 202 seven-holder follow-up on `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Take the two-sided X/7 and Y/7 changes about the supplied half-quiet reference. C counts continuing records including waits. The signs on fresh copies give the fixed-register entropy derivatives (h,0) at five and (h,h) at six, h=ln(5/3)/7.

To interpret these values as **fixed-area** readings δS|A, a separate survey or proof must identify that register on the same perturbed balls. In the [survey's units](cap_stationarity.md#2b--a-fixed-area-route) put D=δV|A/(4πL³), b=dS₀/d[V₀/(4πL³)] for radial changes. The matched entropy derivative in (2) is δS|A−bD. Thus (1) and exact stationarity would give

    Z = 8π L q(a) D,      β = b + 8π η L³ q(a)/a,
    β Z / [8π L q(a)] = δS|A.

For a fixed nonzero β within each stop this predicts a vanishing Y curvature moment at five and equal X and Y moments at six. A zero raw slope by itself cannot supply the absolute gain. Neither a measured Z nor a proper stress integral exists in this receipt. The independent [two-impulse trial](cap_stress.md) uses a different reference, material and level. Its rare-admission slopes are one-sided. They cannot serve as the two-sided fixed-volume path for C.

## Size and controls

For constant δGₙₙ the area deficit per unit change is ∫f dV₀. With x=a/L,

    ∫ f dV₀ = (4π L⁴/x) [x³/3 − q(a)(asin x−xq(a))/2].

This recovers 4πa⁴/15 to leading order. At half the horizon area the exact coefficient is 1.438055 times that flat expression at the same **areal** radius. The limiting ratio as a approaches L from inside is five. Take the first variation at each interior rim before this limit. The fixed-area radial derivative can diverge as 1/q(a). Two-sided comparisons require control of the remainder, for example |t δF| much smaller than q² over the surveyed domain. Setting q(a)=0 in the movable-area procedure would be invalid.

The [checks](test_cap_curvature.py) deform the spatial metric by a conformal factor with a nonconstant quadrupole, independently solve for the shifted rim at the old proper volume, and compare its area derivative with (1). They test a signed radial source change invisible at one radius and visible at a second. A supplied material profile passes (2) on three radii. Reversing its sign or omitting the reference entropy adjustment fails. These are controls of the implication. The paper's [small-region limit and tensor requirements](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5371-L5414) still require independent physical records.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.cap_curvature"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cap_curvature"
~~~

# Can clock recalibration alone supply the missing gravity?

**No for this prepared shear.** If it gravitates with Einstein coupling κ, four directed light readings sampled around a ring must give κ after the weighting below. The [joint source](shear_source.md) has unit curl. Its linear guide response gives zero change of the front. No adjustment of the conformal scale or smooth reassignment of events can reconcile those answers. This excludes their simultaneous physical interpretation. An independent light comparison on the same source could still give the required answer.

[Geometry controls](cone_shear.json) · [Reproduction](cone_shear.py) · [Independent curvature tests](test_cone_shear.py) · [Minimum direction counts](bearing_minimum.md) · [OW-26 plan](../GRAVITY_PLAN.md)

## 2a → 2b · The exact implication to test

Use the [two arms](shear_source.md) on a small common patch. Observers identify the same release and reception events, report their own local clock intervals and compare the directional readings in the same blank chart. Require calibrated local light directions and a short-interval limit. In flat conformal coordinates write the blank metric as A⁻²η, η=diag(−1,1,1,1), A=1 or A=m>0. The second choice is a **supplied** unit de Sitter vacuum, with Λ=3. Use Λ=0 for the flat test. Write H for the signed first variation of A²g at fixed chart labels, keeping A at its blank value.

A short light segment with blank coordinate displacement ℓ n and time ℓ has first-order time change ℓ H(k,k)/2 + o(ℓ), k=(1,n). This follows by varying the null equation at fixed spatial endpoints. Convert actual arrival records only after checking the clocks, endpoints, directional calibration and delays. A varying local clock gain alone is insufficient. The local reconstruction requires a neighbourhood of events. Four bearings do not mean four arrival records.

Test these assumptions together.

1. The selected scalar describes the relevant common source. The signed change in its **covariant** stress is A²S, with S_xz=−y/2 and S_yz=x/2. For A=m this takes the conformally transported improved scalar contrast, with the same background terms subtracted. Stress changes due to varying the vacuum geometry or any other carriers must vanish in this projection or be counted separately.
2. On these preparations the common first variation of E=G+Λg satisfies δE=κ A²S. The [fixed-volume theorem route](../row_26/mean_chord.md) would require κ=2π divided by the independent entropy per unit proper area. Leave κ symbolic throughout. Neither the regional scalar entropy calculation nor the existence of a holographic dictionary supplies the volume and area premise.
3. The same metric determines the observed light front. In particular, consider the hypothesis that the [linear scalar comparison](../row_27/field_front.md) is a regular metric front on this patch with the calibrated labels. The joint sign flip leaves that comparison unchanged on all ordered smooth tests, since its commutators sum over disjoint guides. A nonzero smooth leading coefficient and regular tails then force H(k,k)=0 for all null k, up to chart changes. [Changing an amplitude](shear_reply.md) need not move the front.

**Short proof of incompatibility.** Under premise 3 for that linear comparison, all that remains after a chart change is a conformal perturbation. Write the metric as (A+εh)⁻²η. The blank E vanishes so its first variation is invariant under infinitesimal coordinate changes. For i=x,y direct conformal differentiation gives δE_iz=2∂ᵢ∂z h/A. At constant m,z the vector formed by these entries is a gradient. Its circulation around any closed square is zero. Premises 1 and 2 instead give **4a² κ A²** on the square of half-side a. Even with a spatially varying coupling bounded below by a positive constant the four tangential integrals all have the same sign. The [edge error bound](ShearSource.lean) gives a minimum discrepancy κ A² a/2 on at least one side for constant positive κ.

Thus one cannot rescue this linear identification by waiting for a better absolute clock. The argument requires the exact record equivalence or its controlled limit. A finite noisy failure to see a delay cannot by itself exclude a small coupling. This comparison concerns shear. It assigns no Newtonian mass and tests no static inverse-square profile by itself.

## 2b · A scalar made from the light records alone

Use coordinates m,x,y,z and set F=A′/A. Define

    C_j = ∂x H_jy − ∂y H_jx,       D = H_yy − H_xx,
    L = ∂x δE_yz − ∂y δE_xz.

For i=x,y the off-diagonal variation is the flat linearized Ricci tensor of H minus 2F times the flat connection variation δΓᵐ_iz. Indeed for g=A⁻²ĝ the extra terms in E are 2∇̂∇̂A/A plus a multiple of ĝ. The scalar multiplier is −2□̂A/A + (3|∇̂A|²+Λ)/A², zero at blank. Differentiation gives

    2L = ∂z[−∂m C_m + (∂x²−∂y²)H_xy + ∂x∂y D]
         + (∂m²−∂x²−∂y²)C_z + 2F(∂z C_m−∂m C_z).

The source predicts L=κ A², so any nonnegative compact weight ψ gives ∫ψL / ∫ψ A² = κ. Derivatives can be moved onto ψ. The test uses a region of **local** cone comparisons. Boundary values outside it are unnecessary.

**Four directed bearings at each point.** Choose ψ axisymmetric on an annulus off r=0, with r²=x²+y². Write φ for the unit azimuthal direction. Integrating by parts in Cartesian measure gives ∫ψL = ∫(a H_mφ + b H_zφ + c H_rφ), where

    a = ∂r(∂m∂zψ/2 + F∂zψ),
    b = −∂r[(∂m²−∂r²−∂r/r)ψ/2 + ∂m(Fψ)],
    c = −∂z(∂r²−∂r/r)ψ/2.

Here ∂r/r denotes (1/r)∂r. Neither H nor its sources need be axisymmetric. Take s=√(b²+c²), e=(b e_z+c e_r)/s, choosing e_z if s vanishes. For i,j=±1 preassign nᵢⱼ=i(3/5)e+j(4/5)e_φ. Their directions use only the blank and the chosen window. Let Dᵢ be the difference of H(k,k) between j=+ and −, divided by 4·(4/5). The integrand is

    a(D₊+D₋)/2 + s(D₊−D₋)/(2·3/5).

Each trial may sample just one setting with the corresponding signed weight. The [lower bound](bearing_minimum.md) also covers measurable steering for this window.

**Eight bearings held fixed throughout the chart.** Take the four quarter turns about z of (3/5,0,4/5) and of (9/25,12/25,−4/5). Their eight records separate the six needed components and two nuisance terms, H_mz and a common diagonal combination. The program inverts their rational matrix exactly. With a product window of half-width d in the four flat coordinates, proportional to (1−u²)³ on each normalized interval |u|≤1, the error in the integral ratio from a uniform ε error per H(k,k) is at most 184.159 ε/d³. This sums the absolute derivative weights times the products of the one-dimensional L¹ norms (1,35/16,84/(5√5),273/8) of the window and its first three derivatives after unit normalization.

## Geometry controls and resolution

The replay supplies H_xz=y f and H_yz=−x f, symmetric, other entries zero. Use f=r²/8 in flat space and f=−m⁴/4 in de Sitter. Both are trace-free and divergence-free. Substitution gives the two required δE entries for κ=1. These are sensitivity controls. They do not predict a unique travel time for an arbitrary ray.

For the ring take the product of the same three compact windows in m,r,z of half-width 1/64 about (1/2,1/16,0). Then |m−1/2|+|X| ≤ (1+√26)/64 < .1 throughout. This keeps the entire test inside the common delay plateau of the refined source. Integrate with the cylindrical factor r. The replay adds the coordinate variation generated by ξ_φ=m² z r³, and a nuisance term even in the azimuthal sign which cancels before integration. Ten Gauss nodes per coordinate recover 1 to within 3×10⁻¹¹ for both controls and give less than 3×10⁻¹² in magnitude on the coordinate control alone. An independent test changes the order, amplitude and sign. Exact symbolic checks cover arbitrary smooth metric components.

At one sample the maximum gain on a uniform error is max(|a|,s/(3/5))/(2·4/5). Summing it with the **finite quadrature** gives about 6.10×10⁶ flat and 2.44×10⁷ curved. These values exclude integration error, finite segment length, derivative estimation, identification of the events and detector calibration. A short window is demanding. A proof of the same light response from local records can replace a direct timing measurement.

**Decision for OW-26 and OW-27.** Use this test on an independently calibrated propagation channel before attributing the scalar source to the common geometry. A positive result on this projection would still require a common strength, the static mass profile, free motion and the light comparison appropriate to the rows. Both remain open.

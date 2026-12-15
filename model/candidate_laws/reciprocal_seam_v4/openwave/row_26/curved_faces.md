# Does spatial curvature let the four areas fix the source?

**The ambiguity persists.** For every fixed sectional curvature |K| ≤ .01 in the proposed length units, two preparations have equal tetrahedral volume and four equal corresponding face areas. Both local scores differ by **.0004** between preparations. The required preparations may depend on K. There is no fit to a measured gravitational signal.

[Four reports and flat result](mixed_area.md) · [Reference and entropy](survey_kernel.md) · [Interval proof](curved_faces.py) · [Checks](test_curved_faces.py)

## 2a · Keep the same four sightings

Use the [Level 4 follow-up](mixed_area.json) on 288–291–290–481–483–480, numbered 0…5, release `20261203-electric-seams-v1`, seed 2026120113. Keep the exterior, charges, preparation instrument and four common colour bases. At the visit A on 12 and 34, 481 and 483 report before their turn, 291 and 290 after theirs. Each counts its own continuing records including waits. Keep every outcome. In edge order 12,13,14,23,24,34 take p = 1 − 2 Pr(match). Use the supplied reference and symmetric changes with

    p = (a,b,c,d,b,a),
    (a,b,c,d) ≈ (.08949497,.27795169,.42072747,.07919498).

The [ordered comparison](mixed_area.md) gives the common mean q = a + 2d for 290 before A and 481 after A. Each 27-label distribution is read separately on undisturbed copies. The reference entropy slope on either instrument is β δq, with β ≈ 1.208833245. No joint entropy of the overlapping readings is used.

## 2b · Hold K fixed in a spatial reconstruction

Try squared geodesic lengths s = 1 + p in a three-dimensional Riemannian space of constant curvature K. Use the short, geodesically convex tetrahedron at these four sightings. This is a spatial hypothesis on one set of records. A [ruler for spacetime intervals across successive records](../row_27/order_ruler.md) must pass additional tests.

The repeated sides give two congruent pairs of faces. Call the areas of 124 and 123 respectively A and B, and the volume V. The output map on x = 1 + (a,b,c,d) is

    F_K(x) = (144 V², 16 A², 16 B², q).

The branch below holds all three geometric entries fixed while changing the last.

### A single integral for either sign

Take a vertex as origin. Project geodesics centrally onto its tangent plane, so the simplex becomes straight sided. In tangent coordinates y the inverse is (O+y)/√(1+K|y|²), with O·O = 1/K and O·y = 0 in the spherical or hyperbolic embedding. Differentiation gives the induced metric I/t − K yyᵀ/t² for t = 1+K|y|². Its volume factor in dimension n is t⁻⁽ⁿ⁺¹⁾ᐟ². Use its flat limit at K=0.

Write C(s) = cos(√(Ks)), continued by cosh for K<0, and L(s) = (1−C(s))/K. The Gram matrix W of the n projected edge vectors follows by taking the ambient vertex products. With i,j denoting the two radial sides and ij their opposite side,

    Wᵢⱼ = (Lᵢ + Lⱼ − Lᵢⱼ − K Lᵢ Lⱼ)/(Cᵢ Cⱼ).

Every Cᵢ, the leading minors of W and t throughout the simplex are certified positive. Use uniform barycentric coordinates λ on the standard n-simplex, omitting the origin coordinate. Write Q = λᵀ W λ and h = (n+1)/2. Then

    M = E[(1+K Q)^(−h)],
    4(n! volume)² = 4 det(W) M².

For n=2 this gives each area entry. For n=3 it gives the volume entry. These formulas are analytic at zero for any fixed nondegenerate flat shape. Thus for **each** affine squared ruler giving a nondegenerate flat tetrahedron here, the [nonzero flat Jacobian](mixed_area.md#all-affine-squared-length-calibrations) persists in some curvature neighbourhood by continuity. The explicit bounds below use s=1+p only.

### Exact branch with finite changes

The derivative enclosure uses 0 ≤ Q ≤ max Wᵢᵢ and E[Q] = (sum of all entries of W + tr W)/((n+1)(n+2)). The mean-value theorem puts M in 1 − h K E[Q] T, where T ranges over (1+K Q)^(−h−1). For an edge derivative Q′, use the same expectation formula on W′, and bound Q′ itself by the hull of zero and all entries of W′. Then

    M′ ∈ −h K (E[Q′] + (T−1) hull(Q′)).

Cofactors give the determinant derivative. For 0<s<2 and |Ks|<.05, the seven terms s Σⱼ₌₀⁶ (−Ks)ʲ/(2j+2)! enclose L within 10⁻¹⁶ after adding the tail allowance, likewise for its s derivative. This follows by bounding the omitted terms by twice the first omitted magnitude.

Take P to be the inverse flat Jacobian at the rounded point. For every symmetric reference within .00001 per odd rate there, and |u|≤1/5000, seek F_K(x+u v)−F_K(x) = u e₄. With v centred at P e₄ ≈ (−.18465,−.59388,1.08687,.59233) use radius .12 in every coordinate. Subdivide [−.01,.01] into 200 intervals of width .0001. On the entire shape box x+u v the code bounds

    R = I − P DF_K,     ‖R‖∞ < .2,     ‖R v‖∞ < .12.

Hence v ↦ v − P((F_K(x+u v)−F_K(x))/u − e₄) is a contraction into the box. Indeed its displacement from P e₄ is the average of R v along the segment. At u=0 use the continuous derivative limit. This proves an exact branch through the reference including both endpoints. As a separate numerical control, the tests differentiate the dihedral angles at K=±.001 and ±.01 and check the Schläfli formula 2K δV = Σ edge length × δ(interior angle) and the triangular angular excess against the interval derivatives.

## 2a · What distinguishes the preparations

Use the [odd and even pair replacements](mixed_area.md) on the uniform reserve, undoing the 12 turn on the changed stock before release. The certified box costs less than .0019 of an available share above .0025. The entropy conclusions apply at the actual survey reference. The six squared odd changes sum to less than 1.28×10⁻⁷. The centred odd projectors on the interior are orthogonal with squared norm 18. Tracing out one trit costs a factor at most three on the squared matrix norm. Each reference label probability exceeds .0018. Thus the chi-square bound on the relative entropy gives, in nats,

    βu − .000012 ≤ ΔH ≤ βu.

Each sign is resolved at the two endpoints. In particular an arbitrary function only of volume, all four areas and the fixed curvature cannot cancel the nonzero entropy derivative. The missing information is detectable. Edge 14 alone has v₃ > .96, so its raw match probability differs by more than .000192 between endpoints. Absolute error below .000096 per arm distinguishes that contrast. Score separation requires error below 1/30000 per match as in the flat test.

### A finite error floor for this area proposal

Compare the same ordered 27 labels at the same stop across the two endpoint preparations. Choose either triple and keep the setting, unrecorded mixture convention, reference subtraction and K fixed. In this comparison the entropy difference is greater than 2(1.20883)/5000 − .000012 = .000471532 nats. Only the high endpoint needs the relative entropy allowance in this lower bound. For any common area reading A determined by the five fixed geometric numbers, the [two-preparation bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1062-L1089) gives

    max(|s₋ + η A|, |s₊ + η A|) ≥ |s₊ − s₋|/2 > .00023576 nats.

Here s₊ and s₋ are the two label entropies with any one common subtraction. This uses [shared_area_error_floor](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L258-L274) directly and holds for any shared coefficient. If the two areas may differ by ε_A, allow another |η| ε_A / 2 off the floor, plus half the error on the entropy contrast.

This is a finite constraint on a proposed pair of residuals. It does **not** assume that first-order stationarity guarantees small finite residuals. Separately, at the centre of this same two-sided branch the derivative of entropy plus any such area term is β, since the geometric inputs stay constant. A [saturated ceiling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L39-L51) depending only on this volume therefore cannot hold on the whole branch with equality at the reference. Applying either conclusion to gravity would require identifying these four sightings with the [same proper ball and admitted material variations](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L252-L293). This identification remains open.

**One extra shape reading suffices locally.** On the symmetric family with known K the same bound gives an invertible DF_K throughout the box. The tangent (DF_K)⁻¹e₄ is the fixed point of v ↦ P e₄ + R v at each of those shapes, hence has third coordinate above .96. Replacing q by the 14 reading in the output map therefore preserves local invertibility. Along the matched branch the raw 291–483 match falls strictly with q, with inverse gain below 2/.96 when the geometric entries are exact. This conclusion uses the prescribed symmetric changes and supplies no calibration for unconstrained shapes.

### A bearing prediction independent of the tag

Give 290 an independent way to compare the directions to the sightings of 291 and 483 on face 124. The first two holders report after A, the third before A. Use the two short geodesics of that spatial reconstruction. Let θ be their interior angle at 290. **The angle must open as the score increases**, even at fixed area of that face. This is a prediction for a proposed bearing measurement. These data contain no independently calibrated angular detector. Computing the angle again from the same three match frequencies would only check the geometry calculation.

Write A₁, A₂, A₃ for L evaluated on squared lengths 1+a, 1+b, 1+c. The constant curvature cosine rule at 290 gives

    cos θ = (A₁ + A₂ − A₃ − K A₁ A₂) / √[(2A₁−K A₁²)(2A₂−K A₂²)].

Differentiate at fixed K with the tangent (DF_K)⁻¹e₄ from the certified box, without using a tag. Over the entire branch, .394 < cos θ < .408 and **.498 < dθ/dq < .953** radians per score unit. The two endpoints therefore differ by more than .0001992 radians. Absolute angular error below .0000996 radians per arm resolves the sign. For a positive opening Δθ, the score increase lies between Δθ/.953 and Δθ/.498 even without knowing which constant K in the tested interval applies. This requires the same K and fixed geometric entries throughout. As a control the rounded flat endpoints in the [receipt](mixed_area.json) give an opening of .00028962124 radians using just the fixed area and the two adjacent sides.

### An independent prediction for a travelling tag

Prepare another copy of either endpoint before A. Use the [two-contact tag](../row_27/spatial_echo.md) from 483 through 481 to 290. Immediately before A replace 483's colour with a uniformly random one of the twelve basis rays, keeping its charge. This destroys correlations with 483 but preserves the entire marginal on 291,290,481. On separate trials ask 290 to test the chosen ray after A or after the following B. The tag changes the subsequent material. It is never present on copies used to infer the original areas or measure the undisturbed labels.

The first pass is 1/3 after A. After B it is M = 5/12 + d/4. The turn 12 commutes with 34 in A, and the outer turns 01,45 in B commute with the final test at 2. The test sums the twelve effects after replacing 4, then pulls the result to the mixed cut. On all 81 words the effect there is 5I/12 + P₂₃/4. No knowledge of the unused colour of 483 or of the spectator outcomes is required.

Since q = a + 2d, the pass shift divided by u is (1−v₁)/8 > .133 throughout the box. Thus **M₊ − M₋ > .0000532**, even at identical volume and face areas. Absolute pass errors below .0000266 per arm separate the endpoints. The same bound applies to the derivative with geometry fixed. On the symmetric family the tag can replace the 14 reading in the local inversion, with inverse gain below 7.52. This shows that a transmission comparison can resolve what this area prescription discards. It does not identify the pass probability with proper area.

These are conditional predictions from the exact branch. Finite preparation and geometric errors would need their own budget. The readings do not establish the physical region, exclude a response of K itself to the source or test a boundary that also records shape or timing.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_curved_faces"
~~~

# Can several frames remove the unknown curvature term?

**Yes. Three frames cancel both the bulk ambiguity and the rim correction while keeping a nonzero stress prediction.** A fourth can remove a common additive offset too. The coefficients use the same field preparation and the reference geometry alone. Neither area changes nor entropy slopes enter their selection.

[Weights and predictions](rim_free.json) · [Calculation](rim_free.py) · [Independent integration](test_rim_free.py) · [Tilted cap](tilted_cap.md) · [Field profiles](harmonic_stress.md)

## 2a · Freeze the comparison before measuring area

Take the [calibrated five-write trigger and colour signs](harmonic_stress.json) on the field-0 construction, Level 202 group 4077605815 and the separate prepared paths. Keep both arms and subtract minus from plus with the same vacuum subtraction. The reconstructed difference U in the squared field is A³(1+x²−y²). Use the same reference event (m,r)=(1/2,0) and A★=.51380001627 at its centre. The directions, boosts and unit-radius de Sitter interpretation are supplied. The area and entropy comparisons are predictions for fresh copies.

Use rest, X and Y frames with the latter two boosted by speed 3/5 along their respective transverse directions. An optional Z frame has speed 4/5 along the third axis of the calibrated rest tetrad. At areal radius a=1/8 every tip stays inside the pulse domain with delay margin above .0615. Take the same size in each frame and impose proper-volume matching separately for each survey.

Write B for the integral of U on the rim, V for its proper spatial integral inside, q(r)=√(1−r²) and H=3q(a)V/a−B. **V is a field integral.** The actual proper volume of the region is held fixed. For each frame put s=γ²−1, u=(1+s)r², and σ=+1,−1,0,0 for X,Y,rest,Z respectively. The tilted shell formula gives

    B(r) = 4π A★³ r² q(r) / (1−u)² · [1 + σ s A★² r² (1+5u)/(3(1−u)²)],
    B = B(a),             V = ∫₀ᵃ B(r) dr/q(r).

The nested rims belong to one rest slice within each frame. The Z quadrupole integrates to zero by x,y symmetry. Weights satisfy wₓ−wᵧ=1 and annihilate B and V. The four-frame version also annihilates a common offset. Store the [full coefficients](rim_free.json) independently before taking the comparison. The table rounds them.

| Frames | X | Y | Rest | Z | Sum of absolute weights |
|---|---:|---:|---:|---:|---:|
| Three | .472794204 | −.527205796 | .054468098 |  | 1.05447 |
| Four | .598395724 | −.401604276 | −.120584602 | −.076206846 | 1.19680 |

**Existence without numerical inversion.** Start with the half difference X minus Y. Adjust by the half sum and rest. With z=r²/(1−r²), the half-sum shell divided by the rest shell is (1−sz)⁻², strictly increasing. Its ratio at the rim exceeds the corresponding ratio for V, a positive weighted average. Hence the two correction columns are independent.

For zero offset use the half sum minus rest and Z minus rest. Divide their shells by the rest shell. Both become (1−sz)⁻²−1 with different positive s. The faster divided by the slower again increases strictly. In the power series the coefficient ratio at degree j≥1 is (s_fast/s_slow)ʲ. Differentiating the quotient and pairing unlike degrees gives a strictly positive numerator. The same rim versus integral proof applies.

## 2b · What survives

Let T be 2π times the cap integral of the conformal normal stress contrast with weight f=(q(r)−q(a))/a. Take the untagged fair-sign preparations and let Yₛ be the difference of their right entropy derivatives in squared amplitude. The [scalar comparison](current_ball.md) gives Yₛ=T+πB/3. Within the [harmonic potential family](harmonic_stress.md), the added bulk response is 2πc₀H by the [cap identity](coupling_choice.md). Use the scalar edge contribution −2π(1/6+c₀)B, assuming no other boundary terms and a common c₀. Higher wave operators on U vanish throughout the cap and collar.

The conformal T values are opposite for X and Y and zero for rest and Z. Thus with either weight vector

    Σ w Yₛ = Σ w [Yₛ−2π(1/6+c₀)B] = Σ w [T+2πc₀H] = Tₓ
          = −.00000852708401.

The uncorrected half difference of the X,Y entropies alone is **positive**, about .00001798. The other frames reverse that answer. This is a signed contrast across frames. It is neither an entropy of pooled trials nor a positive-energy bound. The [independent check](test_rim_free.py) integrates U on the curved rest slice and the canonical scalar entropy formula over the flat boosted balls.

If generalized entropy is stationary at fixed proper volume on these variations and the same η applies, the weighted **η δArea** is +.00000852708401. That premise is open. A one-sided maximum alone would only bound each derivative separately. The cancellation tests one projected comparison and leaves other stress components, boundary conventions and the physical calibration unresolved. No curvature or mass has been measured.

## Resolution

The 2-norm condition numbers of the weight systems are about 593 and 48,809 after dividing the B and V rows by their rest values. Solving from noisy data could be unstable. With independently fixed weights the cost of an absolute slope error ε per frame is below 1.2ε. An error 10⁻⁶ per measured slope would keep the predicted sign. A rate error must first be propagated through its particular slope estimator.

For example, allow deviations from the calibrated B and V of 10⁻⁸ and 10⁻⁹ per frame, respectively, exact a, and 10⁻⁹ error per weight. The residual in weighted H is bounded by 1.2(10⁻⁸+24·10⁻⁹)+10⁻⁹Σ|H| using the reference entries. For |c₀|≤1 this costs less than 2.57×10⁻⁷ in the bulk. The edge costs less than 9×10⁻⁸ by the same B bound. These are example uncertainty requirements. Exact cancellation for arbitrary c₀ does not give uniform robustness to an unbounded coefficient. Additional errors in the geometry, supports or field identification need their own limits.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.rim_free` from the repository root.

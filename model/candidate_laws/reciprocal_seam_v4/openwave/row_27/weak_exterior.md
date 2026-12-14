# Predicting a clock ratio and a minimum bend from two averages

A radial survey and **two signed integrals** suffice to predict the clock ratio and place a lower bound on the bend of the same outward ray. Pressure can vary sharply and change sign. An integrated absolute error gives the other side of the interval. This conditional reduction requires more spatial survey information than [the boundary test](exterior.md). The example below supplies that survey. No v4 record yet establishes the required exterior or either balance on it.

[Calculation](weak_exterior.py) · [Numbers](weak_exterior.json) · [Independent checks](test_weak_exterior.py)

## Inputs

Use [Inner and Outer](exterior.md#the-records) at area radii R and 2R, the same static spherical geometry, proper clocks, outward tagged null rays and sine of launch angle s = 1/2. Hold out the interval ratio z and the bend B. Independently survey the positive spatial function f = (dr/dℓ)² with x = r/R in [1,2]. This requires proper distances on the static slice and area radii. [Optical times alone](../row_26/volume_mass.md) do not supply this calibration.

Write u = R²G(n,n) for the static direction and w = R²G(d,d) for the boost d = (5n + 4r̂)/3. The [two spherical identities](exterior.md#what-two-directions-give), with zero time-radial flux, imply

    D = log(A/A₁) − ½ log(f/f₁),    D(1) = 0,
    D′ = 9x(w − u)/(32f),           x²u = [x(1−f)]′.

These are exact identities for the assumed smooth reconstruction. To predict the observations use *independent* signed balances from the [matched ball comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1198) or a proved equivalent. Include the stress and support terms, [small-ball errors](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean), survey uncertainty, radial interpolation and quadrature errors. The cosmological term cancels for the difference of equally normalized contractions. Bounds on absolute errors can be integrated against absolute weights. A sparse set of point samples alone gives no such bound.

For any weight H one may even eliminate the rest contraction by integration by parts,

    ∫ H x u/f = ∫ H(1/f−1)/x − [H log f]₁² + ∫ H′ log f.

All integrals without limits run from 1 to 2 in x. Thus only the boosted balance needs a directional measurement when the spatial survey is supplied and the geometric identities apply. In that version include any cosmological term in w. No derivative of a noisy f is needed.

## Prediction

Compute a reference ray using A/A₁ = √(f/f₁), denoting its readings by a subscript 0. Require the reference and actual rays to stay outward without a turn, with the surveyed azimuth identified on the same branch. For q₀ = s√(f/f₁)/x, q = q₀ exp D, both less than one, set

    F(x,D) = q/(x √f √(1−q²)),       Φ = ∫ F(x,D),
    W(x) = ∂ᴅF(x,0) = q₀/(x √f (1−q₀²)^(3/2)),
    H(y) = ∫ᵧ² W(x) dx.

Use the two weights 1 and H on the signed directional difference above,

    m₀ = ∫ D′,      m₁ = ∫ H D′ = ∫ W D.

Then

    z = z₀ exp m₀,     z₀ = √(f₂/f₁),
    B ≥ B₀ + m₁ + asin(sz/2) − asin(sz₀/2).

Indeed B = Φ + asin(sz/2) − asin s. The tangent inequality for F gives the bound since

    ∂ᴅ²F = q(1+2q²)/(x √f (1−q²)^(5/2)) > 0.

Equality requires D identically zero. For the bend lower bound alone even **one** weight H + c suffices. The terminal arcsine is convex in m₀, with slope c = (sz₀/2)/√(1−(sz₀/2)²) at zero. Therefore B ≥ B₀ + ∫(H+c)D′. Two independent moments retain the clock prediction.

An optional integrated bound ∫|D′| ≤ τ implies |D| ≤ τ. If q₀ exp τ < 1 throughout, it also ensures no turn. Add at most τ² sup ∂ᴅ²F/2 to the two-moment lower expression for an upper bound, taking the supremum over the interval and |D| ≤ τ.

## Scale and controls

For an exact illustrative spatial survey f = 1−.01/x and |m₀|, |m₁| ≤ .00001, the outward rounded calculation gives

* z in [1.0025120467, 1.0025320984],
* B ≥ .0020310753 radian,
* B ≤ .0020853557 radian if in addition τ = .0001.

The [rational reference bounds](exterior.py) apply only to D = 0. For the drift use 1−ε ≤ exp m₀ ≤ 1/(1−ε) for ε = .00001. The terminal sine stays below .3 so the arcsine slope in m₀ stays below 1/3. With the extra variation budget q ≤ .51 since q₀ decreases from .5. The script verifies ∂ᴅ²F < 2 by squaring.

To see what the averages miss, keep that same spatial survey and put

    t = x−1,     W D = t³(1−t)³ [a + b(2t−1)].

All three controls have the same z and the same terminal bearing. They give m₁ = a/140 exactly. They stay outward since W ≥ 1/8, t³(1−t)³ ≤ 1/64 and t³(1−t)³|2t−1| ≤ (3/14)³/√7 < 1/250. The numbers below are numerical quadratures checked also by integrating the local bending formula.

| a | b | B in radians |
|---:|---:|---:|
| 0 | 0 | .00206109 |
| −.8 | 0 | −.00351837 |
| 0 | 8 | .00302115 |

The first change reverses the sign despite identical clock readings. The second preserves both signed balances and exceeds the optional upper limit by violating its variation hypothesis. These controls vary the exterior stress implied by the geometry. They make no claim that a v4 source realizes those stresses. The reduction predicts integrated observations only. Local acceleration on release and the normalization of a measured source still require their own premises.

Replay from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.weak_exterior`. The receipt scales angular and ratio entries by 10¹⁰.

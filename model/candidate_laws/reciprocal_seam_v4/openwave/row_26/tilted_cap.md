# A finite pressure comparison on two tilted regions

**Two regions can have a known difference of weighted sources even when neither individual source is fixed.** Match the boosts using the geometry and the squared-field profile alone. On the example below the y reading exceeds the x reading by 1.7294 × 10⁻⁵ in scalar units. A separate comparison of area at fixed proper volume could test the link to gravity.

[Calculation](tilted_cap.py) · [Receipt](tilted_cap.json) · [Checks](test_tilted_cap.py) · [Small-region test](matched_boost.md) · [Local coupling test](inside_metric.md)

## 2a · Which records enter

Keep the [two harmonic preparations and sign convention](harmonic_stress.md). The field-0 calibration comes from the fifth continuing write of pair 24, homes 1359201950 and 1359201945, Level 202 group 4077605815. The receipt pins the manifest. E and D guide signs on separate copies supply the profile check. Use a fair **common** overall sign within each profile, hide it and retain all trials. At zero squared amplitude subtract the slope of the minus preparation from the slope of the plus preparation. Randomizing the two terms of a profile independently would erase the cross term under test.

In the supplied unit de Sitter chart use the affine coordinate A=αm+b·r as flat time, with x,y the two transverse coordinates. The common event is m=1/2, r=0, A★=α/2. The profiles and their diagonal contrast are

    P = 1+x²−y²,     ψ±=(P±A)/2,     Φ±=Aψ±,     U=δ⟨Φ²⟩=A³P.

For the conformal stress, in flat coordinates the nonzero entries of the difference are T₀ᵢ=∂ᵢP/3 and Tᵢⱼ=−A∂ᵢ∂ⱼP/6. Let i=x or y, σ=+1 or −1 respectively. The regional observers have unit normals γ(e₀+v eᵢ) at the common event in the calibrated orthonormal frame. Put s=(γv)². These frames and the field limit are supplied for this test. A pulse calibration does not itself give an observer with that velocity.

## 2b · Same diamond, two ways to integrate

Use a cap on each observer's time-symmetric section, with areal radius a, q=√(1−a²), u=γ²a²<1. Follow the central geodesic for proper times ±atanh a. In the unit hyperboloid embedding the tips are the central point times cosh plus its unit tangent times sinh, using the signed times. The embedding coordinates 1/A and xᵢ/A give

    A±=A★q/(1∓γa),          xᵢ±=±γv a A±/q.

The corresponding **flat** ball has centre time M=A★q/(1−u), speed w=v/q, centre displacement w u M and radius R=a A★/√(1−u). In particular w differs from v. Transforming the tips back to the original guide axes bounds every delay m−ν·r between the two tips' extrema by causality. At v=.6 and a=1/8 this is [.37998,.65383] to rounding, strictly inside the [1/4,3/4] preparation. At a=.4 the formal expression would change sign through zero but the tips leave the preparation. The replay withholds that forecast.

Write K for 2π times the integral of the normal conformal stress with static weight (√(1−r²)−q)/a, and B for the rim integral of U. By conservation and tracelessness the conformal flux can be evaluated on the flat ball with weight (R²−ρ²)/(2R). There the normal density is σ(4w xᵢ−w²A)/[3(1−w²)]. This affine function averages to its central value. On the flat rim integrate A P, using xᵢ=w u M+R cosθ/√(1−w²) and A=M+wR cosθ/√(1−w²). With C=π² M R⁴ s/(1−u),

    Kσ = σ (8/45) C (4u−1),
    π Bσ/3 = (4π²/3) M R² + σ (4/9) C (1+5u),
    Yσ = Kσ + π Bσ/3.

Y uses the [untagged scalar first law](current_ball.md) with its split, vacuum and displacement assumptions. The [tests](test_tilted_cap.py) independently integrate the curved normal stress on the embedded static slice and Y on the flat ball using canonical energy plus the volume term ψ²/(2R) inside the 2π integral.

At v=.6 the half difference (x−y)/2 gives

| a | K | πB/3 | Y |
|---:|---:|---:|---:|
| 1/16 | −5.381 × 10⁻⁷ | 1.421 × 10⁻⁶ | 8.829 × 10⁻⁷ |
| 1/8 | −8.527 × 10⁻⁶ | 2.651 × 10⁻⁵ | 1.798 × 10⁻⁵ |
| 1/6 | −2.653 × 10⁻⁵ | 9.769 × 10⁻⁵ | 7.116 × 10⁻⁵ |

Rest gives zero difference. Reversing v preserves the readings. For the conformal action with the [scalar edge term](shared_metric.md), stationarity would predict ηδArea=−K at fixed proper volume. Dropping the edge would predict **the opposite sign** for these differences.

## Remove the unknown coefficient from the source

Assume the local scalar potential class of [the harmonic test](harmonic_stress.md), with F=2 at the vacuum. Since □U=0 on a neighbourhood, higher powers of □ acting on curvature drop out of this stress comparison. Allow c₀=∂F/∂Scal−1/6 to remain unknown. The [cap identity](coupling_choice.md) gives the full weighted source K+2πc₀H with

    V = ∫ U dV₃ = ∫₀ᵃ B(r) dr/√(1−r²),     H = 3q V/a − B(a).

Here V is a field integral, distinct from the held proper volume. At a=1/8 set sₓ=.54. Vary sᵧ between .59 and .62. Then Hᵧ−Hₓ changes from +3.7635 × 10⁻⁶ to −6.6201 × 10⁻⁶. The velocities at one match are .592157 and .612652. The pressure readings play no part in setting them.

**Existence check.** Put k=1+s. The integrand B(r)/√(1−r²) divided by 4π A★³ is

    r²/(1−kr²)² + σ s A★² r⁴(1+5kr²)/[3(1−kr²)⁴].

Expand both denominators through power 11 in kr². For kr²<.026 each tail is bounded by 455(.026)¹²/(1−16(.026)/13). A term r²⁺ᵖ in this integrand contributes −p a²⁺ᵖ/(p+3) to H/(4π A★³ q). The rational test bounds the normalized gap error below 10⁻¹⁵ and verifies both signs at A★²=.263 and .265. Affinity covers the calibration between them. The entire bracket has |m−.5|+|r|<.2 at both tips. Continuity gives a match. At any such match Kᵧ−Kₓ exceeds 1.5 × 10⁻⁵. A finite mismatch costs an additional 2π|c₀| |Hᵧ−Hₓ|, requiring a bound on c₀ to quote finite precision.

**What the comparison would decide.** With the [common metric equation](shared_metric.md), the predicted difference in ηδArea at fixed volume is −1.7294 × 10⁻⁵ at the displayed match, independently of c₀. But the generalized entropy slope includes the rim term −2π(1/6+c₀)B. Its y-minus-x residual under that equation is

    −6π c₀ q (Vᵧ−Vₓ)/a ≈ −1.72869 × 10⁻⁵ c₀.

Thus even a successful stress cancellation leaves a separate test of stationarity. The profiles have finite sign checks. The tilted region integrals are conditional field predictions. Physical frame and metric calibration, an independent entropy or area comparison, and their errors remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.tilted_cap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_tilted_cap"
~~~

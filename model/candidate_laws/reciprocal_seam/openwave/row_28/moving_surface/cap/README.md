# Two stationary clock readings on a round cap

**On the stated branch a single ratio of two ring-averaged clock rates determines whether ΛR² = 3.** The rings can be arbitrarily close together. If the clock field is rotationally symmetric, one clock on each ring suffices. The two Level 202 beacon hands admit at most **2.272°** separation if the first lies at the pole and these hypotheses hold. Their physical latitudes and proper-clock calibration remain unknown.

[Exact replay](check.py) · [Receipt](record.json) · [Controls](test_cap.py) · [Alternative using two motions](../PAIR.md)

**Can we avoid assigning latitudes?** [Three beacons and three tours](TOURS.md) test direct propagation even for a receiver away from the centre, with different beacon rates. The routes require a mean inverse clock ratio above 1.124924. The three beacon readings give less than 1.000842. This excludes the proposed use of those tours for every positive de Sitter radius.

## What has to be measured independently

Use light-distance units, spacetime signature −+++ and the [same Einstein equation and stress convention](../../vacuum_source/README.md) throughout. Assume the following on one smooth timelike tube in the reconstructed four-dimensional spacetime.

* Stationary observers have agreed on orthogonal spatial sections and a static induced metric
  `−q(θ,φ)² dt² + R²(dθ² + sin²θ dφ²)`, with positive smooth q on the closed cap from the pole to θ₂ < π/2. The parameter t labels this comparison only. A common scale on all rates cancels. The intrinsic proper survey fixes the radius R and the two colatitudes. Equivalently use the proper cap areas divided by 4πR².
* In the tube's second fundamental form with spacelike unit normal n, the spatial block and mixed time-space entries vanish. The time-time entry can be arbitrary. A spatial reflection fixing the tube pointwise suffices. Observers would need a justification for this symmetry or shape comparisons including the mixed entries. Constant intrinsic area alone leaves them undetermined.
* The normal stress T(n,n) is zero on the cap after the independent stress normalization. Full vacuum suffices. The field equation is G + Λg = 8πGₙT with one constant Λ and Newton coupling Gₙ.

These are local conditions. A second physical identification, **4πR² equals the calibrated area attributed to Level 202**, is required to infer the proposed absolute Λ from this result. The comparison does not identify a causal horizon.

## Derivation

Contracting the hypersurface Gauss equation, the shape correction is the square of the trace minus the trace of the squared shape operator. The sole allowed time-time entry gives zero correction. Thus the scalar curvature of the tube equals the spacetime scalar minus twice Ric(n,n), or `−2 G(n,n) = 2Λ − 16πGₙ T(n,n)`. For the given static metric, relative to the round two-metric σ, the additional connection entries are Γᵗᵢₜ = ∂ᵢq/q and Γⁱₜₜ = q∇ⁱq. They give Ricₜₜ = qΔq and Ricᵢⱼ = σᵢⱼ/R² − Hessᵢⱼ(q)/q, with Δ the divergence of the gradient. Consequently

    1/R² − Δq/q = Λ − 8πGₙ T(n,n).

Let Q(θ) be the uniform azimuthal mean of q. Smoothness across the pole gives Q(0)>0 and Q′(0)=0. The azimuthal second derivative averages to zero by periodicity. When the normal stress vanishes,

    (sin θ Q′)′ + (ΛR² − 1) sin θ Q = 0.

For h = cos θ and J = sin θ (Q′h − Qh′), subtraction of the corresponding equation for h gives

    J(0) = 0,
    J′ = (3 − ΛR²) sin θ Qh,
    (Q/h)′ = J/(sin θ h²)    for θ > 0.

Positivity on this cap makes Q/h strictly increasing for ΛR² < 3, constant for equality and strictly decreasing for ΛR² > 3. Hence for **any** 0 ≤ θ₁ < θ₂ < π/2, writing fᵢ = (1 − cos θᵢ)/2 for the measured area fractions,

    sign[ Q(θ₂)/Q(θ₁) − (1−2f₂)/(1−2f₁) ] = sign[3 − ΛR²].

This is an exact implication. A finite uncertainty interval containing equality permits that value without proving it. If stress is present, J′ gains the term `8πGₙ R² sin θ h mean(q T(n,n))`. An unknown normal pressure can therefore change the inference.

**Physical controls.** A reflection equator of the angular orbits of static de Sitter with radius R has spatial metric `dr²/(1−r²/R²) + r²dφ²`. Set r = R sin θ. Its lapse cos θ passes the test. In the product of two-dimensional de Sitter and a round sphere, each of radius R, a timelike geodesic times the sphere is totally geodesic. The lapse is constant and ΛR² = 1. These same round spatial measurements then give a larger ratio at every distinct pair.

## The limiting test at a hemisphere

If the same geometry and stress premises hold on an open hemisphere, Q is positive inside and Q and Q′ have finite one-sided limits, integrate J′ up to π/2. The endpoint value of J is Q(π/2). Therefore

    Q(π/2) = (3 − ΛR²) ∫₀^(π/2) sin θ cos θ Q(θ) dθ.

The integral is strictly positive. A lapse tending to zero exactly at the surveyed equator suffices for ΛR² = 3. A stopped detector or a finite run with no reply cannot establish this limit. A positive stationary lapse on the **whole** smooth round sphere would give a different conclusion. Integrating the lapse equation over the closed sphere kills its Laplacian and forces ΛR² = 1. Extending a stationary chart across all observer positions would exclude the target under these hypotheses. The clock experiment requires only the indicated cap.

## A curvature interval from one latitude

For a pole comparison normalize Q(0) = 1 and write y = Q(θ). Integrating the equation for Q once shows that Q′ has the sign of 1 − ΛR² throughout the open cap. Thus Q lies between y and one up to the measured ring. Integrating again gives

    1 − y = (ΛR² − 1) ∫₀^θ [∫₀ᵛ Q(u) sin u du] / sin v dv.

The integral with Q replaced by one is T = −2 log cos(θ/2) = −log(1−f). The integrand has a removable zero at the pole. For a rate enclosure L ≤ y ≤ U with 0 < L ≤ 1 ≤ U, this proves

    1 − (U−1)/T ≤ ΛR² ≤ 1 + (1−L)/(LT).

The lower bound uses Q ≥ 1 for y ≥ 1. The upper uses Q ≥ L for y ≤ 1. A quarter-area cap gives T > 1/4 + 1/32 + 1/192 by the positive logarithm series.

## Measured ratio and hypothetical placements

Use the [simulated Level 202 counts](../../beacon_observation/README.md) and [mounted verification](../../thermal_scale/README.md#frozen-data-and-current-release) for release 20261203-electric-seams-v1. The radius-3000 manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The frozen and mounted material row arrays differ in digest. Their beacon observations agree. The [replay](check.py) hashes the frozen input against the mounted comparison receipt.

Observer 0 receives both spans at the same two endpoints, versions 10 and 62. A (1597151106) and B (1597151119) supply marks at versions 9 and 61. Suppose both hands count phase at equal frequency per proper time, the propagation delay on each path is stationary, and the lapse is independent of azimuth. The emitted intervals then cover equal durations in the comparison parameter t, so their phase-span ratio B/A equals Q(θ₂)/Q(θ₁). The recorded versions identify events. They provide no elapsed-time calibration.

For each of the five simulated panels at 65 samples with two independent-count quadratures, let N = 2²³ copies per axis. A union bound and Hoeffding give simultaneous 99% frequency errors at most √(log(130000)/(2N)). The [hand](../../../../clocks/audit.py) has radius 1/(4√3) about the two offsets 1/6. The worst angular error is at most asin √(48 log(130000)/N), below 0.00821 radians. The replay bounds the logarithm by a positive exponential series and the sine from below by its cubic truncation. It allows 0.01643 per span. These are simulated sampling bounds conditional on the hand model and unambiguous sampling, without systematic calibration error.

All consecutive observed vectors have positive dot product and cross product greater than half the dot product. Thus their principal increments stay away from zero and π even with the angular bounds. With the calibrated one-pulse step below π, each span crosses the positive horizontal ray six times. Both endpoints are in the first quadrant. The replay encloses their angles and π by rational alternating arctangent sums and Machin's identity, rounding outward to picoradians. The resulting B/A enclosure is **[0.99921389994, 1.00096065089]** rounded outward.

Let L be the exact rational lower endpoint in the receipt. The upper exceeds one. On the proposed ΛR² = 3 branch, the entire set admitted by this enclosure for a known inner f₁ is

    f₁ < f₂ ≤ f₁ + (1−L)(1−2f₁)/2.

For A at the pole this gives θ₂ ≤ acos L ≈ 2.27198° and f₂ ≤ 0.000393051. A quarter-area cap would give 1/2, excluded. In fact, **if** the quarter-area placement and the clock, geometry and stress premises held, the same record would require **0.99664 < ΛR² < 1.00275**, close to the product control. With W = 10 × 4²⁰² unit faces, assigning f₁ = 1/2 − 2/W and f₂ = 1/2 − 1/W also predicts **1/2**, excluded even for this tiny separation. The near-equator assignment would require an independent survey resolving those deficits. A one-face cap measured from the pole predicts 1 − 2/W, admitted along with the constant-rate control. These are three retrospective tests of assigned latitudes. No measured latitude, stress normalization or shape comparison selects one. No curvature has been inferred for Level 202.

From the RER root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface/cap
python3 -B "$d/check.py"
python3 -B -m pytest -q -p no:cacheprovider "$d/test_cap.py"
~~~

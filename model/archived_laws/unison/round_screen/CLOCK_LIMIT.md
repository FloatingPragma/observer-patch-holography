# A pulse clock on a round screen

**2a · A conditional clock construction.** An observer launches a tagged local impulse. A phase hand multiplies the returning signal by its delayed copy. A constant coupling and a fixed delay suffice to make the phase advance as log tan(η/2) in the ideal round model. Here η is the optical age *after* one antipodal delay. The logarithm is a prediction to test against the accumulated phase.

**2b · What would decide the geometry.** Four marks on one hand can test the predicted change of rate without an absolute scalar gain. They cannot distinguish the antipodal delay from other delays if the clock scale is free. Three independent echoes to a neighbouring station can distinguish them. These are conditional predictions. Interpreting phase as proper time needs a separate physical calibration.

This note derives the continuum targets for the [Unison Arc proposal](PLAN.md). The [round chart](geometry.py), a conformal scalar including its uniform mode, an impulse detector and a phase integrator are inputs. The [original comparison](../diamonds/GAIN.md) identifies a native conversion between rates and differences. It gives no such scalar source or proper clock. No receipt from the original law is treated as a run of this instrument.

## What the hand measures

Use the unit optical cylinder with spatial section S² and angular signal speed one. A point momentum impulse of area A excites the retarded equation with spatial operator −Δ + 1/4. The l-th angular group has frequency l + 1/2. At the source address its projection kernel has diagonal (2l+1)/(4π). Thus the local response per unit impulse at positive age u, before the first complete return, is

    G(u) = lim  (1/2π) Σ_{l≥0} ρˡ sin((l+1/2)u)
         = 1/[4π sin(u/2)],                  0 < u < 2π.

Here ρ increases to one. Sum the geometric series and take the imaginary part. The limit is uniform on closed subintervals away from the endpoints. This is an Abel limit. A sharp finite frequency truncation need not converge pointwise. A finite test must use its actual launch width, angular aperture, time bins, noise, dispersion and response normalization, or bound their effects.

Choose a home and an independent antipodal receiver. Calibrate the fixed delay D by the first identified antipodal front in native counts. In the ideal geometry D = π. A passive memory supplies the local signal from D earlier, with the same amplitude gain. A shift register needs a native clock and storage. A physical delay line needs a return calibration. Alternatively use two distinguishable pulse channels launched D apart, with their relative amplitude measured. The sum of two unlabelled pulses alone cannot give their product.

Let u = D + η. During overlap use a constant interaction λ S(u) S(u−D) N, where N generates the hand's phase and S is the signed pulse response. In the ideal noiseless case S = A G. Count unwrapped phase in a fixed orientation with no added background drift. Set μ = λ A²/(8π²) > 0. For D = π,

    dφ/dη = λ A² G(η+π)G(η) = μ/sin η,
    φ₂ − φ₁ = μ log[tan(η₂/2)/tan(η₁/2)],     0 < η₁ < η₂ < π.

The interaction uses no time-dependent settings after launch. It still requires the returning wave, the delay and a multiplier. A free oscillator uncoupled from the reports has no reason to follow this phase. If the hand is computed afterward from an estimated impulse response, the result is a reconstructed clock. An operating clock requires an actual causal phase update and a readout. Estimating the response by signed trials cancels background in the mean. Products of noisy estimates require independent replicas or a bound on their covariance. Phase unwrapping and continuity of the sign must be checked. Finite bandwidth and bounded coupling on a finite interval cannot establish infinite accumulated phase at the endpoints.

**A missing-mode control.** Dropping only l = 0 gives G⊥(u) = G(u) − sin(u/2)/(2π) = cos(u) G(u). Its antipodally delayed product changes by a factor −cos²η. Even a sign reversal leaves a stall at η = π/2. Original Unison's difference detector and signed difference impulses annihilate the common mode. Its free common rate does not implement this restoring force. A broad spatial reference on an expanding flat patch cannot supply the missing compact mode.

## Four marks without endpoint gains

Reserve a separate probe channel, or matched trials in which probe responses cannot drive the clock. Make two labelled impulses at phase marks 0 and 1. At marks 2 and 3 resolve both responses. Space the four marks equally in measured phase by Δ. Assume the same central line and linear propagation. In the point limit the readings have form

    Kᵢⱼ = aᵢ bⱼ / [4π sin((ηⱼ−ηᵢ)/2)].

Allow distinct nonzero launch gains aᵢ and detection gains bⱼ, each common to its two comparisons. Put mᵢ = tan(ηᵢ/2). The sine difference identity gives

    C = 1 − K₀₂ K₁₃ / (K₀₃ K₁₂)
      = (m₁−m₀)(m₃−m₂) / [(m₂−m₀)(m₃−m₁)].

The unknown gains cancel. A second route uses the timelike covariance W of a conformally coupled dimension-one bulk scalar in the conformal vacuum on the same line. Its inverse sine squared kernel gives C = √|W₀₂W₁₃/(W₀₁W₂₃)|, with one multiplicative gain per detector mark. This route additionally assumes the bulk two-point limit. It uses no products of singular readings at a common point.

| Proposed relation to the observed phase | Predicted C |
| --- | --- |
| Inertial flat vacuum, m affine in phase | 1/4 |
| Static cylinder, η affine with slope 1/μ | 1/[4 cos²(Δ/(2μ))] |
| Antipodal pulse hand, m exponential with scale μ | 1/[4 cosh²(Δ/(2μ))] |

Use a single chart before any wrapping or conjugate points. Repeating at doubled spacing predicts C(2Δ) = [C(Δ)/(1−2C(Δ))]². Reserve these marks before estimating μ. If the four pulse amplitudes have simultaneous relative errors at most ε < 1, the measured 1−C differs by a factor between [(1−ε)/(1+ε)]² and its reciprocal. Wider gates require a corresponding smeared prediction. Report unresolved ratios and absent returns.

A local converse helps interpret the test. For a smooth strictly advancing m(φ) with nonvanishing derivative, expand the four differences about the first mark. Then

    C = 1/4 + Δ² [m‴/m′ − 3(m″/m′)²/2]/8 + o(Δ²).

The bracket is the Schwarzian derivative. If it equals −1/(2μ²) throughout an interval, m is a fractional linear transform of exp(φ/μ) there. Indeed (m′)⁻¹ᐟ² and m(m′)⁻¹ᐟ² solve u″ − u/(4μ²) = 0, and their ratio is m. Thus the infinitesimal comparison fixes a time dependence only up to fractional linear freedom. A few finite lags can test selected predictions without establishing this differential identity.

## A wrong delay that passes the central test

Change only the fixed delay to D = 2d, with 0 < d < π and 0 < η < 2π−D. Integrating the same product using the difference of two cotangents gives

    φ = φ₀ + μ_D log Y,            μ_D = μ/sin d,
    Y = sin(η/2)/sin(η/2+d) = m/(sin d + m cos d).

A fractional linear change of m preserves C. Hence **every such delay** reproduces the exponential family for one observer after a scale change. If μ was independently calibrated before the change, its predicted shift is itself testable. Otherwise one line is insufficient.

For a distinct comparison have home A emit a weak tagged probe to a fixed neighbouring address B. B returns it promptly after registering the arrival. Use the direct front of a separate signal, verify that B observed it, and account for any turnaround. Assume an angular separation χ in (0,π/2) and keep both marks inside the overlap. In the unit cylinder the round trip takes 2χ in optical units. Write b = tan χ. Then m′ = (m+b)/(1−bm), and the measured phase map must satisfy

    Y′ = [(sin d − b cos d)Y + b] / [sin d + b cos d − bY].

Estimate the exponential scale μ_D on the independent central comparison, or use an independently calibrated value. Write y = exp(φ/μ_D) = kY for an unknown positive constant k from the local phase origin. With D = π the echo law reduces to

    y′ − y = B₀ + B₁ y′ y,         B₀ = kb,     B₁ = b/k.

Use two distinct echo pairs to fix B₀,B₁. Both must be positive. Predict a third arrival by y′ = (y+B₀)/(1−B₁ y), on the branch with positive denominator. No clock synchronization between homes is needed. A different delay gives unequal diagonal entries in the fractional linear map. Rescaling y leaves these diagonal entries unchanged. Two nonsingular fractional linear maps agreeing at three distinct inputs coincide, so a wrong delay cannot pass this exact held test. A measured uncertainty in the fitted scale and all timestamps must be propagated through the forecast. If a direct angle measurement is available, compare tan²χ with B₀B₁ separately.

For independently operating matched hands, B also sends phase-stamped pulses to A. For a one-way signal replace b above by tan(χ/2) and retain each hand's own phase origin. With the antipodal delay and matched gains the predicted interval ratio is dφᵣ/dφₑ = sin ηₑ/sin ηᵣ. This is a distinct comparison of neighbouring rates. A static mirror with uniform optical clocks instead gives constant round-trip phase and unit rate ratio. Inertial radial relative motion in flat spacetime gives an affine echo map in proper time. Acceleration can mimic redshift. In particular the chord squared along a uniformly accelerated flat worldline is −4R² sinh²(Δτ/(2R)), the same timelike dependence as on a de Sitter geodesic. A single thermal or accelerated detector cannot establish curvature.

## What would make the scale physical?

If a freely carried independent standard gives dτ = dφ/ν with a common constant ν, put R = μ/ν and choose the origin at η = π/2. With the antipodal clock and light locally isotropic in the same units,

    τ/R = log tan(η/2),       dτ/dη = R/sin η = R cosh(τ/R).

On a homogeneous unit S³ optical reconstruction, comoving geodesic stations and these proper rates give the global de Sitter metric R²(−dη² + dΩ₃²)/sin²η. The equatorial clock tests alone constrain only the sampled lines. Extending the scalar, the chart and the calibration away from the equator is a further hypothesis.

To discriminate physical readings, compare phase against a stable transition or transported standard whose rate is established independently of the pulse product. Verify free motion or bound accelerations, compare several bearings and neighbouring lines, and reserve the echo and pulse comparisons above. The clock and its delay must remain fixed under these controls. A hand programmed to read the proposed lapse or a detector calibrated on its own held responses cannot establish this agreement. Without that identification the pulse construction gives a reproducible operational time convention. A conformally related metric with compensating clock and meter laws still describes the same raw reports.

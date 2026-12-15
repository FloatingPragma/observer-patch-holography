# A tidal test on one observer's clock

**Count prompt replies by one, two and three equal deadlines.** On the spherical reference the square of the second-window probability equals the product of the first and cumulative third probabilities. The [measured pulse energy](mark_channels.md) predicts a definite excess if its exterior produces the proposed attraction. A common change in clock speed, efficiency or rim placement on the blank cannot produce the excess.

[Predictions](three_deadlines.json) · [Calculation](three_deadlines.py) · [Independent ray and null tests](test_three_deadlines.py) · [Finite identities in Lean](ThreeDeadlines.lean) · [First reply control](mark_returns.md) · [Directional probe bound](../row_27/signed_cone.md)

## 2a · What Middle records

On repeated blank and [signed pulse](six_marks.md) trials Middle selects a respondent on its own stationary rim uniformly in solid angle. Keep the earliest direct return and count a miss if none arrives. Correct the reply delay. Use Middle's continuing records or its calibrated modular intervals between emission and reception. No remote clock origin enters.

Let P₁,P₂,P₃ be the cumulative probabilities by elapsed intervals d, 2d and 3d. Require a direct reciprocal light path, sufficient angular coverage, a clock linear over the three intervals and an efficiency common to the three deadlines within an arm. Verify the blank. With two independent trials at this setting, score +1 when both first answer in window two, −1 when the first trial answers in window one and the second by window three, zero otherwise. The mean is

    D = (P₂−P₁)² − P₁P₃.

A single trial used twice gives a different mean. A drive-dependent additive delay, dark count, direction bias or window-dependent loss needs a control. Keep the blank probability and detector resolution with any measurement.

Take the [stationary empty collar](../row_27/pulse_window.md) on the unit de Sitter reference, R=3/8, q=√(1−R²), d=4qz, z=.08/3. The longest round trip takes .32 in the static chart and reaches radius .36758. At unit efficiency the predicted blank probabilities are .00434671, .01739920, .03919462. For static energy slope E, positive physical area coefficient η fixed independently, and target T=E/(4η), the predictions are

| Pulse width | ηT from the central signs at N=10240 | ηT in the scalar limit | η times the predicted slope D′/(P₁P₃) in that limit |
|---|---:|---:|---:|
| 1/80 | 3.54965 | 3.55054 | .00696668 |
| 1/160 | 7.09398 | 7.10108 | .01393336 |

The sign estimates use the [aperture inversion](six_marks.md). The optical entries use the [first variation of actual chords](rim_threshold.md#the-blank-kernel), checked by separate integration of perturbed rays. These are conditional predictions. The v4 taps have yet to supply the physical rim and returns. The test asks for a **statistical** time distribution. It does not require a [sharp change to a single earliest arrival](deadline_floor.md).

**Resolution matters.** Per unit T the raw D slope is only 3.343 × 10⁻⁷. Normalizing by blank P₁P₃ gives .00196215. The linearized single-trial standard deviation for estimating that normalized combination from nested rates is 22.61 at the blank. Absolute errors ε in each of the three probability slopes cost up to 563ε in the normalized slope, excluding calibration errors. A known uniform subcap including all three sets of responders can improve sampling by a common factor. A changing respondent law can simulate a tide. Validate that law independently.

## 2b · Why the sign tests a change of light geometry

Write the optical metric as da²+f(a)²dΩ² with f=sinh a on the blank, a=atanh R. On a negative constant-curvature optical reference the [right triangle](rim_resolution.md) gives Pⱼ=A sinh²(jz) for some A>0 and z>0. The flat limit has Pⱼ proportional to j². Hence D=0 **exactly** even when A and z vary. With two settings, the independent nuisance columns 1 and z coth z span both log rates. Three suffice in this comparison class. The necessary blank ratios are P₂/P₁≥4 and P₃/P₁≥9.

Use a radial coordinate change to write a smooth spherical optical perturbation as a fractional length change ζ(y) with y=cosh a. Indeed for original perturbed radial and angular lengths 1+tα and f(1+tβ), an infinitesimal radial change ξ solves ξ′−(f′/f)ξ=β−α. Rim displacement on the blank contributes a change of A or z. The optical curvature difference at first order is

    δ(K_t−K_r) = ζ″(y) (y²−1),      K_t=(1−f′²)/f²,      K_r=−f″/f,

where the curvatures use optical arclength derivatives, and ζ″ differentiates in y. Differentiate 1−f′²+ff″ with f replaced by exp(tζ) sinh a and arclength derivative by exp(−tζ) ∂ₐ. The proposed exterior F=1−r²−2tT/r, N proportional to √F, gives δ(K_t−K_r)=6T(1−r²)/r³. Equivalently take ζ=2T y/√(y²−1) up to an affine term. The [metric calculation](optical_balance.md#proof) uses a separate convention for the beam shape H.

On the blank chord with home Y=cosh(a_home), the midpoint-to-end length is z and y=Y cosh(l)/cosh z. First variation at fixed endpoints changes half the optical length by the integral of ζ from l=0 to z. Inverting the blank probability gives the fractional change

    L(z) = −2 coth z ∫₀ᶻ ζ(Y cosh l / cosh z) dl,

up to a constant and a multiple of W(z)=z coth z. These absorb local clock drift, radial relabelling of the rim and common efficiency. With k=P₂/P₁≥4 the exact derivative is

    D′/(P₁P₃) = [2k L(2z) − (k+1)L(z) − (k−1)L(3z)]/(k−1).

The coefficients annihilate both 1 and W by the blank identity. Thus a strictly concave L as a function of W gives a positive reading.

**Finite spans suffice for the sign.** Set u=tanh²z and s=√(1−u+uλ²) with 0≤λ≤1. Substituting sinh l=λ sinh z gives −L/2=∫ζ(Ys)/s dλ. Affine terms in ζ give only 1 and W. For a convex ζ write the rest as a positive mixture of hinges (c−s)₊, with c≤1. For one hinge the derivative of its integral with respect to W=∫dλ/s is c times the fraction of weight (1−λ²)/s³ below s=c. This fraction increases with u. The interval grows and the ratio of the weights at larger and smaller u is decreasing in λ. The increase is strict while the chord traverses the hinge. Therefore D′>0 if ζ″≥0 on the longest chord and positive anywhere in its interior. Negative tides reverse the sign. A competing sign profile can cancel at one setting, as checked in the tests.

## A complete optical profile from repeated deadlines

The response for **all** base intervals up to d identifies the tide on the radial interval traversed by the longest chord. Here is the uniqueness argument.

* Subtract the target L. Subtract a linear combination of 1,W to remove its constant and quadratic terms at zero. The remainder g is O(z⁴) by smoothness. If the D slopes agree then (k−1)g(3z)=2k g(2z)−(k+1)g(z).
* Let M be the supremum of |g(x)|/x⁴ up to the longest endpoint. Applying the recurrence at z=x/3 bounds every such value by (33k+1)M/[81(k−1)] ≤ 133M/243. Hence g vanishes. [Lean](ThreeDeadlines.lean) checks this contraction and the finite probability algebra. The optical and regularity arguments are mathematical premises of that check.
* The two removed functions are generated by affine ζ. For the remaining ζ put b=Y/cosh z. Its integrals \(\int_b^Y \zeta(y)\,dy/\sqrt{y^2-b^2}\) vanish. In squared variables this is the Abel transform of ζ(√v)/(2√v). Integrate the transform again against 1/√(b²−a²) in b² from a² to Y². The two square-root kernels integrate to π, forcing every tail integral and hence ζ itself to vanish. This recovers curvature without an absolute clock calibration.

In the [empty window](../row_27/pulse_window.md), 35 homes equally spaced in log Y from Inner (excluded) to Outer suffice. Each scans down to its predecessor by interior limits. The largest blank round trip is .31956. Each home uses only its own calibrated *ratios* of intervals. Identifying the blank radius and the reference coverage remains necessary. This is a continuum uniqueness result. Finitely many deadlines cannot identify an arbitrary smooth profile, and no stable differentiation of noisy data is claimed.

## How this would close the radial inference

1. On the **same preparation**, recover m=T from the enclosing [volume and entropy balance](shell_readout.md), or from the two ordered [spatial means and one rest-frame sign](mark_profile.md). The latter uses no assumption on boosted entropies.
2. Test the three-deadline profile against the prediction. It gives H=T/r³ on the band, since H=δ(K_t−K_r)/(6q²).
3. Compare one ratio of proper intervals between Inner and Outer, or the equivalent ratio of two bearings on one path. With m=T the [remaining ambiguity](optical_balance.md#proof) is D_release=T+C r³/q. The ratio prediction fixes C=0. For a freely released body this gives the additional inward acceleration T/r² in its proper clock. Oblique [light propagation](../row_27/cone_ray.md) is a separate prediction.

These implications require one stationary geometry for light, clocks, spatial volume and free motion, and a physical identification of the source and coupling. The finite test at Middle alone does not discharge those hypotheses. A conformal scale change of spacetime preserves the optical readings and can change the spatial result. This is why both kinds of record enter.

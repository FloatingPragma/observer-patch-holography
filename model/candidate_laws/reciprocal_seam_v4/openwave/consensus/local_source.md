# Two bits per mode recover a local stress reading

**At the centre of a small ball, two count entropies separate the improved scalar stress from a larger contribution at the rim.** The separation holds to leading order for every smooth real wave in the flat free scalar construction. In a test with ten calibrated frames, the resulting tensor predicts **1.7044671** in a reserved eleventh frame. Independent wave derivatives give **1.7044667**. A single large radius misses badly.

[Predictions](local_source.json) · [Reproduction](local_source.py) · [Checks](test_local_source.py) · [Lean algebra](LocalSource.lean) · [Finite cap and control](../row_26/residue_cap.md)

## 2a · What the observer compares

Use the [paired field and flags](guide_control.md) with the [four central channels](count_flag.md). In each fixed frame prepare a smooth real solution f of the free wave equation near the ball, extended by smooth compact Cauchy data outside a larger region. Displace the vacuum by ±√t f with equal probabilities. Hide the sign. Use the same drive, matching event and normalization across the frames. Use a blank comparison at t=0. Each observer uses an interval of radius R on their calibrated central clock. The clocks and Lorentz transformations are supplied in this test.

Read the low two bits of the number in each local scalar and gradient mode, and retain the complete word. Call y₂ and y₄ the right slopes at zero in t of the two Shannon entropies, first keeping only parity, then both bits. These are derivatives of distributions of actual questions in the prepared field limit. Inferring the entropy of the full region requires a separate argument. The same number probabilities can arise from a single coherent displacement whose regional entropy is unchanged. The untagged preparation matters for the [regional first-law comparison](../row_26/current_ball.md#two-independent-routes-to-the-derivative).

The following prediction uses no fitted multiplier. Write a=f, b=∂f/∂T, c=∂²f/∂T²=Δf and G=|∇f|² at the common centre, differentiating in local frame time T. For m=2,4,8 put

    L₀ = R²a² + R⁴(ac+G)/3,
    L₂ = R⁴(b² + G/3 − 2ac/3),
    yₘ = (1−1/m) (4π²/3)L₀ + (1−1/m³) (4π²/15)L₂ + O(R⁶).

Consequently

    K = (32/21)(3y₂ − 2y₄) = (8π²/15) R⁴ T₀₀ + O(R⁶),
    T₀₀ = (b²+G)/2 − (ac+G)/3.

A third bit checks y₈−13y₄/8+11y₂/16=O(R⁶). An independent stress measurement must use the same wave and tetrad. Within the flat improvement family \(T_{00}(\xi)=(b²+G)/2-2\xi(ac+G)\), requiring the stress to equal this bulk reading forces ξ=1/6 whenever ac+G differs from zero. If ac+G vanishes no choice can be distinguished in that frame. Agreement with that particular bulk definition is a hypothesis. It does not select arbitrary curvature terms in a spacetime action.

## Proof of the expansion

Use s on the observer's own interval, z=tanh(s/2) and h=dz/ds. The time is T=Rz relative to the matched centre. Write a hat for integration against exp(ixs). In the clock normalization of [the scalar experiment](../row_26/current_ball.md#a-finite-word-c-can-count), the displacement amplitudes at positive frequency x are

    scalar      R 𝓕[h f(Rz,0)] / √x,
    gradient    R² √(3/(x(1+x²))) 𝓕[h² ∂ᵢf(Rz,0)].

The entropy slope is the integral of the sum of squared moduli times
\(2πx[1-m²\sinh²(πx)/\sinh²(mπx)]\).
This follows from the thermal residue derivative. On a compact band the projected amplitudes converge in squared norm under bin refinement. The derivative is positive and bounded above by the full thermal β. On the stated bins β is at most twice 2πx throughout the bin, so weighted projection and truncation give convergence on the tails too.

Use the real time profile through degree three and the gradients through degree one. Opposite parities have real and purely imaginary transforms, so their cross terms vanish. The Taylor remainders after multiplying by h or h² are O(R⁴) and O(R²) in L²(ds), respectively, since |z|≤1. The multiplier cancels the 1/x in the squared amplitudes, with the gradient factor 1/(1+x²) bounded. Plancherel and Cauchy–Schwarz therefore bound the total omitted cross terms and squares by O(R⁶). This argument works for a fixed finite set of frames and also for signed sums of preparation slopes.

With positive Fourier sign, \( \widehat h=2πx/\sinh(πx)\). Integration by parts gives the transforms of hz, hz² and h² by multiplying this by ix, (1−2x²)/3 and (1+x²)/3 respectively. The retained squared amplitudes sum to \(4π²x(L₀+x²L₂)/\sinh²(πx)\). The two integrals give 4π²/3 and 4π²/15 before the residue loss. Substitution x→mx in the subtracted terms proves the formula. [Lean](LocalSource.lean) checks the cancellation, coefficient and error bounds given the expansion.

## A comparison using different observers

Use the [ten diamond frames](../row_26/diamond_frames.md) and reserve the future unit vector (3,−2,−2,0). Prepare the sum of four waves A cos θ+B sin θ with θ=ω(T−d·x), in local flat units.

| d | ω | A | B |
|---|---:|---:|---:|
| x | .5 | 1 | .2 |
| y | 1 | .3 | .4 |
| z | 2 | −.5 | −.1 |
| (−.6,−.8,0) | 1.5 | −.2 | .3 |

The computation integrates each observer's central time and gradient profiles in their own rest frame. It uses the continuum clock-mode integral, with an independent change of numerical window and sampling density. The ten answers determine a symmetric tensor by linear inversion. The reserved prediction alone needs just five of them. Start from the (3,2,2,0) answer and add 2.7 times the sum of the negative-minus-positive differences for the x and y axial boosts. The program applies that tensor to the reserved direction, then checks the prediction against that observer's separate count calculation and the derivatives of the original waves.

| R | From the other ten | Reverse observer's two entropies converted to stress |
|---:|---:|---:|
| 1/8 | 2.793096 | 1.823743 |
| 1/32 | 1.778919 | 1.712302 |
| 1/128 | 1.709146 | 1.704958 |
| 1/256 | 1.705637 | 1.704589 |

Extrapolating the last two tensors linearly in R² leaves a largest component error below 6×10⁻⁸ against direct differentiation. This is a numerical check of smooth small-ball scaling. In the rest frame the source is **−.087**. Omitting the improvement gives **+.3165**. A constant wave gives strictly positive residue slopes but zero bulk. These comparisons concern a prepared scalar response, with no assumption of positive local improved energy for arbitrary waves.

**Resolution.** Per-slope errors ε₂,ε₄ cost at most (32/21)(3ε₂+2ε₄) in K before dividing by (8π²/15)R⁴. At R=1/256 the two positive rest slopes are about 3.61441×10⁻⁵ and 5.42162×10⁻⁵. Their combination is about −1.07×10⁻¹⁰. A common absolute error of 10⁻¹⁰ on each would obscure its sign. For convergence, control slope errors to o(R⁴). At each radius the largest component amplification of the ten-frame inverse is 17/8 and the reserved prediction costs a factor 11.8. Extrapolation multiplies uniform errors on the converted readings by at most 5/3. The reserved observer's own last two radii extrapolate to 1.70446669. Shrinking a ball with a fixed instrument can worsen the inference.

## 2b · The independent side of the comparison

The observer tensor just recovered is a matter reading. Under the [geometric hypotheses](../row_26/cap_curvature.md) and fixed-volume stationarity with gain η, the corresponding curvature prediction in each frame would be δGᵤᵤ=(2π/η)Tᵤᵤ. One can test it with a separate survey on the same launch. For example on a smooth geodesic rest slice with zero reference extrinsic curvature at its centre,

    δ log[V(R)/(8 V(R/2))] / R² → −δGᵤᵤ/20.

Indeed the volume of a spatial geodesic ball has relative correction −ℛ₃R²/30 and δℛ₃=2δGᵤᵤ. Require matching **proper** radii, a common reference, a differentiable small-ball expansion and control of the conversion from events to physical volume. A radial count-density drift δ log ρ=λr² would add 9λ/20 to the left side and imitate curvature. The [survey tests](../row_26/ball_survey.md) therefore matter. A [mean of six chords](../row_26/mean_chord.md) tests the same local projection without relying on a uniform marker density. It requires independently calibrated proper distances. No measured volume on this wave enters the numbers above. Newton strength and a clock or light prediction in the same physical geometry remain open.

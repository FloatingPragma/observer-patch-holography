# What two signed visibility banks identify

[Result and replay](README.md) · [Model of the write](../../row_04/quantum_flight/PROOF.md) ·
[Word phases](../released_onset/PROOF.md) · [Arbitrary prescribed pulses](../released_kernel/PROOF.md)

## The transfer experiment

Use the [same signed opening](../../experiments/visibility_calibration/README.md).
A transfer is the difference of keeping a lower stock parked and swapping
it with a vacancy. On disjoint seams use two writes. For incident ones
use the difference of the two possible destinations of the shared stock.
The outward signs fix σ = ±1. Return both arms along the same paths
after n records. The controller erases its route and compares fringes.
These conditioned bookings are supplied apparatus. For each setting
store the maximum minus minimum output probability. If this is V, put
D = −log V. Polarization on i and j gives the ij entry of the loss form

    σ [D(eᵢ + σ eⱼ) − D(eᵢ) − D(eⱼ)] / 2.

On a mode of angular advance φ, the difference left after undoing the
write has magnitude |δ| = |exp(−inφ)−1||α|. The vacuum overlap is
exp(−|δ|²/2). Supply an independent circular Gaussian coherent
displacement per mode with mean squared amplitude m, so each real
quadrature has variance m/2. Averaging its Weyl phase
2 Im(conjugate(β) δ) contributes exp(−m|δ|²). The two additional
controls use m = w/9 and m = 1−w/9 for the Collider squared frequency
w. The [area inequality](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean)
gives w ≤ 9. These are controlled mixtures of radiation displacements
with zero additional divergence. The mixture is common to the two
writer choices and is independent of them. One run with the ground
reference alone keeps m = 0.

Write θ = h q²/(2κ), q the common transfer magnitude. By the
[staggered-step identity](../../experiments/visibility_calibration/README.md)
the loss of a unit projection on that line is

    xₙ = θ (1+2m) (1−cos nφ)/sin φ.

Dividing x₂ by x₁ gives 2(1+cos φ) for **any** finite m ≥ 0.
Only this ratio fixes the frequency. Separate noise and phase
strengths are indistinguishable until an independent phase is read.
On the separate closed chart used in the [catalogue](catalogue.py),
cos φ = 1−λ/18. The ratios at λ = 6 and 7 follow directly. The
projected phase calibration there has not been measured.

## Why 26 contacts suffice here

The common signed incidence of 105 contacts on 80 connected owners
gives a 26-dimensional space of closed currents. On the complete
sphere the 27 face columns have rank 26, so they fill this space.
Static gradients drop out of a displacement followed by its inverse.
Take Q with orthonormal columns spanning the closed currents and R the
26 selected rows of Q. Pivoted QR of the transpose selects independent
rows. The stored list freezes choices among ties. The inverse has
operator norm 15.514 to three decimal places. For any loss form X in
closed-current coordinates the selected block is R X Rᵀ. Two such
blocks recover the full X and Y at waits 1 and 2. Fewer projections
cannot identify an unrestricted symmetric loss form by this block
inversion. Other devices or restrictions may need fewer comparisons.

The single-line relation implies Y = 2X(I+C) where C is the cosine
of the free advance on the cycle space. X is positive definite,
so C = X⁻¹Y/2 − I, with no need to know the noise spectrum. A
non-symmetric answer or frequencies outside the one-record branch
would reject this interpretation. The [Lean file](Recovery.lean)
checks the scalar factor, basis lifting, inversion and gain identity.
The oscillator construction, support identification and Gaussian
reader are hypotheses. Noise constant on equal-frequency spaces
makes the loss scalar on each such space. More generally the inversion
of C works whenever the two forms obey that relation with X invertible.
The implementation requires the scalar property for predicting
absolute losses. Squeezing or correlations between unequal frequencies
need further controls.

## Second receiver

Resolve C into cos φ and projectors P on the seam coordinates via Q.
Add the gradient projector P₀ = I−QQᵀ. At age k the unit electric
impulse is

    E(k) = P₀ + Σ P cos((k+1/2)φ)/cos(φ/2).

This follows from the step with zero initial magnetic field. The
[replay tests](test_noise.py) compare the gradient projector to an
independent grounded solve within 10⁻¹¹, and all 105 by 105 unit
responses through record 64 to the Collider real step within 2 × 10⁻⁶.
They share the same signed contact list. The static projector is
already determined by this list on a complete sphere.

For complementary writer bits b₁(t), b₀(t) in {0,1}, set f = b₁−b₀.
The receiver's measured blank frequencies give z = 2p₀−1+i(p₋−p₊).
For a sharp writer a and a fixed receiver i the phase ratio satisfies

    −arg(z₁/z₀) = 2θ H    modulo 2π,
    H = Σₖ₌₀ᵀ⁻¹ Eᵢₐ(k) f(T−1−k).

Indeed each change of writer bit contributes a sum over free ages to
the terminal phase. Interchanging sums telescopes the changes through
T−1−k to f(T−1−k). The [Weyl argument](../released_kernel/PROOF.md)
leaves the same radiation overlap in both arms for a prescribed
independent writer, a common initial field and no intermediate
receiver exchange. The ratio holds even beyond Gaussian noise when
the common fringe is nonzero. Choosing a drive frequency or any
linear combination of phase data and the matching H does not change
this conversion on a common branch. Small or zero H limits resolution.

At the anchor, x₁/tan(φ/2) = θ(1+2m) bounds θ from above. Its
smallest observed value stays below 0.11 in each bank. The computed
|H| is below 0.5 on all settings, so the common-gain prediction lies
well within the principal branch. Integers of full turns added by
an arbitrary different mechanism remain indistinguishable. The
[controls](test_noise.py) rotate the second output by 5% of the
phase ratio on the fast setting. A common offset cancels. A phase
depending on the writer can imitate a changed gain exactly.

## Finite precision

The stored numbers are computed probabilities rounded to 10⁻¹²,
without a finite-shot interpretation. The quoted two-wait residuals
are numerical checks. A separate [rational calculation](check.py)
uses the original sharp field pulses in thirds and the new blank
fractions. It avoids cosine inversion and shares no reader code.
Each real or imaginary part of z has rounding uncertainty at most
10⁻¹². Both measured magnitudes exceed 0.9. The two arguments together
shift by less than 4 × 10⁻¹² radians. Their ratio has positive real
part and |tan| < 0.1. Six alternating terms and the next term bound
the arctangent. Each pulse enters 2H once with coefficient ±2/3 in
the stored units. The error is bounded by T × 10⁻¹²/3. Dividing the
signed angle interval by the separated interval for 2H leaves 1/12
inside all fifteen intervals. These bounds cover rounding of stored
inputs in real arithmetic. They exclude floating-point errors of the
simulator, preparation errors and uncertainty in the supplied clock.

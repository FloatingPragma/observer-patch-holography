# The finite inference from two visitor prices

The [design](DESIGN.md) identifies the chart and appointments on Level 1 of `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [law](../../../SPEC.md#electric-seams) fixes the signed translations. The [reader](read.py) uses an independent [face chart](../../row_29/forced_step/forced_step.py). No table of measured electric fields enters a price prediction.

## What is read

The three sharp addresses have bits 0 and 1 for unchanged and moved charge. Each joint coin and address has probability 1/4. The eight bit words therefore have equal weight. Reading the location at formation or keeping the orthogonal labels unread until a diagonal price comparison gives the same result. A phase-sensitive return would require a different calculation.

Each simulated copy begins with −3 at 1, 10 and 25 and q at 56, in thirds. The owners in `colour_owners` each supply +1. Every remaining seat outside the strict pairs carries a neutral upper. The initial electric mean is the stationary gradient solving the balanced Gauss constraint. Each moved charge adds 3 on its seam at fixed face flux. The declared vacuum has zero transverse mean. A sharp translation changes a quadratic by a constant plus a linear reading, cancelling the variances. The two balancing lists differ across probes. They are identical on the two arms of each subtraction.

In [the raw bank](records.json), `location` lists coin, collar contrast, launch shift, initial left and right stock, left after a quiet service and left after a booked swap. The two final entries are separate copies. The two `banks` store counts by `ages`, then `bits`, then the signed electric reading at 52, its local exchange price and the conserved exchange price. Divide by 10¹². Prices are differences of E² and of Q respectively, divided by the declared 18. The conserved price can also be read locally from the seam and adjacent faces.

Let Δ denote the difference between source bit one and zero, averaging uniformly over the other two bits. For the terminal shift q at receiver r, with h = 1/3,

~~~text
W = [(E_r + q)² − E_r²]/18
V = W − h q (CB)_r / 18
ΔW = q ΔE_r / 9
ΔV = q Δ[E_r − h(CB)_r/2] / 9 .
~~~

Compare ΔE/3, 3ΔW/q and 3ΔV/q. Agreement of E and W is a calibration check because the law supplies the [price identity](Address.lean). Testing a frequency-dependent change requires independent propagation and actual coverage of every line.

## Distinguishing every travelling line

Set X = C A⁻¹ᐟ² and K = X Xᵀ. The full source difference divided by three satisfies

~~~text
E₀ = e_source,      E₁ = (I − K/9) E₀,
Eₙ₊₁ = (2I − K/9) Eₙ − Eₙ₋₁ .
~~~

On a positive eigenvalue λ let cos φ = 1 − λ/18 and let s be the product of the source and receiving coordinates of its unit eigenvector. The static transfer for these **different** seams is minus the sum of the s values. The travelling term for the first two instruments is

~~~text
s [cos(nφ) − tan(φ/2) sin(nφ)] .
~~~

For the third instrument Eₙ − h CBₙ/2 averages consecutive electric readings. Its travelling term is s cos(nφ), also valid at n = 0 because B₀ = 0. These predictions come from the declared step and initial condition. The fit allows a constant and both quadratures on every frequency. Divide the fitted complex coefficients by their predicted signed coefficients, retaining phase. The [first colour price](comparison.json) predicts the other columns by multiplying these gains into their own predicted coefficients.

[Exact checks](coverage.py) use rational areas and nonzero minors modulo 1,000,003. All integer products fit in signed 64 bits. C kills the uniform column and has rank 26. For M = A⁻¹CᵀC the rows C[i,:] Mʲ for j = 0 through 25 have rank 26 at each of the four contacts separately. M is similar to the symmetric XᵀX. A repeated eigenvalue or a missing line at one of these contacts would reduce that rank. The uniform mode is invisible. The remaining 26 frequencies are distinct and every source and the receiver see all of them.

For two arbitrary initial face columns propagate the row functional of the receiver with the recurrence above using M in place of K, as KC = CM. Append one column for the static offset. The 53 scheduled rows have rank 53 over the same field. Since there are at most two quadratures per positive line and one constant, the schedule is injective for the full class. Fewer scalar settings leave a null direction for a single unconstrained signal. A shifted pole, an extra line or mixing producing the same time series on the tested sources need not be identifiable. Only one static combination per source is resolved.

## Why the charge supplies no onset

Let N indicate a lower on one side of an opened pair. The two-time probabilities satisfy N₁ = N₀ exactly. The [native comparison](../../../electric.py) returns each formed single unchanged against every possible partner label. The free field step preserves that label. Induction gives constant N on every unbooked continuation in this sector. A passive electric perturbation changes no location probabilities here. The booked swap reverses every location in the control.

In a stationary positive expansion of the symmetrized correlation with weights aⱼ, the one-step mean square displacement is Σ 2aⱼ(1 − cos ωⱼ). The [finite implication](Address.lean) forces each nonzero-frequency weight to vanish at zero displacement. Frequencies differing by full turns per record are indistinguishable. With displacement bounded by ε, aⱼ ≤ ε/[2(1 − cos ωⱼ)] at a resolved line. A freely turning relative phase at fixed locations is compatible with this measurement.

## How much of a change could be hidden?

This additional bound was developed after the main price comparison. Use the chart scale x = 2(1 − cos φ) = λ/9. It measures squared oscillation frequency in the discrete difference convention of the clock. It has no assumed conversion to physical momentum. In the class

~~~text
g(x) = a − Σ bⱼ mⱼ/(mⱼ+x),     bⱼ ≥ 0, mⱼ > 0 ,
~~~

each mⱼ is a squared half scale and a is unrestricted. This is a comparison family. At the observed endpoints l = 0.132472 and h = 0.934160, every term with mⱼ between them contributes at least bⱼ(h−l)/(2(h+l)) to the increase. Clearing positive denominators leaves the sign of (h−l)(mⱼ−l)(h−mⱼ). See [visible_onset](Address.lean). All other terms contribute nonnegatively. At least 0.3758 of the in-band total strength therefore remains in the endpoint difference, even if the baseline is fitted.

The reader uses 45-digit geometry followed by double precision contractions. The maximum absolute row sum of the inverse is below 3.062. Conditional on errors of at most 10⁻¹¹ per supplied scalar, differencing two means and converting the first price gives at most 6 × 10⁻¹¹ normalized error. Multiply by the inverse norm and two quadratures and divide by each absolute predicted coefficient. Even the weakest exceeds 0.00009869. The resulting all-line allowance is below 3.73 × 10⁻⁶. For the endpoint coefficients of the first local price the allowances, adding 10⁻⁹ per recovered gain for numerical calibration and arithmetic, are below 1.85 × 10⁻⁷ and 2.07 × 10⁻⁷. Dividing the observed real difference plus both allowances by 0.3758 bounds total in-band b below **1.1 × 10⁻⁶**. These are conditional numerical sensitivities. The independent direct recurrence and chart prediction agree within 2.1 × 10⁻¹² on normalized signals. That agreement gives no certified floating-point enclosure, physical precision or sampling budget.

Opposite signs can cancel. A detector averaging adjacent appointments multiplies both quadratures by cos φ = 1 − x/2 [exactly](Address.lean), mimicking a universal scale dependence across all three sources and both visitors. This calibrated control and the changed weakest line in [the tests](test_spectrum.py) can both fail the sharp prediction. Separating an unknown timing filter from an interaction with the identical transfer requires an independent appointment record.

A second inversion in the tests diagonalizes the 105-seam operator directly, differences the two address cohorts and fits the scalar prices by least squares. It reproduces the complex gains within 3 × 10⁻⁹. A synthetic common screening correction of strength 4 × 10⁻⁶ with half scale at the upper endpoint and a free offset preserves the price identity on every copy. It fails the separate fixed-chart comparison. This is a sensitivity control only.

# Does ordinary contact energy give the first-reply entropy slope?

**The signs disagree for a stationary mixture on any symmetric chord of a flat or round small ball.** An asymmetric placement can pass the same test. The comparison concerns one proposed identification of the source in G2.

## Two readings on the same preparation

Use the [Level 4 release and reference](first_replies.md#one-stationary-information-balance) on 291–290–481–483–480 with fixed exterior. These simulated trials use stationary mixtures in a common colour plane with common rotation averaging. Each stop uses a fresh copy. At the first visit 290 and 483 measure [local repeat rates](live_source.md) r and t. The four odd rates in path order are x,y,y,x with x = 3−4r and y = 3−4t. Each active odd costs π/2 radians. Every bond is active once per sweep and the common electric term cancels in differences.

Separately, H counts the nine colour outcomes conditional on the chosen active sign setting, using ordinary Shannon entropy. The eight settings in the [five-visit design](source_transport.md) give total weights 9 and 4 to outer and inner contacts. At the reference, uniform within each sign,

    δH = s(9 δx + 4 δy)/13,     s ≈ .5500725326.

This is a record of the selected measurements. The full five-holder entropy is a different reading.

Mix the [second harmonic and uniform controls](live_source.md#what-fails-on-a-live-path) in proportions 4/5 and 1/5. Do not condition on the mixture label. From the reference toward this mixture the rates change by −.019387 and +.027826 per unit admixture. Thus δ(x+y) > .00843 while δH < −.00267 nats. Absolute repeat errors .0003 leave both signs resolved since each rate difference costs at most eight times the repeat error. This assumes the stated stationary support and entropy calibration. The [test](test_chord_weights.py) also differentiates the eight histograms independently.

## A conditional geometric test

Suppose the only varying source consists of four localized contributions with one common positive conversion from active price to integrated rest energy, in a matched frame at fixed positions. Let A = w₁+w₄, B = w₂+w₃ for the [ball kernel](shell.md#conditional-observer-experiment). A modular reading would have δH = C(A δx + B δy) with one positive C. The uniform control has δx = δy > 0. Together the two directions force **A/B = 9/4** and CB = 4s/13.

Order the four contacts along a contained geodesic segment with arclengths t₁ < … < t₄. In a flat ball w = (R²−d²)/R with squared centre distance d² = b²+(t−t₀)². In a round ball of angular radius a ≤ π/2 use angular arclength and w = (cos θ−cos a)/sin a. Along a great circle cos θ is a linear combination of cos t and sin t. Thus w″ = −cos θ/sin a ≤ 0. Both kernels are nonnegative and concave, including on chords missing the centre.

If t₁+t₄ = t₂+t₃, concavity gives A ≤ B. Equal spacing suffices. Even the sign on the mixed trial fails, since A δx+B δy ≥ B δ(x+y). If separate outer and inner conversion factors are admitted, their required ratio is 9B/(4A) for A > 0. Its lower bound 9/4 is sharp as symmetric contacts cluster at an interior point. At ±3/4 and ±1/4 on a diameter of a flat unit ball the required ratio is 135/28.

For uneven spacing put h = (t₂+t₃−t₁−t₄)/(t₄−t₁). Linear interpolation gives B ≥ A−h(w₁−w₄), so positive endpoints require |h| > 5/9 to pass. A flat unit ball permits contact positions 0, √(2/3), √(5/6), √(7/8) on a radius. Their weights 1, 1/3, 1/6, 1/8 pass exactly, even as midpoints of five ordered sites. The release supplies no such survey or independent conversion. Distributed sources, additional varying terms and the physical entropy of a proper region require separate tests.

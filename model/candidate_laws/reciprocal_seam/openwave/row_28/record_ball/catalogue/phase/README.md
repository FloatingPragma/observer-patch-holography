# Can redshift reconcile these clocks?

**A common lapse cancels in each local comparison.** The [catalogue pairs](../SOURCES.md) disagree by 1.8% to 2.8% on the conversion between the uncorrected phase clock and the charged arrival clock. The same level and preparation also predict a separate phase test using the charged circuit alone.

[Reader](read.py) · [Receipt](record.json) · [Controls](test_phase.py)

## The existing counts

Within each pair take the same interval between successive free readings. Compare θ/Ω from the electric turn θ and vacuum work gap Ω against the arrival time δ from the [charged counts](../README.md#recover-a-free-field-step). If both time that interval with fixed conversion factors common to the pairs, K = θ/(Ωδ) must be constant. Any station lapse or unequal duration multiplies both times and cancels. No comparison of distant simultaneous events is needed.

| Faces | Owners | K from counts | Predicted −arg P at one and two waits |
|---|---|---:|---|
| 38077–38078 | 1360103518, 1360103513 | 1.15089–1.15684 | 7/3, 77/27 |
| 77348–77458 | 1360241572, 1360241575 | 1.12603–1.13051 | 2, 8/3 |

Use the [original simulation](../../../../row_26/catalogue_source/readings.json) with 2³⁸ trials per setting. Keep its simultaneous 99% count box, treating work and signed field sums as exact. For W = W₊ + W₋ and launch visibility V, bound −θ log V/(Wδ) by interval endpoints. The ratio K₇/K₆ is **1.01803–1.02736**. The model gives K = θ/sin θ. Discrete dispersion explains the difference. The sine-corrected times agree.

## A second test with no material hand setting

On matched displaced c5 copies supply a coherent timing control in equal superposition. It selects whether to run the same [28 booked exchanges](../../../../row_26/catalogue_source/README.md) before or after n free records. Both arms advance the field n times. The field is parked during each tour. The labels return. Supply coherent conditional bookings, identical idle references, compensated control and matter phases, and an analyser with two calibrated phases. Retain no path mark. For z = 1 and i on fresh copies record both exits of (early ± z late)/2. The two plus probabilities give the real and imaginary parts of G = ⟨late|early⟩ by doubling and subtracting one. Repeat for the inverse tour. These are predictions on the archived openings. The [receipt](record.json) pins the release manifest and input digests. No phase trials were archived or sampled.

Using the [displacement comparison](../../../../row_02/dressed_charge/PATH_CLOCK.md), a tour translates one oscillator by ±a with a² = W/(2Ω). Free evolution rotates by exp(−inθ). In the early versus late overlap the relative displacement is ±a(exp(−inθ)−1). Its vacuum overlap contributes exp(−a²(1−cos nθ)), and composition gives phase −a² sin nθ. The initial electric displacement adds opposite phases, giving G± phase −W± sin(nθ)/Ω. Consequently

    Pₙ = G₊ G₋ = exp[−(W/Ω)(1−exp(−inθ))].

Set x = −log|P₁|, y = −arg P₁ on the calibrated first branch. The supplied step 1/3 and W ≤ 7 give y ≤ 7/3 and 2y cos θ ≤ 77/27 on these two pairs. Larger, aliased advances would require a separate check. Without inputting the spatial eigenvalue,

    δ = y/W,   Ω = 2Wx/(x²+y²),   (r,N) = (x,y)/√(x²+y²).

The first comparison predicts the held P₂ with log modulus −4N²x and phase −2(1−2r²)y. The [independent oscillator calculation](test_phase.py) reproduces both signs. For any matched input the opposite displacements have conjugate expectations, so the product phase survives wherever resolved. Adding one quantum preserves it and breaks the vacuum magnitude prediction. Copying the timing choice loses the phase.

This gives the [catalogue circle](../README.md) on a confined oscillation. No shared travelling signal, proper clock ratio or physical horizon has been established.

From the research repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.catalogue.phase
d=$(printf %s "$p" | tr . /)
python3 -B -m "$p.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~

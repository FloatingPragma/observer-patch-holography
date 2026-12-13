# A transmitted charge response reverses across the first measured line

**Keep the stationary preparation and both circuits fixed.** At a probe period of 440 sweeps the mixed response is negative. At 420 sweeps it is positive. The measured lowest charge transition lies between these probe frequencies. A one-sweep trace and the two lowest charge transitions predict both signs without fitting the driven response. The local electric price remains 1/108 throughout.

[Calculation](mutual.py) · [Calibration and held readings](mutual.json) · [Checks](test_mutual.py) · [Static response](susceptibility.md) · [Low lines](twins.md)

## How to isolate the interaction

Keep the [two lowers and four colours](dressing.md#a-source-and-a-receiver-on-the-same-guide) on 14 → 32 → 35 → 34 → 73 → 53 with the same two exterior balancing colours, return paths and parked faces. Each sweep U takes three matched continuing counts including waits. Prepare the [stationary +i port](susceptibility.md#preparation-and-independent-scales) for every trial. Its probability is .501138. These are simulated follow-ups to Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

Let A = (E₁+E₅)/4 and B = (E₂+E₄)/4 for the electric cut readings in thirds. Use the first count of a sweep, when only cut 3 exchanges. Give cuts 1 and 5 the same integer circulation x, closing each through its return. Undo both before the next count. Up to a common phase this supplies exp(−iβx A) at entry, with β = 8χ and χ from the [independent contact calibration](dressing.md#predict-the-response-without-either-wave).

After n ≥ 1 complete sweeps read B. The force conjugate to the inner circulation is β B. Indeed apply ±1 on cuts 2 and 4 on separate receiver copies. Half the difference in generator prices after subtracting the known exterior contribution equals β B. This follows term by term from the electric square and the unchanged exchange term. A sharp cut reading therefore suffices. Repeat with the roles reversed. Both comparisons exclude each probe's self response.

The two pairs of guide cuts have zero direct overlap. Their **exterior paths overlap**. Applying x and y simultaneously would add a mixed coefficient −16χ from the exterior alone. This exceeds the transmitted signals below. Here source and receiver circulations never overlap in time. Each return contributes only a scalar in its own trial. The simulation includes it. The analysis assumes a reset exterior without memory.

## Frequency comparison from terminal readings

Infer the derivative Lₙ(B,A) of the mean B with respect to βx at zero by the [exact four-sine inversion](susceptibility.md#held-test-with-integer-fields-alone), using x = ±9, ±19, ±28, ±38. A and B have integer eigenvalues with range at most four. This realizes the derivative in the specified electric interpolation using only integer trials. Take the mean over the two directions Lₙ = [Lₙ(B,A)+Lₙ(A,B)]/2. Define the reactive response

    R(Ω) = lim as r ↑ 1 of Σₙ≥₁ rⁿ cos(nΩ) Lₙ.

This is the in-phase, reciprocal component for a periodic source in linear response. Each measured delay uses a fresh copy and a single pulse. Both periods use the same impulse data. No repeated continuous drive is assumed on the registered law. The mixed coefficient of the guide response in phase units is β² R, one β from each probe.

| Period in sweeps | Ω, radians per sweep | Prediction for R | Held R | β² R |
|---:|---:|---:|---:|---:|
| 440 | .014280 | −.500787 ± .011593 | −.501827 | −.00275351 |
| 420 | .014960 | +.078624 ± .012743 | +.077480 | +.00042513 |

The prediction ranges account for all lines outside the first two at nominal calibration. The held test propagates the registered generators on the integer trials. Recording the sharp charge layout immediately before the impulse erases the transmitted response because each remaining layout acquires only a scalar phase. The tests also check the receiver price by differencing the two full visit generators.

## Predict the change before using the pulse data

Write the sweep phases as exp(−iθₐ), with fixed port populations pₐ = (1 + sin θₐ)/Z. For a phase pair define ω = θᵦ − θₐ and W = (pₐ−pᵦ) Re(Aₐᵦ Bᵦₐ). The ordered derivative is 2 Im ⟨U⁻ⁿ B Uⁿ A⟩. Averaging directions gives −2 Σₐ<ᵦ W sin(nω). Summing the two geometric series yields

    R(Ω) = −Σₐ<ᵦ W sin ω / (cos Ω − cos ω).

Both A and B reverse under reflection. On the simple spectrum they have zero diagonal means. The [stationary trace identity](susceptibility.md#why-a-single-sweep-suffices-for-prediction), polarized between A and B, gives R(0) = Re tr(U A B)/Z = −.24748241. It needs only the fifteen one-sweep returns on sharp layouts.

The low pairs give (ω, W) = (.01467471, .00009726263) and (.01676899, .00005340848). Their frequencies and products come independently from unpulsed copies. For each pair prepare the normalized sum with relative phases 1, −1, i, −i. For A and B subtract the second mean from the first and add i times the fourth minus the third, all divided by two. This gives the off-diagonal element. For A repeat after one sweep and take the negative argument of the ratio. The stationary populations follow from the one-sweep phase comparison on each member. The [same end readers](twins.md) independently recover both frequencies.

Add only those pairs' changes from zero frequency to R(0). All remaining gaps have circular magnitude above .116 on this source. The static coefficient of each pair obeys |W cot(ω/2)| ≤ 2 |Aₐᵦ Bᵦₐ|/Z. By Cauchy–Schwarz and tr A² = 8, tr B² = 16 the sum of these absolute coefficients is at most √128/Z. The omitted change is therefore bounded by

    (√128/Z)(1−cos Ω)/(cos Ω−cos .116).

Removing just the first transition from the full sum makes R at period 420 fall below −.25. This is an algebraic control on the explanation of the reversal. No mode is removed from the actual pulse experiment.

## Finite stops and accuracy

Average partial sums through a random final delay M. Begin with ten independent uniform draws from 0 through 127, summed. For each of the four small frequencies δ = ω ± Ω from the two measured lines, add an independent draw from 0, m, 2m with respective weights proportional to 1, −2 cos(mδ), 1, where m = ceil(π/(2|δ|)). These weights are nonnegative and their characteristic function vanishes at δ. Hence the geometric tails for both low pairs vanish in the average at the calibrated angles. The maximum delay is 10,706 or 14,230 sweeps.

For all other pairs the shifted gaps exceed .101 in circular magnitude. Put t = sin(.101/2). Each omitted geometric sum has magnitude at most 1/[2t(128t)¹⁰]. Since Σ |W| ≤ ‖A‖ ‖B‖ ≤ 2, the response error is below 4 × 10⁻⁷. With absolute line errors 10⁻⁹, a low-frequency draw's characteristic function changes by at most m × 10⁻⁹. Use m ≤ 5507, |δ| > .00028 and total low |W| below .00016. Both tail errors together stay below .000007.

The receipt stores delay-weighted sums for both directions, negative then positive pulses, rounded to six decimals. The absolute delay weights sum to less than 4,530. The [sine decoder](susceptibility.md#resolution-and-limits) has weight norm below 6.24 and error below .00000631 for β error 2 × 10⁻⁸. The stored sums have magnitude below 13. At absolute error 10⁻⁷ per terminal mean, the resulting error on R including rounding and tails is below .003. In the prediction, allow 10⁻⁵ on R(0), 10⁻⁷ on each low W and 10⁻⁹ on each low frequency. Since |cos Ω−cos ω| > .000004, the frequency factor for each change is below 4,420 in magnitude and its derivative below 2 × 10⁷. This costs less than .001 extra. These are conditional sensitivity requirements, assuming the stationary preparation, parity, gap floor and clock calibration. No finite sampling precision is claimed.

This resolves a frequency-dependent interaction mediated by a **specified stationary preparation** at fixed geometry. These are transitions within that inventory. Their identification with a threshold set by the lightest physical charged excitation of the model remains open. Neither a change of the bare coefficient nor universal running follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.mutual" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mutual"
~~~

Omit `--mounted` for the deposited inputs.

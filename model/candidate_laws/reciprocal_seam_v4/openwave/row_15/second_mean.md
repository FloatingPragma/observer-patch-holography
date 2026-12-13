# Can a two-sweep reference separate the original N and P preparations?

**Yes in a signed correlation with the reference's measured duration.** Every coherent N input exceeds every coherent P input by more than 3.50 × 10⁻⁶ radians per sweep for one quarter-turn setting. Removing the quarter-turn gives overlapping ranges. The sign of this detector reading depends on the interferometer convention. It cannot order two rest energies.

The same calculation puts a lower bound of **.0544 radians per sweep** on the root mean square of the conserved duration omitted by the [one-sweep projection](local_mean.md), over the full inventory. The omitted term on an individual localized input is still unknown.

[Rates and bounds](second_mean.json) · [Calculation](second_mean.py) · [Tests](test_second_mean.py)

## What the two copies measure

Use the [same signed preparations and randomized reference](local_mean.md#one-signal-and-one-reference) on the path from 1557806156 to 1557806862. Release `20261203-electric-seams-v1` supplies the Level 202 wiring. The receipt identifies the manifest and input records. The companion and both vacancies remain mobile, the exterior is zero and the faces are parked. Four matched continuing counts make a sweep U. These are simulated follow-ups with supplied phase control and copies.

Compare **two** sweeps of the signal against two sweeps of the reference, eight counts on each moving arm with a matched bypass for the other copy. Put z = i on the signal arm. Retain both ports s = ±1. Discard the signal. Measure the [reference price D](stationary.md#prepare-and-record-two-answers) on fresh terminal trials, summing four visits and subtracting D₀(K), the randomized mean for the chosen reference sector. Multiply by s and average over all trials. The resulting expectation is

    T(z) = Re(z ⟨U²⟩signal c₂*),        c₂ = τ((D−D₀)U²).

Here τ is the normalized full trace. As in the one-sweep comparison the reference conditioned on the port commutes with U. Its price expectation therefore equals that of the conserved duration P, even with an arbitrary number of extra complete sweeps between the port and price tests. The signal can likewise wait any number of whole sweeps before the comparison. Neither port is a measurement of P on the signal itself.

| Preparation | T(i), millionths of a radian | T(1), same units |
|---|---:|---:|
| N, all three minority amplitudes | 8.735 to 11.983 | −10.681 to −1.021 |
| P, independent amplitudes | −21.125 to 5.197 | −16.085 to −4.354 |

The two quadratures were compared after inspecting the calibration. Reversing the port assignment reverses the sign. An unknown common phase of the two sweeps cancels. Marking which copy moved erases the signal. The scale comes from the reference's electric and exchange readings, with no baryon target supplied. The result supplements the [phase ordering and its adverse controls](mass_order.md).

## A pair of coherent splits with exactly the same first return

Use the second and fourth of the sixteen central columns, in the [calibration order](phase_price.md), and prepare their normalized sum with relative phase +i or −i. Their site words are `115140015114` and `115140041511`, where 0 denotes vacancy, 1 a colour seat, 4 an upper and 5 a lower. Each arm contains the same two colour determinants. Both preparations have identical sharp position, charge and electric distributions.

There is no cross amplitude in a single sweep. Across every cut from 7 through 10 the upper count would have to change by one. There is just one upper to the right of the vacancies. Neither it nor another upper can cross bond 6 because the initial and final upper counts on the left agree and that bond acts only once. The right upper would therefore have to visit bonds 7 through 10 in strictly increasing or decreasing order. The actual visit layers are 2, 1, 2, 3. Neither traversal fits. All one-sweep phase readings consequently agree on the two signs.

With two sweeps the same T(i) gives +2.6934 and −6.3090 millionths respectively. Coherence now matters. A record distinguishing the two preparations' constituent words removes their cross term. This comparison distinguishes particular alternatives. [Other coherent inputs](../row_13/joint_score.md) still obstruct uniform separation of the compact and split classes.

## Two different uses of the second moment

First calculate c₂. Within each K sector, cyclicity gives

    τₖ(D U²) = (i/2) ∂d τₖ(U(d)²) at d = 1.

The factor 1/2 counts the two differentiated sweeps. Use the [disjoint crossing expansion](local_mean.md#a-short-calculation-of-the-missing-second-moment). For each path the program records the sum of the eight squared-cut costs before exponentiation, every unequal pair's transfer or stay with its signed detuning, and the rotation words on the colour and neutral ranks. It differentiates these factors by the product rule and takes the three neutral traces separately. The combined centered result is .0007649555 + .0008630153 i. The tests check a central difference on varied layouts and the independent undifferentiated trace. The derivative is a calculation of the registered visit measurements. No adjustable visit duration is needed to perform the measurement.

Second use tₖ = τₖ(U²) without differentiating. For A = (Re U, Im U), write μₖ = τₖ(A) and form

    Gₖ = ½ [[1+Re tₖ, Im tₖ], [Im tₖ, 1−Re tₖ]] − μₖ μₖᵀ.

The pooled coefficient β in the one-sweep estimate P₁ need not solve the separate normal equations. In fact the two covariances of P−P₁ with A−μₖ in each sector are

    eₖ = τₖ((D−D₀) A) − Gₖ β.

They are approximately (.01896,−.03238), (.00534,.00306) and (−.05393,.05559). The [sector records](residual.md) give the first term. Projecting the omitted observable separately onto the centered quadratures in each sector proves

    τ((P−P₁)²) ≥ Σₖ wₖ eₖᵀ Gₖ⁻¹ eₖ,       w = (1/3, 1/2, 1/6).

The square root of the right side is .054559 at the deposited values. This bound concerns the entire inventory with trace weights. It does not propagate a mass or a binding estimate to a selected nine.

## Precision

Allow 10⁻⁷ absolute error per [return port](phase_price.json) and 10⁻⁸ per component of c₂ including calibration. For either three-input space the resulting error in T is below 16 × 10⁻⁹ by |⟨U²⟩| ≤ 1, the 3 × 10⁻⁷ entry bound and |c₂| < .00116. The [integer test](test_second_mean.py) rounds c₂ to ten decimal places within this budget and verifies strict nominal bounds of 8.735 and 5.197 millionths by leading minors. The stated separation allows both errors. Direct estimates of the signed price would also require resolving a few millionths of a radian in ensemble means. This is a precision requirement, with no finite trial count assumed.

For the independent omitted-component bound use the [earlier precision budget](local_mean.md#resolution-and-rival-preparations) also on each sector's two-sweep moment and first covariance. Each ‖eₖ‖ then changes by less than .000004, using ‖Gₖ‖ < .501 and ‖δβ‖ < .0000032. The tests lower each norm accordingly and divide the weighted sum of squares by .501.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.second_mean"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_second_mean"
~~~

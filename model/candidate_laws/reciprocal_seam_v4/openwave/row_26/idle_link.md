# Two electric phases test a radial ruler inside one face

**At the same wait, 290 can compare an electric phase of 3/108 radians toward 291 and 5/108 toward 481.** The phase accumulated before the wait differs by .4041 radians on the outer link between two preparations. The increments across the wait stay fixed. This distinction tests a spatial identification without requiring the proper duration of a count.

[Simulated readings](idle_link.json) · [Calculation](idle_link.py) · [Checks](test_idle_link.py) · [Source comparison](stationary_pair.md) · [Conditional shell calculation](../row_27/equal_shells.md)

## 2a · What the three holders measure

Use the [Level 4 chart](shared_relays.md) from release `20261203-electric-seams-v1`, seed 2026120113. The receipt pins the archive, manifest and source tables. Start with the correlated reference, ψ or its erased control on 291–290–481–483–480. Leave the exterior and stocks unchanged, including the vacancy at 482 and the colour at 288. Enrol one additional [verified bridge](junction.md), 483–482, with electric reading 6 outward from 483. These are prepared follow-ups.

The [registered release](../../SPEC.md#the-local-comparison) visits the same A and B pairs as before, then C on 483–482, repeating ABC. Up to count two the added edge contributes only a common phase. Opening it at three lets the vacancy enter **without an injection or a measurement in flight**. After this the five-holder source need no longer be stationary. The holders count continuing records from release, waits included. Every terminal setting uses fresh copies and keeps all attempts.

* A sharp vacancy first reaches 290 at count five with probability .12481836 and 291 at seven with probability .06240499. These are first possible arrivals, measured on separate trials. The first path in each case is unique and all colour operations beside it preserve the norm.
* At eight and nine each of the pairs 291–290 and 290–481 tests the four [joint rays](charged_transport.md) (|left⟩+w|right⟩)/√2 for w = 1, −1, −i, i. Left and right denote the vacancy, with the same colour at the other end. Include the corresponding electric write. Sum over colours, count all other outcomes as misses. This needs calibrated coherent terminal analysers, with a common phase convention across counts. Either sharp charge or a field-only record would miss the interference.
* Form Z = (P₁−P₋₁ + i(P₋ᵢ−Pᵢ))/2. This is the sum of left amplitude times conjugate right amplitude with matching exterior records. Each phase increment is arg(Z₉/Z₈). Use the branch near zero.

| Launch | Outer arg Z₈ | Outer increment | Inner increment | Vacancy at 291 after 10 |
|---|---:|---:|---:|---:|
| Reference | 2.164620 | .02777778 | .04629630 | .30360517 |
| ψ | 1.760493 | .02777778 | .04629630 | .31526231 |
| Erased | 1.931257 | .02777778 | .04629630 | .29333763 |

The ninth visit C touches none of these three holders. The paired alternatives differ only on their own link. In the order left, right the readings are (1,2) or (2,3) in thirds. Every other operation is common and cancels on summing over the unmeasured exterior. The native electric factor exp(−iE²/108) gives exactly Z₉ = exp(iφ) Z₈ with φ = 3/108 or 5/108. This holds for arbitrary incoming colours and coherences, including all unlabelled mixtures. The two rates require nonzero Z. For the entire reference-to-ψ segment Im Z₈ exceeds .106 on the outer link and .170 on the inner one. The [transverse survey](word_ranges.md) cannot separate these holders on face 105. Here the electric comparison uses longitudinal writes carried by matter.

### Held result and two controls

Predict the tenth sharp hit from the outer Z₈ and separate sharp probabilities a,b of vacancy at 291,290 at nine. Take the first row (u,v) of exp[−i(diag(1,4)/108 + (π/4)(I−swap))] on the two alternatives. The hit is

    |u|²a + |v|²b + 2 Re(u conjugate(v) exp(iφ) Z₈).

All other local gates commute with this turn. The test propagates all 1,458 words and checks ψ independently by the native sector evolution. For an apparatus control add .01 rad to the outer left alternative only during C. Both ninth sharp readings stay fixed, the outer increment increases by .01 and ψ's tenth hit drops by more than .000297. Erasing ψ's launch coherence changes that same hit while leaving both increments intact.

Rates in the receipt have unit 10⁻¹¹. At absolute error 10⁻⁵ per hit including numerical and calibration errors, |Z|>.12 on all three preparations implies increment error below .000236 rad. The two-preparation log ratio change of the two increments costs less than .028 on the stated branch. The held hit costs at most (1+√2) times the individual rate error for exact gate calibration. These are instrument requirements. A finite interval alone gives no derivative.

## 2b · A test of one proposed spatial calibration

Test the [equal shells](../row_27/equal_shells.md#2b--from-the-regional-responses-to-the-ray) for admixture toward ψ at the reference. In that notation E=(4,28,68), both means are 16 and every sweep-averaged pressure change vanishes. Grant the matched-volume, monotonicity and static linear response hypotheses there, a regular centre, and the following **additional** identification.

Place 481, 290 and 291 at fixed areal coordinates x=0,1,2. Model each link as an ideal narrow radial tube carrying uniform electric flux with a fixed proper cross section along its length. Its local quadratic field energy per proper length is proportional to flux squared divided by that section. Ignore end corrections. Use a common interval measured by 290 and static redshift to express the integrated phase. Thus, up to fixed link factors and a possibly preparation-dependent **common** factor, φ divided by the difference of squares should be proportional to

    ∫ (N(x)/N(1)) (dℓ/dr) dx

on the corresponding unit interval. This requires the same source response during the probe as on the undisturbed five, including negligible differential back action and no other varying phase. The six-holder trial has yet to justify that transfer.

Write δ for the derivative at zero admixture. In units of the positive shell coefficient κ, the integrand changes by h+n with h=m/x and n(1)=0. The radial equation n′=m/x²+xp gives

    h+n = (xn)′ − x²p.

On [1,2], m=16 and p=0, so h+n=16. On [0,1] the integral is zero whenever ∫₀¹ x²p dx=0. This follows if the linear pressure map from the same five averaged readings holds **through the centre**. Alternatively under the pressure moment hypothesis and annular null sign, p=0 in the annulus and P₂−P₁=(3/2)∫₀¹ x²p dx=0. No inner density profile is needed. The test also checks one regular example.

The proposed ruler therefore predicts **δ log[(φ_outer/3)/(φ_inner/5)] = 16κ**. The registered wait gives exactly zero. Any continuous fixed winding choice also has zero derivative. The common clock conversion cancels. This rules out the conjunction for positive κ. For example, permitting the outer tube's cross section to increase with fractional slope 16κ cancels the discrepancy. A changed source after the opening, different spatial weighting or an uncalibrated phase reference also leaves the inference open. These comparisons supply no proper distance, absolute coupling or verdict against gravity.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.idle_link"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_idle_link"
~~~

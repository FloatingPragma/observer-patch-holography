# Can a moving comparison be one freely falling point?

**A single coherent preparation crosses the same fixed threshold three times in four ordered readings.** A timelike geodesic in the proposed de Sitter chart can cross it at most twice. No assignment of elapsed times or fixed change of receiver centre repairs this comparison. This tests the identification of an ensemble reading with the position of one free probe.

[Four observations](free_pilot.json) · [Independent v4 replay](free_pilot.py) · [Controls](test_free_pilot.py) · [Algebra in Lean](ThreeCrossings.lean) · [How two instruments compare ranges](paired_ranges.md)

## 2a · One signal and a fixed reference

Use Level 202 radius 3,000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies two ordered arms. The receipt lists the enrolled offsets in A–G order. This is a simulated follow-up. All preparations and terminal instruments are supplied. The paths use the ordinary equal-charge v4 half exchanges with no intervening observations. The order on each path is AB and EF, then DE and FG, then CD, then BC. Count continuing writes including waits from release.

On the left prepare one mark coherently on EF. With background 1 and private answers 2,3 the components are i/√2 on E2 and 1/2 on each of F2 and F3. Keep no which-site record. On the right use the same preparation with phase 1 instead of i and take F after five writes as a fixed pilot. This tap contains colour 2 with probability 1/4 and no colour 3. On fresh copies choose D or F on the left by a fair draw. The two tap sites allow a mixed private answer even on this one pure preparation.

After each stop route the chosen outputs by booked whole exchanges to opposite ends of the first four-holder detector with two fresh backgrounds between. Take its three free writes. Holders 1597173313, 1597173634, 1597173646 and 1597173647 compare presence bits. Let B count two marks and C count the alternating patterns 1010 and 0101 per trial. Keep all other outcomes. On the two-mark input the alternating effect is (I−Swap)/8 by the four-holder propagation in the reader. Thus S=1−16 C/B is the scalar product of the Bloch vectors of the trace-one conditional answers. With this pilot it is the difference of the two conditional colour frequencies. The test can use the raw sign of B−32 C, with no coordinate fit.

| Left stop | Predicted S | Two marks in simulated draws | Alternating | Sample S |
|---:|---:|---:|---:|---:|
| 7 | .33333 | 785,785 | 33,151 | .32499 |
| 15 | .67683 | 1,026,034 | 20,435 | .68134 |
| 19 | .07796 | 415,155 | 24,041 | .07346 |
| 23 | .63991 | 1,163,161 | 26,234 | .63914 |

These are independent binomial draws from the predicted rates, 2²⁵ attempts per setting. Conditional on B's count b, the alternating count is binomial. Intervals of half-width .0085 around each observed C/B preserve all signs about 1/32. Their simultaneous noncoverage is at most 8 exp(−2×400000×.0085²) < 10⁻¹². This covers sampling under the stated law. It does not estimate systematic error. The ideal contrasts tolerate .139 absolute error per S. Removing the second component of the launch leaves the pilot comparison constant. The [direct replay](test_free_pilot.py) also obtains the same rates from scalar exchanges without the sector matrix.

## 2b · Why changing the clock cannot help

Test the static-patch identification of the recovered ball coordinate v with areal position divided by horizon radius. In a hyperboloid realization use units of the common radius. The three spatial embedding coordinates are exactly v. A timelike geodesic Y(s) on Y·Y=1 in signature (−++++) has normal acceleration. Differentiating twice with Y′·Y′=−1 gives Y″=Y. Thus

    v(s) = a exp(s) + b exp(−s).

This is the [hyperboloid description of de Sitter geodesics](https://arxiv.org/pdf/1602.07111#page=7). The parameter s is proper time in radius units. Only its order is used. A null geodesic has affine embedding coordinates and obeys the same crossing restriction.

A fixed invertible two-answer filter acts linearly on the unnormalized four components of the frequency matrix. Dividing by its positive transmission gives a ratio of affine functions of v for each pilot contrast. This includes a fixed rotation, a change of centre by the hyperbolic coordinate map and a fixed detector efficiency. Put t=exp(s). Multiplying numerator and denominator by t gives quadratics in t. Subtracting any fixed threshold leaves the sign of a single quadratic. The [finite proof](ThreeCrossings.lean) excludes either strict alternation for four ordered t with positive denominators. Clock offsets, uneven gaps and overall units disappear. A different filter per stop could change the result.

### Comparison to the earlier moving releases

The [two-arm experiment](paired_ranges.md) used a hidden fair choice of AB or EF and nine preparations. We took the F5 pilot at stops 7,11,19,23 for each preparation. Both the first detector and a separate detector on the second arm, with first private amplitude attenuated by 1/2 on each input, reject the single-geodesic interpretation in all nine cases. For this retrospective test use the midpoint of the largest first or third contrast and the smallest second or fourth contrast, separately per case and detector. Margins exceed .0306 and .0462 respectively. These are calculated probabilities on a 10⁻¹² grid. The independent replay uses the original launch parameters and both contact orders and agrees on B and C within 4×10⁻¹². The fourth-sign criterion applies to every threshold. The threshold .5 in the single-launch test was chosen after exploration.

**Scope.** These are matched repetitions sampled at different ages. The detector follows a selected pair of output wires. A mark can spread over other wires, scatter and return. There is no record tracking the same localized carrier between the four sightings. Unforced evolution of this guide does not make its conditional mark coordinate a freely falling point. The test leaves open de Sitter geometry from other records, a field interpretation of these readings, and motion under interactions. It gives no independent gravitational acceleration. The [local clock comparison](timing_radius.md) uses a different detector. The [longer guide](flight_edges.md) reproduces the alternation before any possible wall reflection, even as the packet mean keeps moving in the same direction.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.free_pilot"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_free_pilot"
# Optional working-file verification
.venv/bin/python -B -m "$m.free_pilot" --verify model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
~~~

# Which changes of gain would home 0 see?

**2a → 2b.** The same seam is measured twice across a write boundary. Those reports disfavor a gain jump at each commit. A second comparison measures the conversion from rate to position change *within* a write. The early and late records admit one constant conversion. They exclude the two proposed exponential changes even with the overall scale free. Both tests concern native meter units. The [conformal ambiguity](README.md#which-comparison-is-missing) survives.

[Reader](gain.py) · [Receipts and results](gain.json) · [Small controls](test_gain.py) · [Measurement equations](../FIELD.md#one-pass-and-one-clock)

## Same difference across two versions

Home 0 checks the active packets delivered in three separate 1,280-home preparations. Source versions count the originating homes' repair writes. The receiver finishes collecting them at local versions 267, 145 and 214. Reports are used once per seam. There are no new pulses or measurements in this analysis.

For each seam let Z be its closing report and Y the next opening average (lo + hi)/2. Both concern the same position. Test a common ratio r between the two gains, allowing an arbitrary signal X for each pair,

    Z = X + ε,       Y = r X + η.

The [Gaussian pointer model](../FIELD.md#one-pass-and-one-clock) gives independent imprecisions of variance 1/s = 12 in recorded units. This remains the noise convention for the changed-gain hypotheses. As a check, the observed mean square of (lo − hi)/2 is 11.979, 11.998 and 11.996. Assume these imprecisions do not drive later signals. Conditional on the signal path and the allocation contrasts, U = Y − r Z is centered Gaussian, independent of V = Z + r Y, by zero covariance. Distinct pairs use separate reports. Thus the score

    Σ U V / √[12 (1 + r²) Σ V²]

is standard normal under the specified ratio. X never enters the calculation. The alternatives use the rounded large-pair scale R = 35.77 writes from the [earlier area check](README.md#an-area-test-on-the-version-links), as two concrete changes of meter gain.

| Seed | Pairs | r = 1 | r = exp(1/R) | r = exp(−1/R) |
| --- | ---: | ---: | ---: | ---: |
| 1804 | 420,480 | 0.134 | −13.111 | 13.378 |
| 2804 | 186,240 | −0.320 | −5.991 | 5.351 |
| 3804 | 318,720 | 1.198 | −8.650 | 11.046 |

Even a simultaneous two-sided 5% test over the nine scores, with Bonferroni cutoff 2.78, rejects both changed ratios on each preparation. A gain tied to the common boundary event multiplies both copies alike. This comparison cannot detect it.

## How much motion does one recorded rate predict?

Write D = Z − Y, now using the opening and closing **of the same pass** t. Let P be the signed corner rate reports, B the recorded oriented incidence with the [area convention](../FIELD.md#one-pass-and-one-clock). Test the within-pass coefficient hₜ using

    D − hₜ B P = ε₂ − ε₁ + B ζ − hₜ B η.

This eliminates the intermediate momentum including the actual load impulse. Here the two difference imprecisions have variance 1/s each, the position disturbance ζ has variance s/2 and the rate imprecision η has variance 1/(2s). Keep these independent noises fixed across the timing alternatives. No spatial frequency or continuum field equation is fitted.

In public edge order greedily keep seams with two regular corners, skipping both corners once used. This gives 298 disjoint pairs. On them take the vector wₜ of the previous pass's BP, normalized to length one, zero elsewhere. Its sign and relative weights use only previous measurements. Since the selected rows of B have squared length two and are mutually orthogonal, ‖Bᵀwₜ‖² = 2. Hence

    wₜ · (D − hₜ BP)  has variance  2/s + s + hₜ²/s.

The projection is centered Gaussian conditional on all preceding readings and the full allocation contrasts. Its law is independent of the previous weights. Successive projections therefore have independent Gaussian errors at the true deterministic hₜ. The allocation contrasts determine the stop together with the opening and priorities. They are independent of the imprecisions and disturbance here. Conditioning on them justifies using the available intervals without treating a stop selected by a pointer amplitude as harmless. No such amplitude enters this stopping rule.

Use the earlier diamond comparison's source versions 29–34 and 63–68, giving 18 pass projections per window over three settlements. For hₜ = c f(t), define A = Σ wₜ·D, C = Σ f(t) wₜ·BP, with sums within one window. Retain c exactly when

    |A − c C| ≤ 2.63826 √[n(2/s + s) + c² Σ f(t)²/s].

This inverts a Gaussian test for each fixed scale. The denominator includes rate noise. The critical value uses a two-sided 5% Bonferroni allowance over six window and shape comparisons. The table gives the resulting scale intervals. These nominal statements apply to the specified comparisons under the instrument model. The records were reused in an exploratory analysis.

| Shape f(t) | Early c | Late c | Common c |
| --- | ---: | ---: | ---: |
| 1 | 0.301–0.401 | 0.315–0.390 | 0.315–0.390 |
| exp((t−48.5)/R) | 0.482–0.643 | 0.195–0.242 | none |
| exp(−(t−48.5)/R) | 0.187–0.249 | 0.506–0.626 | none |

The supplied 1/3 lies in the overlap for constant conversion. In a constructed control with increasing conversion, the increasing shape recovers 1/3 and the constant shape has disjoint intervals. Other shapes and slower variation can agree with these records.

## What remains to measure

These comparisons test a change between two copies of one signal, and a change in the observed rate-to-displacement relation. They do not distinguish metrics that predict identical reports after compensating changes of scalar gain, rate units and lapse. In particular neither exponential pattern is a necessary prediction of de Sitter space without an independent identification of these units.

A further comparison needs a calibrated reference that constrains this freedom. For example, bring the same stable local frequency standard through both measurement windows, count its cycles between identified commits and compare the scalar detector against an independently reproduced local source in those units. Establish the standard's stability and the source coupling without using the return being tested. A held pair of return lags on the same observer could then test the [covariance ratio](README.md#a-joint-prediction-that-would-discriminate), subject to its field and trajectory premises. A second copy of the append hand driven once per write would retain the ambiguity.

Run `python3 -B -m model.candidate_laws.unison.diamonds.gain` from the repository root to verify the receipt. Add `--write` to regenerate it.

# Can the lowest charge line predict a sign change?

**The sign pattern changes even at fixed lowest line, sharp input frequencies, acceptance rate and local electric price.** One extra exchange comparison on two positive reports predicts which pattern will occur on this family. The two mobile lowers meet the same electric gradients throughout.

[Predictions and held pulse data](charged_onset.json) · [Calculation](charged_onset.py) · [Controls](test_charged_onset.py) · [Original pulse experiment](mutual.md) · [Earlier population bounds](port_minimal.md)

## Keep the charge motion available

Use the same six holders 14 → 32 → 35 → 34 → 73 → 53, three matched continuing counts per sweep, two held balancing colours and parked faces as in [the original experiment](dressing.md#a-source-and-a-receiver-on-the-same-guide). The wiring comes from Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. Give the four moving positive reports the colour inventory 1,1,2,2 and retain their six possible orders coherently within each prepared component. Every charge layout has its own electric writes.

Number the positives in their instantaneous path order. On these six colour orders let J be the sum of all six transpositions of positive ranks. It commutes with each transposition by permutation symmetry. An exchange with a lower preserves the rank order and the electric phase reads only charges. Thus every visit, circulation and charge detector preserves the J spaces. The sum has eigenvalues 0,2,6 with dimensions 2,3,1. Within each space take the normalized projector, independently of a uniform mixture of the fifteen lower pairs. This supplies three stationary preparations. Permuting ranks relates any two orders, so the diagonal of each normalized projector is uniform. **Before selection every one of the 90 sharp words has probability 1/90**, even after waiting any number of complete sweeps.

On calibration copies with lowers at positions 2 and 5, the first count transfers the first lower to 3 with probability .49904627. The odd exchange probability is .45293293. The code checks these on each entire colour space. They determine g = π/4 and χ = 1/108 on the [calibrated short branch](dressing.md#predict-the-response-without-either-wave). Equal charges can still exchange different colour answers. The symmetric J=6 preparation reproduces the original response with four identical positive labels.

## Prepare the port and predict the result

Retain the [same +i comparison](susceptibility.md#preparation-and-independent-scales) of one free sweep U against the calibrated bypass. Its conditional map before normalization is (I+iU)/2. The original sharp populations need not stay equal after this selection. The tests explicitly find different selected charge histograms.

| J | Port rate r | First coupled line in radians per sweep | R₄₄₀ | R₄₂₀ |
|---:|---:|---:|---:|---:|
| 0 | .407576 | .02341507 | +.04950 | +.05104 |
| 2 | .385646 | .00639631 | −.07163 | −.08490 |
| 6 | .501138 | .01467471 | −.50183 | +.07748 |

These are source predictions for the reciprocal reactive response in [the pulse normalization](mutual.md#frequency-comparison-from-terminal-readings). The independent calculation builds each visit from the two calibrated coefficients. At lower positions l < r the electric price is 16χ(5+l−r), and each active swap of words contributes g(I−S). On each J space the smallest circular phase difference has nonzero weight in the mixed response. Four relative phases on the corresponding pair of modes give an independent electric beat over one sweep. This calibration assumes the ability to prepare those modes. No transition between distinct J spaces can enter. The line is a difference of phases at fixed inventory.

Choose prior weights x = (1−t, t(1−a), ta) in table order, with a = (r₀−r₂)/(r₆−r₂). Every mixture has the same selection rate r₀. All three tested mixtures have positive weight on every space, hence the same lowest active line .00639631. Its strength can vary.

On independent unselected copies with the lowers at the ends, test the odd exchange of the first two adjacent positives. Each pair has mean swap J/6 by symmetry. The three odd probabilities are therefore (1/2,1/3,0). This conditional comparison succeeds in selecting the end layout once per 15 attempts on average. The normalized weights x follow from three linear equations using their sum, port rate and odd probability. For a measured rate R use posterior weights xⱼ rⱼ/R. **The predictor uses neither t nor the driven readings.** The family and settings were chosen retrospectively.

## Held comparison at the original periods

Drive cuts 1 and 5, read cuts 2 and 4, then exchange the roles. The finite reading estimates the reciprocal cosine sum of the derivative of the second electric mean with respect to the first impulse angle. Multiply by (8χ)² for the mixed phase coefficient. The sign can therefore change at fixed χ. Use the original integer pulses, returns and delay weights unchanged. Their finite sum differs from the undamped R in the first table. New lines need their own finite calculation.

For each transition of frequency ω and weight W in the [spectral formula](mutual.md#predict-the-change-before-using-the-pulse-data), the finite prediction uses −2W Σₙ fₙ sin(nω) with the original delay weights f. Independently, propagate the registered pulsed first count with the complete exterior, then the free counts. The calculation pulls the terminal question back through each unperturbed sweep and contracts it with the pulsed preparation. This gives the same mean as forward propagation by cyclicity of trace. The mixed sums are rounded to six decimals before the four-sine inversion.

| t | Odd probability | Predicted finite 440 | Held 440 | Predicted finite 420 | Held 420 |
|---:|---:|---:|---:|---:|---:|
| .1 | .477004 | +.027182 | +.027181 | +.037551 | +.037552 |
| 1/3 | .423346 | −.024012 | −.024012 | +.015748 | +.015748 |
| .9 | .293035 | −.148341 | −.148341 | −.037203 | −.037204 |

All six differences are below .000004. At fixed sector calibration the inverse population matrix has 1-norm below 38. Absolute errors 10⁻⁵ in the rate and conditional odd answer cost at most .00076 in total prior weight error. With rates and absolute finite responses below .502 and measured rate above .407, the prediction error is below .00049. Using the [same decoder budget](mutual.md#finite-stops-and-accuracy), a 10⁻⁷ error per terminal mean, |Δ(8χ)| below 2 × 10⁻⁸ and the stated rounding cost below .0029 on the finite measurement. These are conditional sensitivity requirements. Drift of the source spectrum, inaccurate mode preparation and achieved counting error are outside the calculation.

This is a controlled dependence on the correlations of mobile spectators. The phase selection and comparison require supplied references. The result leaves open an intrinsic change in interaction strength and an onset set by the lightest physical charged excitation for [OW-23](../row_23/README.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -m "$p.charged_onset" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charged_onset"
~~~

Omit `--mounted` to check against the deposited chart.

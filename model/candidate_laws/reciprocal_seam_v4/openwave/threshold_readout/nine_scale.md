# At which delay does a finer electric probe give a different answer?

**The first comparison cannot tell the two patterns apart. The second can.** On the held positive nine the alternating signal changes sign when the probes move one link over. The same contact strength gives every reading. A [quadratic action](cut_action.md) predicts a separate train of pulses.

[Terminal comparisons](nine_scale.json) · [Calculation](nine_scale.py) · [Checks](test_nine_scale.py) · [Reciprocity proof](reciprocal_clock.md)

## One cut at a time

Prepare either lowest [signed nine](../row_15/nine_meter.md) with the companion at rest on seat 9. Use the ten holders 1557806147 through 1557806862 on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This simulated follow-up uses the same four visits with waits, zero exterior, parked faces and every electric write. Link 8 keeps its electric term. Number the other cuts from 0 to 7.

The two holders at j apply the supplied phase exp(iθFⱼ) to the oriented flux in thirds. They leave no record of its value. Another pair at i later reports Fᵢ. Take the mean on fresh copies, for each starting offset s, each elapsed count n from 1 to 20 and each phase. The derivative at zero is Kᵢⱼ(s,n). Sharp readout of the incident flux before pulsing makes it zero.

The mean is a trigonometric polynomial in θ with integer frequencies given by differences of initial cut values. No spread exceeds nine. For θₘ = 2πm/19, m from 1 through 9, solve 2 Σ wₘ sin(kθₘ) = k for k = 1 through 9. Multiply each difference of means at ±θₘ by wₘ and add. This recovers the exact derivative by finite Fourier inversion. The receipt gives all derivatives in billionths and one detailed example per launch. The [direct derivative](test_reciprocal_clock.py) checks every entry. The worst error from a common absolute mean tolerance ε is below 18.57ε.

## Forecast a separate experiment

[Align the visits](reciprocal_clock.md#which-delays-agree). At cuts (0,2,4,6) pulse after continuing counts (3,5,7,9) respectively. At cuts (1,3,5,7) use (2,4,6,6). Use **one** of these arrays per experiment. Their common local comparison indices are 1 and 0 respectively. They refer to separate observer appointments.

For a unit profile u across one array, apply all four phases with angles αuⱼ. On different copies, read each Fᵢ at its own appointment plus 4ℓ counts. Denote the four by four matrix of matched single-cut derivatives at lag 2ℓ by Rℓ. The predicted derivative vector is Rℓu by linearity. A source later in the service order than its target cannot contribute. Such entries also vanish by the finite contact range. Compare the weighted sum uᵀRℓu.

Use the broad (+,+,+,+), alternating (+,−,+,−) and two-block (+,+,−,−) patterns, divided by two. The second experiment propagates the native gates with all four pulses at α = ±10⁻⁵. It stores the separate means in trillionths. The central difference for every location and shape at ℓ = 1, 2, 3 agrees with its prediction within 10⁻⁷ in numerical replay.

| Launch and cuts | First return, all shapes | Second, broad | Second, alternating | Second, two blocks |
|---|---:|---:|---:|---:|
| N even | 2.449275 | 3.383793 | .147220 | 2.346737 |
| N odd | 2.449275 | 3.383793 | .147220 | 2.346737 |
| P even | 1.395767 | 1.678890 | −.208784 | 1.126440 |
| P odd | 1.373513 | 1.744868 | .445351 | 1.508715 |

At the first return each pulse can affect only its own cut among the four. The profiles have identical component squares. At the second return a signal can also arrive two links away. The cross terms enter with opposite signs for broad and alternating patterns. Moving the probes changes those terms on P. They arise from the causal response on the specified preparation.

For ε = 10⁻⁵ on single-cut means a predicted profile score costs at most 4 × 18.57ε before other errors. The small-pulse replay is more demanding. Direct mean error η adds at most 2η/|α| to its scalar score. Each phase changes the density operator by a commutator with spectral width at most 9|uⱼ|. The third derivative of the score is bounded by 9 × 18³ by the trace norm inequality and centring each output. Thus the central-difference bias is below 10⁻⁶. These are resolution requirements on fresh trials.

**Limit for OW-23.** A measured dependence on wavelength can arise from propagation and from which cuts were addressed. The [separate two-charge calibration](onset_test.md) resolves a planted change of the potential. The nine-holder comparison holds the local coupling fixed. Neither test derives a running coupling with onset predicted from the lightest charged excitation of this law.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_scale" "$p.test_reciprocal_clock"
~~~

# Two signed drifts give the vacuum rate without a matter prior

One calibrated receiver measures the change of the same spectral feature in two comoving sources. Let their present redshifts be 0.934 and 4. If the nearer line drifts to the red and the farther one to the blue, these two readings determine **one** positive vacuum rate on the spatially flat dust plus constant vacuum branch. Neither an acoustic ruler, a present Hubble rate nor a measured matter fraction is required. The [four-window calculation](WINDOWS.md) gives an independent way to infer the same number from fresh record production.

This is a conditional estimator and a falsifiable forecast for [OW-28](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L132). The example data are synthetic. OpenWave's static test permits a derivation of Λ without waiting for observations of a changing wavelength. Its unresolved premise on this route is which physical vacuum scale follows from the process.

[Design](DRIFT_DESIGN.md) · [Rational intervals](drifts.json) · [Code](two_lines.py) · [Scalar proof](TwoDrifts.lean) · [Tests](test_two_lines.py)

## How the readings identify a rate

Follow successive wave crests from the same emitter to the same receiver, using the receiver's proper clock. Let x = 1 + z be the observed wavelength ratio to a local standard. On the stated comoving interpretation dτₑ/dτ₀ = 1/x. Differentiating x = a₀/aₑ gives the [spectroscopic velocity drift](https://academic.oup.com/mnras/article/518/2/2853/6823708). Write h = HΛ > 0, M = squared present dust rate divided by h², and J = H₀. Then

    d(x) = c T d(log x)/dτ₀ = K [J − H(x)/x]
         = K h [√(1+M) − √(x⁻²+xM)].

Rates are in km/s/Mpc. K converts the bracket into cm/s per ten Julian years, using T = 315,576,000 seconds. This scales a first derivative. Include finite-baseline corrections, local accelerations of sources and receiver, line evolution, redshift error and clock drift in the actual error budget. The formal test holds the redshift labels fixed.

For x > 1 the square bracket decreases strictly with M. Squaring the positive roots puts its zero at M = (x+1)/x². For x₁ = 1.934 and x₂ = 5 the two opposite signs put M strictly between those zeros. On this interval write the observations as d₁ = h P(M) and −d₂ = h Q(M), with K included. P falls strictly to zero and Q rises strictly from zero. Their ratio runs through every positive value once. Thus d₁/(−d₂) fixes M and either nonzero line fixes h. In particular the inference does not require M = 3/7. The corresponding value of Λ is 3h²/c² after converting h to inverse seconds.

The [Lean results](TwoDrifts.lean) `drift_strictAntiOn`, `drift_zero` and `neg_drift_strictMonoOn` prove the sign and monotonicity facts. To check an inferred rate against another reading, split at its inferred M. On either side one of P or Q is no larger and the other no smaller. Thus a strict increase in **both** positive magnitudes forces a larger h. A decrease forces a smaller one (`lower` and `upper`). Continuity or the same argument with one weak comparison gives the closed bounds. A rectangle of independent error allowances, including arbitrary correlations inside the rectangle, therefore has its extrema at the two same-direction corners in positive magnitudes. If the rectangle touches zero, this reader declines the inference.

As a separate check, put qᵢ = dᵢ/K with both original signs. Solve

    [x₁²(J−q₁)²−J²]/(x₁³−1) = [x₂²(J−q₂)²−J²]/(x₂³−1) = J²−h².

The difference of the two expressions has positive leading coefficient because (x+1)/(x²+x+1) decreases. It is negative at J = q₁. Exactly one root exceeds q₁. The second expression is positive there since q₂ < 0, and the first is below J². This recovers the expanding solution with 0 < h < J.

## Quantitative controls

The [fixed-screen calculation](../fixed_capacity/README.md) at the nominal Planck length gives h = 55.26744969. With matter fraction 0.30 the two predicted drifts are +2.5117260092 and −4.7822554288. The first line alone also fits h = 41 with matter fraction 0.24989716. At ±0.01 on each line the pair admits h between 55.09236 and 55.44254. An unrecognized common +0.10 offset would shift the inferred rate to 56.02406.

The [numerical reference](../acoustic_scale/projection.json) has h = 55.77120917. At the example pair, reaching that rate requires a perturbation of at least 0.028771865 in the larger of the two line errors, with the other matter fraction free. To distinguish two hypotheses each having its own error allowance, allow less than half that separation. This comparison tests two numerical rates. A free-Λ dust model with the same parameters predicts exactly the same drifts as the fixed-screen branch.

**Uniform check over matter fractions.** Even without specifying the true matter fraction, a per-line error below 0.01433 suffices for these rates if the smaller rate's true pair has opposite signs as above. To see this put m = M/(1+M), a = d₁/h, b = −d₂/h. At a larger rate choose the rival m to preserve the signed sum d₁+d₂. This is always possible because a−b decreases through zero and the required magnitude shrinks. This choice minimizes the larger absolute line discrepancy. The two signed discrepancies are opposite and equal, and changing m moves both signed readings in the same direction.

Set A = x₁²/√(1+m(x₁³−1))−1 and B likewise for x₂. Along this fixed-sum curve the derivative of d₁ with respect to h is (1−t)a + t b with t = A/(A+B). This follows by differentiating the sum, since the signed derivatives with respect to m share the factor −Kh/[2(1−m)^(3/2)]. The [reader](two_lines.py) covers the entire closed sign interval with 1,024 equal subintervals. On each, A and B are positive and decrease. Their opposing endpoint ratios enclose t. The right endpoint bounds a from below and the left bounds b. Summing the two lower products gives a uniform derivative above 0.05691850. Multiply by the rate difference and divide by two. This precision threshold is a requirement on an instrument, with no claim of currently attained spectroscopic sensitivity.

**A wrong history can pass both lines.** Change the constant contribution to H(x)² from h² to h²x in the simulated pair. The constant reader then infers 35.76588. A held line at z = 2.5 breaks the tie. Even with 0.001 allowed on each derivative, the constant fit predicts −2.65941 to −2.65347 and the altered history gives −2.39158 to −2.38957. The third-line bound uses all attainable h and M within the two-line box, enclosed separately. This distinguishes the tested example. Three lines do not certify a unique function of redshift.

## What this says about a memory interpretation

Use the independent-draw branch of the [single-question theorem](README.md). Suppose that **all** retained information about the unrevealed loads beyond the specified public data fits the entropy Nσ of one physical de Sitter horizon. With mean error at most e the required entropy per sphere owner is bounded by

    σ > (0.93 − 91,149,111/N) [0.79628 − h₂(e) − e log 2].

Here h₂ is binary entropy in nats. This uses the same typical graph and table conditions, not a probability assigned to the released prefix. Now allow the horizon area to vary. The [static area relation](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L70) requires h²σ = π(c/ℓP)²/N in consistent units. The resulting ceilings use the nominal conversion and N = 20 × 4²⁰².

| Maximum mean error | Required σ above | h below, km/s/Mpc | Sufficient per-line error below, cm/s per decade |
| ---: | ---: | ---: | ---: |
| 0 | 0.7405403 | 41.009815 | 0.40721 |
| 1% | 0.6820126 | 42.733253 | 0.35798 |
| 5% | 0.5236898 | 48.766894 | 0.18564 |
| 8.76% | 0.4079079 | 55.256214 | 0.00032 |

The last column is specific to the synthetic 0.30 example and allows measurement error in either prediction. The [interval code](two_lines.py) bisects on the maximum same-direction perturbation, then halves the separation with allowance for rounding. Square roots use integer brackets at denominator 10³⁸. The numerical limits refer to the nominal constants and to the formulas stated here. A real comparison must propagate the calibration uncertainty, especially at the smallest gap. If the drift data require a larger h, reject that combination of access and horizon assumptions. No verified observation says late observers retain this list. Neither lossless renewal in the archive nor success of a calibrated drift reader would by itself establish the screen-horizon identity.

## Replay

From the research repository with the project Python and Lean environments, run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/late_query
m=model.candidate_laws.reciprocal_seam.openwave.row_28.late_query
python3 -B -m "$m.two_lines" | diff - "$d/drifts.json"
python3 -B -m unittest "$m.test_two_lines"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/TwoDrifts.lean")
~~~

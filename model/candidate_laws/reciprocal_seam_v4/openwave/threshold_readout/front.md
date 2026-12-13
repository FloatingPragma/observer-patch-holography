# How much electric response can a sharp charge reveal?

**A single late return at holder 14 distinguishes the correct signs from 2,047 alternatives that agree on every first arrival.** Earlier arrivals then give the entire signed response of the eleven cuts. The inferred electric price is 1/108 at every measured wavelength. A control changes one combination of cuts by 25% while preserving every price inferred from the sum of the spectral lines. The charge detector catches it.

[Sharp frequencies](front.json) · [Calculation](front.py) · [Integer checks](test_front.py) · [Earlier coherent reading](mixed_scale.md) · [OW-23](../row_23/README.md)

## One launch direction

Use the [same balanced path and exterior](mixed_scale.md#preparation-and-rulers) on Level 1 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The wiring is archived. These are simulated follow-ups. Release the first N = 6 or all 12 holders.

    14 → 32 → 35 → 34 → 73 → 53 → 55 → 54 → 57 → 77 → 79 → 76

Start the lower sharply at 14 among identical colours. On cut j from site j−1 to j start at −2+uⱼ in thirds. Close each signed integer increment by its recorded return path. These paths may share exterior edges. Their fixed price is common to all locations during each flight. Use fresh trials, aligned continuing counts including waits and no intermediate marks. The sole terminal question is which holder reports the lower.

For each j read its frequency pⱼ at the first count when it could arrive. These counts are 3, 5, 7, 8, 9 on six holders, continuing with 11, 13, 14, 15, 17, 19 on twelve. Put p₀ = 1. There is one route to each first arrival. Missing any earliest crossing delays it a whole sweep. Between consecutive earliest crossings the incoming site has no further contact, only phases. Therefore the ratio pⱼ/pⱼ₋₁ gives the exact single-visit transfer probability. The counts and ratios use different copies and include every miss.

## Recovering the signed price

Allow a separate exchange rate gⱼ for each contact and a fixed position price paid at every count. Let its rightward difference across each cut be 8hⱼ, with

    h(u) = b + K u.

Allow all entries of K and all offsets b to be unknown. A quadratic electric cost Eᵀ K E with symmetric K and fixed linear terms has this form because moving the lower adds four to one cut. The inference also applies to affine gradients without assuming symmetry or a positive sign. Any common price at a given u is invisible.

Calibrate gⱼ on separate empty, zero-field copies with one neutral upper initially at 14. Its first-arrival ratio is sin²gⱼ. Assume the [same exchange](../../SPEC.md#the-local-comparison) for both tags, 0 < gⱼ < π/2. In the charged experiment the ratio is

    τ = gⱼ² (sin ω / ω)²,     ω² = gⱼ² + 16hⱼ².

This decreases strictly with hⱼ² for ω < π. Invert for F(u) = hⱼ(u)² on each row. Use m = N−1 cuts, r = (1,…,1) and eᵢ the unit vectors. Take 2m+1 settings, zero, ±r and eᵢ ± r for i < m. Orient the row provisionally so z = Kⱼ r > 0. Then

    z² = [F(r)+F(−r)]/2 − F(0),
    bⱼ = [F(r)−F(−r)]/(4z),
    Kⱼᵢ = [F(eᵢ+r)−F(eᵢ−r)]/(4z) − bⱼ,
    Kⱼₘ = z − Σᵢ<ₘ Kⱼᵢ.

If z vanishes use a different reference. Simultaneously negating the offset and every entry of any row leaves every first arrival invariant even on new settings. This ambiguity is exact.

**One more question.** At u = r ask holder 14 for the lower at count 45. For each row orientation accumulate the reconstructed differences from the left endpoint and apply the calibrated two-site rotations, including all waits. The chosen count was explored on the model. On these records only the all-positive orientation fits.

| Holders | Choices | Return frequency | Closest rival | Reversed cuts in rival |
|---:|---:|---:|---:|---|
| 6 | 32 | .23709584 | .23345356 | 4 and 5 |
| 12 | 2,048 | .57128265 | .60680138 | 10 |

Both lengths give gⱼ = π/4, b = 0 and 108 K = I to numerical precision. This includes off-diagonal responses that one weighted sum of lines cannot fix. One late frequency is sufficient for **these data**. Other paths, gains, signs or stop times may give coincidences.

## Held waves and a control missed by every trace price

Use the [neutral ruler](extent.md#results-with-a-separate-ruler) to translate the recovered matrix to the whole path sine basis. Reserve the three integer waves of the [earlier experiment](mixed_scale.md#preparation-and-rulers) and their negatives from the inversion. Predict each holder's frequency after 30 counts. The table shows the far endpoint at positive sign. The receipt retains both signs and all holders. Computed forecasts and direct releases agree within 10⁻⁹. No phase detector enters the inversion. The same predictions reproduce the earlier relative spectral lines on the specified lift.

| Wave | 53 on six | 76 on twelve | 53 with altered price | 76 with altered price |
|---|---:|---:|---:|---:|
| π/3 | .11147526 | .24849368 | .11275266 | .24873367 |
| π/2 | .14145313 | .29801138 | .14145313 | .29801138 |
| 2π/3 | .36844835 | .30773524 | .39798164 | .30431358 |

The broad and fine waves give identical first arrivals on the registered rule because the cut magnitudes coincide. Their later probabilities differ through interference. This is a prediction on held settings of a known model, without a blind preregistration.

For a detector control take w = (1,−2,1,0,…) and add [(w·E)² + L·E]/2592 with Lⱼ = −4wⱼ(Σᵢ<ⱼ wᵢ − Σᵢ>ⱼ wᵢ). The linear term keeps the balanced gradient zero. The new response is

    108 K = I + wwᵀ/24.

This raises the w eigenvalue to 1.25. The added term in K vanishes on the uniform increment and on the middle wave. The [trace price](mixed_scale.md#which-part-changes-when-we-regroup) uses the weight vector ℓⱼ = N−j, so ℓᵀ w = 0 makes the change invisible at **every** input, even with perfect line sums. The first arrivals and return recover the altered matrix. The normalized fine-wave response 108 uᵀKu/‖u‖² is 1.09375 on six holders and 1.046875 on twelve. This localized alteration illustrates why a mode dependence alone need not be a universal scale law.

## Resolution and scope

This proof of sensitivity assumes exact geometry, known static two-site form, |h| ≤ 1/8 on training probes, and absolute errors ε ≤ 10⁻¹³ per first-arrival probability. It is a numerical requirement on model data. It would be costly in laboratory trials.

* Every denominator exceeds .0004. Each ratio error is at most 2ε/(.0004−ε). The neutral ratios centre on 1/2, giving rate error below 6 × 10⁻¹⁰. Throughout .78 < g < .79 and ω < 1, −∂τ/∂F exceeds 2. Indeed it equals 16g² sinc(ω) (sin ω−ω cos ω)/ω³, with sinc(ω) ≥ 5/6 and sin ω−ω cos ω = ∫₀^ω t sin t dt ≥ 5ω³/18. At fixed F, |∂τ/∂g| ≤ 1 by the unit norm of the traceless rate derivative and the binary probability bound. If noise puts the ratio slightly above its zero-gradient maximum, project it to that endpoint. The F error stays below 6 × 10⁻¹⁰.
* The nominal z exceeds .0092. Both possible positive magnitudes exceed .009 after perturbation. The displayed inverse then gives errors below 7 × 10⁻⁸ in z, 4 × 10⁻⁸ in b and 1.6 × 10⁻⁷ in each of the first m−1 entries. The recovered |b| is below 10⁻¹⁰ and |Kⱼᵢ| below .011. By row sums including the final column, the operator error of 108 K is below .0012.
* For a maximum error d in h, centering the diagonal difference leaves norm at most 4md. Add twice the rate error per count. Telescoping the unitaries bounds the probability error by that sum times the count. The ramp prediction error is below .00022. Each held gradient uses b + z uₘ + Σᵢ<ₘ Kⱼᵢ(uᵢ−uₘ), with Σᵢ<ₘ |uᵢ−uₘ| ≤ 12, giving probability error below .0027 at count 30.
* An independent check evaluates the nominal signed ramps on a 10⁻⁸ grid. Directed intervals verify every real and imaginary gate coefficient to one grid unit. Each layer has at most two entries per row and column. Hence operator error is below 3 grid units. Rounding the updated vector costs less than 5 more in norm. Iterating 45 times gives amplitude error below .0000037 and probability error below .0000075. The grid separates the true and nearest rival by more than .00362 on six and .0351 on twelve. Even .001 error on the later return allows the signs to be resolved under the first-arrival budget.

**For [OW-23](../row_23/README.md)** this removes a blind spot for static changes of the transfer price, under the registered clock and geometry. It predicts the wavelength response of the prepared carrier with a constant recovered matrix. An interaction with memory, an invisible common phase or unequal waiting prices can escape this inference. There is still no independently selected lightest charge setting an intrinsic onset.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.front"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_front"
~~~

# How does a stationary charged preparation change the electric response?

**A single unperturbed sweep predicts the static response at two wavelengths.** The broad wave reads .973006 of the direct electric curvature and the fine wave .993134 in one output port. The other port reverses the ordering. Forgetting the port restores exactly one at both wavelengths. This is a change in the interaction mediated by the prepared charges. The calibrated local price stays fixed.

[Calculation](susceptibility.py) · [Predictions and held readings](susceptibility.json) · [Tests](test_susceptibility.py) · [Earlier transient gain](dressing.md) · [Local interaction](vertex.md)

## Preparation and independent scales

Use the [same two mobile lowers, four colours and two held balancing colours](dressing.md#a-source-and-a-receiver-on-the-same-guide). Holders 14 → 32 → 35 → 34 → 73 → 53 count matched continuing records including waits. A sweep U visits cuts (3), (2,4), (1,5). Keep faces parked. The wiring comes from Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The preparations, routing and comparisons are supplied simulated follow-ups.

Start uniformly over the fifteen sharp lower pairs. Use a [stationary port](../row_15/stationary.md) to compare a bypass with one free sweep, including all writes and removing the common exterior phase by calibration. Use the two complementary maps (I + zU)/2 with z = i or −i. Retain the port. With eigenvalues exp(−iθₐ) its conditional populations are

    cₐ + i tₐ = z exp(−iθₐ),     Z = 15 + Σ cₐ,     pₐ = (1 + cₐ)/Z.

The port probability is Z/30. Waiting any number of complete sweeps leaves these populations unchanged. The [neutral ruler and first contact](dressing.md#predict-the-response-without-either-wave) independently fix the two sine waves h, exchange g = π/4 and coefficient χ = 1/108 on the stated short branch. In cut order use

    broad h = (1, 1, 0, −1, −1)          k = π/3 per link
    fine  h = (1,−1, 0,  1, −1)          k = 2π/3 per link.

## An electric curvature with a charge readout

During the first count only, supply the integer circulation xh with the listed bypass paths. Undo it before the next count. None of the illuminated cuts exchanges then. With E the five cut readings in thirds, put S = h·E/4 and β = 8χ. The guide adds χ(2x h·E + 4x²) to the visit price. A pulsed sweep is exactly

    U(x) = U exp[−iβ(x S + x²/2)]

up to a common exterior phase. The held loops are included in the propagation. Their scalar cancels from all terminal charge probabilities. We compare the guide contribution to the effective action, excluding the known wiring cost. Adding that cost back can change a reported curvature.

Use real x only to define the derivative of this specified electric square. Follow each nondegenerate sweep phase continuously near zero and keep its initial population fixed. The mean second derivative in units of the direct guide curvature β is

    G = Σ pₐ θₐ″(0) / β
      = 1 − β Σₐ<ᵦ (pₐ−pᵦ) |Sₐᵦ|² cot[(θᵦ−θₐ)/2].

Indeed the first phase derivative is β times the mean of S+x on that line. Differentiating the eigenvector equation gives the component of its derivative along b as −iβ Sᵦₐ / [exp(i(θᵦ−θₐ))−1]. Substituting in the derivative of the mean and pairing terms gives the formula. Thus the quadratic phase term per sweep is βG x²/2. The induced part G−1 involves only transitions, vanishing for a charged signal fixed in its measured position basis. At fixed port it is a quadratic form in the probe profile after restoring direct normalization. The profiles are the sum and difference of two disjoint pairs of cuts, so their entire contrast selects the mixed part. This is a stationary response with fixed preparation weights. It differs from preparing the port again with the field already applied.

## Why a single sweep suffices for prediction

The apparent small denominator cancels exactly,

    (cₐ−cᵦ) cot[(θᵦ−θₐ)/2] = −tₐ−tᵦ
    G = 1 + β [Im tr(z U S²) − Σ tₐ Sₐₐ²] / Z.

The trace uses only one-sweep diagonal returns on sharp layouts. The other term uses unperturbed stationary phases and ordinary charge means on each line. No transition amplitude or driven record enters the prediction. The calculation obtains these quantities from the [independently calibrated pair motion](dressing.md#predict-the-response-without-either-wave) at zero source. It does not assume that a single binary observation resolves a stationary mode. The check differentiates the fifteen phases separately.

| Port | Probability | Broad prediction | Broad held | Fine prediction | Fine held |
|---|---:|---:|---:|---:|---:|
| +i | .501138 | .97300552 | .97300552 | .99313404 | .99313404 |
| −i | .498862 | 1.02711767 | 1.02711767 | 1.00689730 | 1.00689730 |

Averaging with the port probabilities gives the identity mixture, whose charge response vanishes under every unitary pulse. Only the direct term remains. The two experiments share the same guide, detector and clock.

## Held test with integer fields alone

At delay n ≥ 1 complete sweeps from the pulse start, read the sharp charge mean mₙ(x) of S on fresh copies. The difference of its extreme possible values is at most four and its eigenvalues are integers. Hence the odd part in α = βx contains just sines of orders 1 to 4. Take x = ±9, ±19, ±28, ±38. Solve Σₓ>₀ wₓ sin(kβx) = k for k = 1…4. Then

    Lₙ = Σₓ>₀ wₓ [mₙ(x) − mₙ(−x)] / 2
       = ∂α mₙ(0) = 2 Im ⟨U⁻ⁿ S Uⁿ S⟩.

This is a connected response because subtracting the product of means changes no imaginary part. The weighted integer experiment determines the derivative in the specified interpolation exactly. The source strengths and both waves are held outside the charge calibration.

The radially damped sum of sin(nω) tends to cot(ω/2)/2 as damping vanishes. Thus G = 1 + β Σ Lₙ in this limit. For a finite comparison average partial sums through M, the sum of eight independent uniform integers 0…127. The receipt stores the weighted means Σ Pr(M ≥ n) mₙ for each field in negative then positive order. For portability these sums are rounded to seven decimal places after propagation. Reconstructing G from those decimals costs at most 8χ × 6.24 × 5 × 10⁻⁸ < 2.4 × 10⁻⁸ relative to the unrounded computation. The latest possible stop is sweep 1,016. No infinite free run is simulated.

The [independent charge readings](twins.md) give the first two phase differences .014675 and .016769 radians per sweep. Both connect opposite reflection parities. The electric readings reflect with a sign, making S even for either wave. Both transitions are therefore absent exactly. The difference of lower indicators at the ends is odd and its squared transition elements are .054669 and .285595. That control resolves the missing lines. All other gaps exceed .116 in the calculated spectrum.

For any participating phase difference ω the omitted geometric sum has modulus at most |E exp(iMω)| / |1−exp(iω)| ≤ 1/[2s(128s)⁸] with s = sin(.116/2). Center S at the midpoint of its range, so its squared norm is at most four. The total squared transition weight averaged over inputs is then at most four. The resulting error on G is below 4β/[s(128s)⁸] < 6 × 10⁻⁷.

## Resolution and limits

At the nominal coefficient the sine matrix A has inverse 1-norm below 1.32, ‖w‖₁ < 6.24 and ‖A⁻¹A′w‖₁ < 315. The contact calibration allowance gives |δβ| < ε = 2 × 10⁻⁸. The first derivative has 1-norm at most 380 and the elementwise second derivative at most 152². Expanding the linear solve bounds the weight error by

    δ = [315ε + 1.32 × 6.24 × 4 (152ε)²/2] / (1 − 1.32 × 380ε).

The odd half-difference is at most two and the delay weights sum to 508. With total error 10⁻⁶ per measured charge mean, the propagated readout error including the delay tail is below .00085. The [test](test_susceptibility.py) checks this budget. It assumes the indicated stationary preparation, parity, gap bound and electric law. It does not certify the forecast against all possible source errors or claim achieved sampling precision.

This finite phase response depends on wavelength and on the selected ensemble. It supplies neither an intrinsic running of the local price nor an onset at the physical lightest charged excitation for [OW-23](../row_23/README.md). A measured low charge frequency need not be a pole of a specified probe. Even a coupled small gap need not dominate this static response. No absolute mass or continuum action is inferred.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.susceptibility" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_susceptibility"
~~~

Omit `--mounted` for the deposited inputs.

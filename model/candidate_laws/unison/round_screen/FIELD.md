# Which Arc records admit the round wave description?

**2a · Finite detector comparison.** On the unlaunched 320-home preparation, the two models differ by at most **0.03081** in probability for any event on all 780 projected reports through degree one. On the 1,280-home preparations the large launch resolves a discrepancy in the very first closing readings through degree four. Comparing runs with the same pulse cancels it. On those differences the bound is **0.01198** through degree one, across 3,180 reports. These are three different observation menus.

[Received packets](receive.py) · [Calculation](field.py) · [All values and receipt digests](field.json) · [Checks](test_field.py) · [Fixed-band limit](CONVERGENCE.md)

## The two instruments

Use the [Arc preparation](PLAN.md) and all six settled records. Home 0 and the last home check matching active commitments. Condition on the loads, priorities, split contrasts and recorded launches. These determine the signed transfers and the first consent to stop, independently of the combined field readings by the [split identity](../FIELD.md#one-pass-and-one-clock). This calculation is retrospective. The comparison uses the active source count of each report, including packets that arrive later.

Stack the weighted edge differences and pin rows in B as in the [surface calculation](SURFACE.md). For each unit eigenvector v of BᵀB with eigenvalue k project the opening and closing positions onto Bv/√k and the rate onto v. A position bundle contains one report per edge and one pin per corner. At the opening use the mean of lo and hi. The known force d is the modal projection of the transpose of the edge rows applied to the transfers, plus the launch. The model comparison keeps the same projections, forces, gains and noises.

For a canonical coordinate Q, an outcome y of a comparison of fQ has Kraus factor

    (ρ/π)^(1/4) exp[−ρ(fQ−y)²/2].

Its squares integrate to identity. In the density kernel at q ± u/2 the product of the two factors is the likelihood of y with mean fq and variance 1/(2ρ), times exp(−ρf²u²/4). Fourier transformation in u therefore adds independent conjugate recoil of variance ρf²/2. Exchanging position and momentum gives the rate instrument. The commuting quadratic phases implement linear shears. The product thermal preparation has positive Gaussian Wigner function of covariance 3I/2. Consequently the following Gaussian recursion gives the exact joint probabilities of the ideal ordered pointer sequence.

    Y = √k x + ε₁,       p* = p + a x + d + ξ₁
    P = p* + η,          x′ = x + b p* + ζ
    Z = √k x′ + ε₂,      p′ = p* + a x′ + ξ₂.

The position strokes use ρ = s/2, the middle stroke ρ = s, and s = h = 1/3. The independent noises have variances 1/s for each ε, sk/4 for each ξ, 1/(2s) for η and s/2 for ζ. Orthogonal projection preserves independence between modes. Arc uses a = −hk/2 and b = h. The same probabilities admit a classical stochastic representation.

For the comparison, pair detector modes in increasing k with complete round harmonic groups of size 2ℓ+1, starting at ℓ = 0. For radius R and c₀ = √(3/2) the [conformal field](LATITUDE.md#the-ideal-comparison) has angular frequency w = c₀(ℓ+1/2)/R in canonical units. Use

    a = −w tan(hw/2),      b = sin(hw)/w.

With no drive or noise the two kicks and drift multiply to the exact continuous wave rotation with first row (cos(hw), sin(hw)/w). The rate detector reads the intermediate split momentum. The exact free derivative halfway through the interval is cos(hw/2) times that momentum. The conversion is hc₀ edge lengths per active count. This is a continuum field on a supplied round metric with the specified finite acquisition, including the original √k detector gain. No fit of the observed tone or quiet power enters. A separate frozen control sets a = b = 0.

## Bound for every decision on the selected reports

Filter the same history under both laws. At each scalar read let the source innovation be e with conditional variance S, and the alternative innovation be e + δ with conditional variance U. Then δ is known from the past. The forward relative entropy D in nats adds the contributions

    ½ [S/U − 1 − log(S/U) + E(δ²)/U].

The [recursion](../record_law.py) tracks the mean and covariance of the source predictor μ and its difference g from the alternative predictor. For measurement row F and gains K and K′ their updates are μ + Ke and g − K′Fg + (K−K′)e. Since e is independent of the past, propagating the joint covariance and adding the rank-one innovation covariance yields E(δ²) = E[(Fg)²]. Apply the respective shears and the same force after each update. This gives D without using any realized innovation. The observed log density ratio uses ½[log(U/S) + (e+δ)²/U − e²/S] instead. [Dense checks](../test_record_law.py) compare both quantities to full Gaussian covariance matrices.

By Pinsker's inequality, every event on the selected reports has probability difference at most min(1,√(D/2)). The same bound holds for the expected value of any score in [0,1] and for a common randomized postprocessing. It is conditional on each recorded load path under the ideal continuous instrument. It does not cover other modes, unbounded losses, different calibration or a selection using additional data. Numerical values use floating point.

## A direct failure on the launched histories

At the first closing, each mode has mean √k b d and variance

    1/s + k [1.5(1+ab)² + b²(1.5+sk/4) + s/2].

Use the first 25 such reports. Let Δ be the Arc mean vector minus the comparison mean vector. Take the dot product of Δ with the observed closing vector minus the midpoint of the means. This decision depends on chart and recorded drive, with no fitted direction. Its means are ±‖Δ‖²/2, and its variance under each model is the corresponding sum of variances weighted by Δᵢ².

On 1804, 2804 and 3804 the two means each lie more than 21.64 standard deviations from zero. The sum of the two Gaussian error probabilities is below 10⁻¹⁰³ on each path. Thus total variation is at least 1 − 10⁻¹⁰³. The measured statistics divided by their Arc means are 0.980, 0.926 and 1.039. The launch of 2¹⁸ makes small differences of the drift observable. Correcting each record by a different model's predicted mean would remove this test.

## A comparison that cancels the same pulse

Use the matching charts and projected launches of A = 1804, B = 3804 and C = 2804. On every common active row form (A−B)/√2 through count 167 and (A+B−2C)/√6 through count 98. Apply the same combinations to the recorded forces. The launch cancels and the differing repair forces remain. The rows beyond those overlaps are unavailable to this comparison.

Given the discrete paths, the three preparations have independent Gaussian inputs and noises with identical covariances. The two coefficient vectors have unit norm and zero inner product. The two resulting sequences therefore have the stated noise law and are independent even across unequal lengths. The relative entropies add. This comparison uses multiple settlements and discards their common response. It cannot establish agreement on the original raw pulse records or on their individual [latitude estimates](bands.py).

| Menu | Largest ℓ | Reports | D | TV upper bound | Observed log ratio vs wave | vs frozen |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1803, all 65 counts | 1 | 780 | 0.00190 | 0.03081 | 0.035 | 285.62 |
| Both contrasts through 32 | 2 | 1,728 | 0.00261 | 0.03616 | −0.029 | 197.39 |
| Both contrasts through 32 | 4 | 4,800 | 0.24702 | 0.35145 | 0.177 | 908.39 |
| Both full contrasts | 1 | 3,180 | 0.000287 | 0.01198 | 0.011 | 394.31 |
| Both full contrasts | 2 | 7,155 | 0.02885 | 0.12011 | −0.367 | 2,205.92 |
| Both full contrasts | 4 | 19,875 | 3.39524 | 1 | 1.417 | 12,010.42 |

Upper bounds are rounded up. A bound of one gives no discrimination guarantee. A negative observed log ratio favors the comparison over Arc on that realization. The contrasts were chosen after inspecting the instrument and its launch. This is a conditional model calculation on development data.

Run `python -B -m model.candidate_laws.unison.round_screen.field` from the repository root. The [checks](test_field.py) cover the scalar decision, orthogonal contrasts, receipt matches and the numerical replay.

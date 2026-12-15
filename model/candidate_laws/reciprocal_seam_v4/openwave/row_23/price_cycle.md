# Can a different starting population hide a change of electric strength?

**Two odd-loop responses predict the first even-loop response, without specifying the population of any line.** Including both loop patterns resolves relative gain across 454 transitions in a common stationary model. Assigning every positive sweep frequency to absorption fails a separate sign test.

[Measured comparisons](price_cycle.json) · [Calculation](price_cycle.py) · [Checks](test_price_cycle.py) · [Circuits and phase calibration](charged_edge.md)

## 2a · Compare three charged returns

Use the [same two lowers](pair_kick.md) and compensated exterior on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Holders 3031 and 3030 read the odd profile E₅/3. The two pairs 2964–2996 and 2991–2989 compare the even profile (E₁−E₉)/3−1. Both read X in {−1,0,1}. Count two continuing records per A then B sweep, including waits.

Use the [charged-edge protocol](charged_edge.md#2a--the-two-readings) unchanged. Measure the uniform sharp return C, and the sign-weighted terminal differences R and D with opposite integer circulations of nine units. D includes an unread zero-versus-nonzero measurement just before driving. Keep both sign outputs and all outcomes. For the two bypass settings, form the two-component score

    J = (R−D)/sin(.5) + 2 D/sin(1)
    y = Re[−i Ĵ / Ĉ].

Hats use the same finite random delays and frequency window on each score, centred at the indicated transition frequency. J is the derivative with respect to electric phase on the specified pulse model. This uses the independently calibrated phase .5 radian on a one-unit difference. Bare electric strength, coherent bypass, pulse shape and matching of both preparations across profiles are calibration inputs.

| Predicted profile | Two comparison frequencies in radians per sweep | Held frequency | Predicted and recorded y | Error norm with 25% extra held drive |
|---|---|---:|---|---:|
| Even | .16969410 odd, .14656859 odd | .02312550 | (1.98334, .10195) | .41580 |
| Odd | .38560459 odd, .38474139 even | .00086321 | (−1.25689, .90099) | .27390 |

Subtract the second comparison vector from the first. The calculation agrees within 10⁻⁹ on both held lines. The control changes only the phase in the held run, keeping its analysis fixed. The control shows sensitivity to a drive error, which could imitate a gain change.

## Why the comparison is independent of preparation weights

Write the sweep multipliers as exp(−iEᵢ) in order of phase Eᵢ in [0,2π). For each setting let aᵢ be 66 times the signed joint population difference of the two outputs. These form a point aᵢ in a plane. Stationarity and the simple sweep spectrum make each signed preparation diagonal in this basis. Expanding the pulse gives −i[X,diag(a)/66]. At an isolated transition i→j the Fourier coefficients are

    Cᵢⱼ = |Xᵢⱼ|² / 66
    Jᵢⱼ = i Cᵢⱼ (aᵢ−aⱼ).

Thus yᵢⱼ is the difference aᵢ−aⱼ. Use (i,j,k)=(28,29,33) and (37,38,43) with indices starting at zero. The identity yᵢₖ−yⱼₖ=yᵢⱼ gives the forecasts. A common rotation or rescaling of the two signed preparations cancels from the test. It is essential that each transition has been assigned to its two endpoints on the calibrated release.

Consider an alternative real multiplicative response yᵢⱼ=gᵢⱼ(aᵢ−aⱼ) with unknown nonzero gains common to the two settings. On each triangle the comparison vectors have determinant magnitude above 1.7, so the identity forces all three gains equal. For a wider test select positive principal gaps separated by more than .000115 from any competing frequency, 66 Cᵢⱼ>.005 and ‖y‖>.5. Select the stronger profile. The 454 lines exclude both held first lines. Fix a₂₈ and a₃₃ up to translation and one overall scale using their joining direction. Add a level when two lines to known points have measured determinant magnitude above one. Their intersection fixes the point. This reaches all 66 levels. Equivalently the 454 scalar equations

    yᵢⱼ perpendicular component of (aᵢ−aⱼ) = 0

have numerical rank 129 on 132 real coordinates at singular-value cutoff 10⁻⁸, with smallest nonzero singular value .79848 using the unnormalized perpendicular vectors. The measured common-gain solution is unique up to the same translation and scale. The inference concerns the signed linear response divided by the measured oscillator strength. A change in propagation changing both coefficients together, a complex transfer function, or preparation changes between probes fall outside this test.

**Precision.** These are exact line relations. For the simulated finite windows [the leakage bound](charged_edge.md#first-lines-and-a-held-response) is below 4.3×10⁻¹¹ per raw mean. With additional absolute complex error 10⁻⁸, each held or comparison return exceeds .000058 in magnitude. R and D enter J with positive weights summing to 2/sin(1). Using |Jᵢⱼ/Cᵢⱼ|≤2 per component here gives vector error below .0011 and triangle error below .0033. The 454-line uniqueness test is a numerical rank check on the calibrated data. Its intersection procedure gives no uniform finite-noise error bound for every inferred gain. No achieved sample precision is assumed.

## Why a positive sweep gap does not identify a production threshold

On the odd probe alone direct every isolated transition with 66 Cᵢⱼ>.00007 along its positive wrapped gap in (0,π). At this cut there are 747 arrows. Every level reaches every other in at most six arrows. For **any single stationary preparation** with probabilities pᵢ, the signed line weight after removing i from the derivative is (pᵢ−pⱼ)|Xᵢⱼ|². If all weights are nonnegative, the return paths force every pᵢ equal and all responses vanish. For a population range d>0 the two directed paths between its extrema require weights of both signs with magnitudes at least .00007 d/6.

This rules out interpreting those folded lines as a nonzero spectrum of solely positive absorption. Sampling alone can cause the failure. As a control choose weights proportional to exp(−Eᵢ) on the supplied interval [0,2π). All positive unwrapped energy differences have the passive sign. Folding the same differences leaves every integer-stop response unchanged and gives both signs. This test does not establish extraction of work, irreversibility or a physical clock between stops. The release preserves the two-lower stock. It supplies neither a charged production threshold nor a running strength at independently calibrated physical momentum.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.price_cycle"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_cycle" "$m.test_charged_edge"
~~~

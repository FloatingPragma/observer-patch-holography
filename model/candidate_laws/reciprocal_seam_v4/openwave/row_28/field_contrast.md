# A field comparison that the charge and duration detectors fail

**Halve the step. The proposed inverse field response doubles its signed difference. Both tested material readings halve theirs.** This is a discriminating test for a separate field detector. The two gain choices predict different slopes on exactly the same preparations. A [follow-up on supplied guides](surface_readout.md) now reads the slope from independently evolved signs. A [refinement](refined_lags.md) resolves these settings at the stated numerical precision. The physical choice of clock and gain remains open.

[Record](field_contrast.json) · [Calculation](field_contrast.py) · [Checks](test_field_contrast.py) · [Ten probes](ten_rays.md) · [Finite-copy controls](../row_26/finite_scores.md)

## 2a · What the six holders actually record

Use [group 4077605815](../row_26/member_duration.md), Level 202 radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Use fresh copies in each field with the same exterior, reference and matched local counts as in the [two-mode comparison](affine_patch.md). These are simulated follow-ups on registered contacts. Take the central preparation X=(1/2,0,0,0), direction u=(1,0,0,1/2) and the six preparations X±su for s=.2,.1,.05. The steps label preparations. No identification with elapsed time is made.

For each reading R, put Sₛ=R(+s)+R(−s), Δₛ=R(+s)−R(−s). The two instruments are the [duration excess](../row_26/member_duration.md) after the finite random wait and [home 4's lower probability](../row_26/response_ranges.md) at four continuing writes, including waits. Keep every outcome. The last two settings were reserved for the signed residual Δ₀.₀₅−2Δ₀.₁.

| Instrument | Incoming field | Δ₀.₂ | Held residual |
| --- | ---: | ---: | ---: |
| Delayed excess | 0 | .184559 | −.138419 |
| Delayed excess | −1 | .191455 | −.143591 |
| Lower at 1359201945 | 0 | −.012167 | .009125 |
| Lower at 1359201945 | −1 | −.009646 | .007235 |

All S differences vanish to 10⁻⁹. A .001 absolute allowance per reading costs .006 on the held residual and still resolves each failure. The first reading is in radians per matched count, the second a frequency. These are sufficient tolerances.

Any fixed single-copy score with no settings leaked from preparation has affine mean on this line. Even a fixed positive acceptance gives a ratio (a+bs)/(c+ds), with c>|ds|. Its signed difference is proportional to s/(c²−d²s²). Therefore |Δₛ/₂|≤|Δₛ|/2. This bound concerns the expectation conditional on acceptance. A collective analysis with extra independent copies has different limits. In particular, the [four-copy control](../row_26/finite_scores.md) makes agreement at six settings alone insufficient.

## 2b · Forecast for an independent field instrument

Require the [timelike scalar comparison](affine_patch.md) with negligible regulator error and a stable output gain C>0 and background B within each panel. For each of the first-sweep and recurring calibrations take d₀,d₂,d₃ from the three measured sharp excesses. In the two-mode basis the diagonal is (d₀+d₂−d₃/2,3d₃/2). The direction here uses only those entries. The gain at X and its derivative along u are

    a=(d₀+d₂+d₃)/4,   b=3(d₀+d₂)/4.

The proposed scalar output, using η(u,u)=−3/4, is

    R(±s) = B − C a(a±sb)/(3s²/4).

An independent test must acquire R directly, without dividing the measured gains by the separation in its detector. With e=.2 and U=Sₑ/₂−Sₑ, both unknown constants cancel in

    T = 3Δₑ/(e U) = b/a,        Δₑ/₂ = 2Δₑ.
    Held tests at e/4 require Δₑ/₄ = 2Δₑ/₂ and Sₑ/₄−Sₑ/₂ = 4U.

A seventh setting at +.025 must give (Sₑ+21U+8Δₑ)/2. For C=1 and B=0 the predictions are

| Gain from | T | R(+.025) |
| --- | ---: | ---: |
| Recurring, field 0 | 2.775318 | −63.054394 |
| Recurring, field −1 | 2.763944 | −68.396084 |
| First sweep, both | 3 | −88.415206 |

A third calibration is now available. The [centred weight](return_gain.md) gives a=.5 and b=1 when normalized as A=m, hence **T=2** and R(+.025)=−560 for C=1 and B=0. The slope comparison cancels the arbitrary common normalization. Inferring the centred weight is a separate measurement from detecting the field.

The nonlinear control multiplies the scalar term by 1+s²/4. It passes the even held test because the added even part is constant. It misses the signed held test by more than .0076 at unit gain. A purely constant additive contamination itself is unidentifiable here.

**Resolution for the recurring choices.** Allow ε=.0001 per sharp excess including the finite wait error, and η=.0005 per scalar reading in units of C. Write p=d₀+d₂+d₃. The change in T=3(d₀+d₂)/p is bounded by (6−T)ε/(p−3ε) by subtracting the ratios. The perturbed ratio remains between zero and three. Set Umin=6[(p−3ε)/4]²/(.75e²). Errors of 2η on Δₑ/C and 4η on U/C then add at most 42η/(Umin−4η). The total allowances are below .00429 and .00398, leaving a gap above .0031. Unknown gain cancels in the noiseless slope. A noise specification in raw units still needs a lower bound on C.

A pass would discriminate the two proposed gain profiles on this direction. It would still require independent field delivery, calibration of the effective delays and an absolute interval standard to support a spacetime inference. The material control failures apply only to the specified readers.

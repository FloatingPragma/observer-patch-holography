# One holder predicts the common phase drift from charge alone

**At six launch settings, 1370899719 needs only the chance of seeing the lower at release and after one write.** The resulting prediction for the mean frequency shift at ±.04 is negative on both backgrounds. It agrees with a separate phase comparison. Discarding the initial charge coherence reverses the prediction.

[Reports](centre_current.json) · [Replay](centre_current.py) · [Bounds and checks](test_centre_current.py) · [Two free lines and phase reader](branch_ratio.md)

## 2a · Sharp detector, coherent preparation

Use the [1235 guide](spatial_inputs.json) and its supplied 212-site continuation, Level 202 r13952, seed 2026120202, shot 0, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. These are simulated comparisons on fresh copies with the matching electric writes. Each sweep occupies two continuing records.

At cell pitch K=π+q take either [free profile](branch_ratio.md) restricted to one lower cell, seats 4 and 5. Keep the upper in both orders through separation 96. Ask only seat 4 for the lower, at write zero or one. Denote the all-attempt probabilities by p₀,p₁. The pitch labels the supplied internal profiles. A one-cell launch alone does not determine its pitch. The prediction needs coherent preparation **within** each profile and an agreed pitch calibration. No relative phase between different pitches or lines enters.

Let P select the lower on even sites. In the lower-cell convention the first matching A preserves the cell. The second B connects an odd exit of one cell to an even entrance of the next. Thus B(K)=exp(−iKP) B(0) exp(iKP), also on shared contacts. For a normalized line v of V=B(K)A with multiplier exp(−iΩ), differentiation gives

    Ω′(K) = i⟨v,V†V′v⟩ = ⟨v,(P−A†PA)v⟩ = p₀−p₁.

The first equality uses stationarity on the repeated guide. The last two probabilities are unchanged by restricting the lower to one cell. For a direct current check prepare instead two adjacent cells ending at seats 4,5 with the same pitch. Twice the change at seat 4 from write one to two gives the same slope because those cells contain every predecessor. At +.04 the two slopes are −.428728 and +.428596 for f=−1, and −.333805 and +.332606 for f=0. Reversing q reverses both.

There is a preparation control. Complex conjugation after A sends each line to its reflected partner since the turns are symmetric before folding. In particular p₁(q)=p₀(−q). The prepared rates already encode the asymmetry. Recording which seat carries the lower before release and ignoring that answer instead gives p₁=p₀+(1−2p₀)T with T the sharp one-link transfer rate. This follows by separating the two lower inputs. The changed result below would give a false inference from those launches.

## 2a · Held comparison at both signs

Let J be p₀−p₁ on a fair mixture of the two lines. It is the derivative of their centre C. Reflection makes C even about π. Use the six Gauss–Legendre nodes tᵢ and weights wᵢ on [−1,1]. Set qᵢ=√((1+tᵢ)/1250). Integrate in squared pitch. Compare the estimate to the mean of −arg(C₄/C₀)/2 from the two separate [four-write interference tests](branch_ratio.md), where Cⱼ denotes their complex contrast.

    C(π±.04)−C(π) ≈ Σ wᵢ J(qᵢ)/(2500 qᵢ).

| Field | Charge forecast, radians per sweep | Both held signs | Dephased score |
|---:|---:|---:|---:|
| −1 | −.000001254313 | −.000001254313 | +.000378594 |
| 0 | −.000011409537 | −.000011409537 | +.001129364 |

**Error bound.** The [interval checks](test_centre_current.py) replay each node and the held settings on the full relative line including exits. The residuals are below 10⁻¹⁰. On the [two-dimensional arc](branch_ratio.md) the other spectrum has chord distance above .009 for each trial. After phase alignment the vector error is below 2 × 10⁻⁸. Since the current is a difference of projections of norm at most one, add 4 × 10⁻⁸ per current. With 10⁻⁷ absolute error per terminal probability, weights summing below .038, and the integration error below, the total forecast error is **below 10⁻⁸ radians per sweep**. The separate held contrasts exceed .14. At 10⁻⁹ per interference probability the held error is below 1.5 × 10⁻⁸ radians for fixed controls, in addition to the line approximation. These are sensitivity requirements.

## 1 · Why six points suffice

The individual lines can be close. Enclose both together. At q=0 the [rank bound](branch_ratio.md) excludes other centred angles within ±1.04 by the same inequality there with the pitch motion term omitted. Both trial angles lie between .908 and .942. In the centred frame the circle of radius .064 about exp(−.925i) is over .047 from the spectrum. On the complex disk |q|≤.06, only lower hops on B change cell, so the operator changes by at most √T (exp(.06)−1)<.044 and ‖V′‖<.754.

The contour projection R onto the pair therefore stays analytic, rank two, with norm at most .064/(.047−.044). Also ‖V⁻¹‖≤1/.956. Consequently J=(i/2) tr(R V⁻¹V′) extends analytically with |J|<20, including through any internal collision. Its oddness makes J(q)/q analytic in q² and bounded by 20/.06 by the maximum principle. The Bernstein ellipse of parameter 6 in t maps strictly inside |q²|<.06². The Chebyshev coefficients beyond degree eleven have absolute sum at most 2(20/.06)6⁻¹²/(1−1/6), by the Laurent expansion on this ellipse. The positive Gauss rule integrates through degree eleven exactly. Counting both remainders gives error below 6 × 10⁻¹⁰.

The inference uses the specified local turns. A pitch-dependent scalar multiplying a whole sweep could preserve the one-cell input and first write while shifting the frequency slope. The [two-write range check](reference_slip.md) excludes that change on this guide. An effective phase on selected modes or a drifting analyser still requires a separate test. This comparison supplies neither an absolute energy reference nor a physical momentum calibration.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.centre_current"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_centre_current"
~~~

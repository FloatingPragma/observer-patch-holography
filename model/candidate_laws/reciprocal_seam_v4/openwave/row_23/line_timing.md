# Can one terminal comparison locate a phase inside a sweep?

**Yes, for one shared relative phase.** A single complex return at observer 1950 fixes the phase hidden from every full-sweep spectrum in the [visit comparison](line_vertex.md). Together with independent holding data it predicts both quadratures of all 23 exchange delays on a preparation with nearly nine times the holding gap. The inferred phase agrees across two distinct temporal frequencies. There is no intrinsic running identified.

[Probabilities](line_timing.json) · [Forecast](line_timing.py) · [Checks](test_line_timing.py)

## 2a · One comparison for calibration

Use the same supplied coherent bookings, writes, terminal gains and [Level 4 source](join_memory.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. The ordinary A then B visits each cost one continuing record including waits. Launch, booking, intervention and detector operations are outside this count. No independent work cost is assigned to a supplied exchange.

Train on f=−1. Take both actions from its single-transfer pilot at −2 and add the [independently parked](join_memory.json) excess δP₀ to each after removing the common price δ. Put A,B equal to the two predicted gates, U=BA. Allow an unknown phase G=diag(exp(−iθ),1,1) after A and its inverse before B. Every sweep without an intervening probe agrees for every θ. This is the class of possible changes. The released v4 comparison and the separate controlled timing change are tested independently.

Supply one booked full exchange S of positions 0 and 1, holders 1951 and 1949, with its write. Put it after the A of sweep k counting from zero. With N sweeps ending on B, read the same complex return at 1950 over all eight settings. Divide out the zero-delay gain and the common phase over 2N counts. Write

    v = A Uᵏ |2⟩,         w = ⟨2| U^(N−1−k) B,
    a = w₀v₁,     b = w₁v₀,     c = w₂v₂,     z=exp(iθ),
    r = w G† S G v = a z + b conjugate(z) + c.

This is a real-linear response in the two quadratures. Its smallest gain is ||a|−|b||. If positive, with d=r−c the inverse is

    z = [conjugate(a)d − b conjugate(d)] / (|a|²−|b|²).

For N=7,k=2 the gain exceeds .38. Only this one [exchange return at count five](line_vertex.json) plus its calibration is needed to determine θ modulo 2π. Retain the complex value so that a modulus different from one can flag a failed assumption. The answers have modulus one within 10⁻¹⁰ and phases zero and +.12 radians in the two arms. A single quadrature generally leaves a reflection ambiguity. If a=b the imaginary part is completely blind.

This conclusion is sharp for diagonal phases. For arbitrary diagonal G the exchange can only see the phase difference between positions 0 and 1. The phase of position 2 cancels even if every exchange delay is used. A change in the reference phase of S itself is also confounded with θ.

## Predict a new frequency comparison

Hold the timing, the two pilot actions and the common price fixed. The [separate holding measurement](../row_02/charged_pair/gap.md) supplies the gap Δ and odd rate o at both f=−1 and f=0. With g from the [exchange scale](turn_scale.md), infer s=sign(½−o)√(Δ(4g+Δ)). The two s readings are .02777778 and .08333333 radians per continuing count. By the [single-transfer cut relation](join_memory.md#1--match-the-single-transfer-motion), change each predicted action only by (s_old−s_new)P₁. Thus neither moving double-transfer signals nor pilot motion at the new field enter calibration. Only its own zero-delay gain is used to read the output.

Set N=23. On fresh copies at f=0, book S once at each odd stop 2k+1 and read after all 46 counts. Keep misses. The receipt begins each arm with its zero-delay rates, followed by all 23 rows in increasing k, with probabilities multiplied by 10¹². Fourier average r,a,b,c separately using exp(−2πijk/N). Choose the two bins j nearest the successive eigenangle spacings of the **predicted** U on the specified lift. These are 4 and 5, in radians per sweep 8π/23 and 10π/23. The same inverse applies with the four transformed values. Neither bin is a direct measurement of momentum.

| Bin | Registered complex reading | Timing control | Smallest gain |
|---|---:|---:|---:|
| 4 | .10686560 − .04435956i | .12574932 − .05488073i | .10921 |
| 5 | −.17290596 + .00734014i | −.17330800 + .01821742i | .09074 |

Using the original inferred z predicts **all** 23 complex readings in each arm within 10⁻⁹ on the stored numbers. Conversely, inverting the two bins separately recovers z within 10⁻⁹. A frequency-dependent raw response persists at constant interaction, and the separately imposed timing change is resolved even though no full-sweep line changes.

**Precision.** Use the [same probability and branch assumptions](line_vertex.md#resolution-and-scope), including fixed gains and pulse phases. The [holding uncertainties](join_memory.md#precision) contribute below 10⁻⁸ per s. Allow 6.1×10⁻⁶ per predicted action including this change. For any true unit z the response residual on n counts is bounded by n(6.1×10⁻⁶+3.4×10⁻⁹)+2×10⁻¹⁰/.062 using the unitary integral bound and parked calibration. Fourier averaging does not increase it. At 14 counts inversion costs below .00023 in z. Since |a|+|b|≤1 by Cauchy–Schwarz, the 46-count forecast costs below .00052 including training. The separate two-bin inverse costs below .0032 per z. Both controls exceed these errors. These estimates concern calculated rates and the stated apparatus. No physical clock in seconds, independent transferred momentum or free charged threshold has been derived.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.line_timing"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_line_timing" "$p.test_line_vertex"
~~~

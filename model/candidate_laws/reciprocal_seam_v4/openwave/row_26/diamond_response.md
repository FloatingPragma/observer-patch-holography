# Can a clock and causal intervals test the area response?

**Yes, under an independently calibrated interval measure.** For the [two scalar preparations](current_ball.md) the proposed balance predicts a smaller boundary at fixed spatial volume and a **larger four-volume at fixed elapsed time**. Holding the endpoints fixed in the preparation chart instead gives the opposite volume sign for the pure fifth-power change. An observer can distinguish these experiments.

[Predictions](diamond_response.json) · [Calculation](diamond_response.py) · [Checks](test_diamond_response.py) · [Finite identities](DiamondResponse.lean) · [Area variation](ball_metric.md) · [Several frames](diamond_frames.md)

## 2a · What C and D would compare

C marks two events on the same freely carried clock. D agrees on their identity and on the events causally between them. For each of the two untagged preparations keep C's proper duration τ and an independent estimate V of the **whole interval's four-volume**. Use δ for the difference of right derivatives at zero in the two preparations, including all outcomes. Repeat on the same calibrated domain as the [regional entropy comparison](current_ball.md). A density of recorded events can supply V if observers establish its relation to proper volume, coverage and uncertainty on both preparations. [Causal order and volume](https://arxiv.org/abs/1903.11544) have separate jobs here.

On the centred de Sitter reference with length unit L=1, let x<y be the tip readings in the proposed m coordinate, M=(x+y)/2, R=(y−x)/2, a=R/M. The vacuum readings obey

    τ = log(y/x) = 2 atanh a,
    V = −(4π/3) [log(1−a²)+a²],       dV/dτ = 4πa³/3.

Use the contrast F=δV−(4πa³/3)δτ. To first order this gives the change at equal proper duration. An arbitrary first-order shift of either tip along the central line cancels, since the reference volume depends on their duration alone. One can equivalently move the later tip until the durations match. This procedure requires C's proper clock, with no common time zero for the other observers.

## 2b · An exact prediction for the same source

Work in the restricted class of spatially homogeneous conformal metrics g=A(m)⁻²η_flat. Let A=m at the reference, f=δA. For fixed chart tips the null cones are unchanged. Put w(m)=min(m−x,y−m). From the clock and volume elements, independently of the stress,

    δτ = −∫ₓʸ f(m)/m² dm,       δV = −(16π/3) ∫ₓʸ w(m)³ f(m)/m⁵ dm.

The [fixed spatial volume calculation](ball_metric.md) predicts f(m)=αm⁵+c with α=π/(15η), for positive area coefficient η. This requires the same entropy and vacuum convention, homogeneous response and exact stationarity over the requisite caps. **The prediction must hold over the entire interval** to use it here. A single static slice through m★=1/2 samples m≥m★ only. Cover the earlier times with further centres or justify that extension separately.

A constant c shifts the origin of m and drops out of F. For the fifth power alone δV=−8παR⁴/3 and δτ=−α(y⁴−x⁴)/4. Thus

    F = (8π/3) α R⁴ a²,        3η F = a² s,        s = 8π²R⁴/15.

The last identity uses the independent field entropy slope s. It eliminates the coordinate radius in the comparison. The [Lean file](DiamondResponse.lean) checks the algebra and common offset cancellation given the input formulas. The numerical checks also integrate the perturbed metric directly and adjust the later tip using just the calculated duration.

| Reference a | s in nats per source parameter | η δV at fixed tips, c=0 | η F | η F/V |
|---|---:|---:|---:|---:|
| 1/4 | .00146216 | −.00048739 | .00003046 | .00356739 |
| 3/8 | .00880923 | −.00293641 | .00041293 | .00902347 |
| 1/2 | .03655409 | −.01218470 | .00304617 | .01929885 |

The largest cap gives the most separation on this panel. With fixed reference coefficients, errors at most εV in δV and ετ in δτ cost at most ε(V+4πa³τ/3) in F. At a=1/2 an ε below .002077/η preserves more than half the forecast. Errors in the reference, finite differencing, field and volume calibrations need their own allowance. No physical η or sensitivity is inferred.

**Four clock stamps.** Use three consecutive intervals with the same tip ratio Q=y/x. Their R values grow by Q each time. At fixed Q a common fractional drift of the duration or event-density calibration adds the same offset to F in all three intervals. The forecast gives

    (F₂−F₀)(s₁−s₀) = (F₁−F₀)(s₂−s₀),        3η(F₁−F₀) = a²(s₁−s₀).

At a=1/2, Q=3 and the prediction is F₂−F₀ = 82(F₁−F₀). The first equality alone accepts all zero responses. Require a positive resolved difference as well. Identifying gravitational strength still needs an independent η. The calculation tests this cancellation with an added linear f and a constant reading offset. The three intervals sample different central events. They require the same extended source preparation.

## When would the converse hold?

Suppose the calibrated F above agrees with the prediction on **every** central interval in an open slab, with f twice continuously differentiable and the same homogeneous metric and source. Then f is forced up to a constant. No trace condition or field equation is required.

Subtract the predicted response. For the residual f, expansion around any M with R=aM gives

    3 F/(4π) = (2/15) [2M f″(M) − 5 f′(M)] a⁶ + o(a⁶).

This follows by expanding f(m)/m² and f(m)/m⁵ to second order in m−M in the two integrals. Odd terms cancel. A zero leading coefficient leaves c+d m^(7/2). One finite interval excludes the second term. Indeed, for f=mᵖ the exact convergent series for 3F/(4π Mᵖ⁻¹) on 0<a<1 has terms

    2 a^(2k+4)/(2k+1) · [binom(p−2,2k)
      − 24 binom(p−5,2k)/((2k+2)(2k+3)(2k+4))],     k=0,1,…

Integrate the two binomial expansions against 1 and (1−|z|)³ on z=(m−M)/R. For p=7/2 the first surviving term is −39a⁸/640. All subsequent terms are negative. The ratio of the second binomial coefficient to the first is (4k−3)(4k−1)(4k+1)/3. After multiplying by the prefactor 24/[(2k+2)(2k+3)(2k+4)] the ratio equals one at k=1 and increases. Thus measuring the short-interval coefficients at all centres plus one resolved finite cap also suffices in the exact case. This inference would give the [radiation tensor variation](ball_metric.md) on that domain. The calculation does not establish universal coupling or attraction between cold masses.

**Why a finite panel cannot prove that converse without more information.** Let f=m⁵B⁽⁴⁾ with a smooth bump B supported strictly between .48 and .51. This lies in the left half of all three tabulated intervals. Both changes integrate B⁽⁴⁾ against cubics and vanish by parts, yet the metric can change inside. The [checks](test_diamond_response.py) use a compact piecewise polynomial with the needed endpoint zeros. If the shape f=αm⁵+c is established independently, a single nonzero calibrated F does determine α.

## Does the existing record count suffice?

On the supplied [colour path](../row_28/guide_current.md), two stops k sweeps apart on the same interior bond enclose (k+1)² contacts counting both tips. At depth j between 0 and 2k the available bond indices advance by ±1 with fixed parity, leaving min(j,2k−j)+1 choices. If each holder instead writes a report citing its own and its partner's preceding reports, the same holder's tips span 2k²+1 reports. [Both counts](test_guide_order.py) agree with the registered matchings. At fixed stops they are identical under the two preparations. Assigning fixed weight per appointment and fixed duration per sweep gives F=0. Extra apparatus events would require another measurement.

The separate [observer 0 check](diamond_capacity.md) already rejects equal-weight consultation counts with uniform clock ticks when its three archived intervals are treated as static de Sitter diamonds. Neither result excludes a calibrated population of effective events. A sufficient test needs the population or another volume instrument and C's proper time on the **same** field preparations. No recorded four-volume is assigned in the receipt.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.diamond_response"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_diamond_response" "$m.test_guide_order"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/DiamondResponse.lean)
~~~

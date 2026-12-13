# Why does summing the prices miss the phase?

**The ordered motion matters even when every final label returns.** Comparing four copies stopped at the four native offsets gives a relative loop angle of .021954 radians. With the source's constant generator throughout each visit, the continuously sampled loop gives .295390. Adding this last angle to the measured visit-price difference of −.062105 recovers the endpoint oscillation of .233284 radians per sweep.

[Predicted ports](closed_turn.json) · [Direct calculation](closed_turn.py) · [Phase and error checks](test_closed_turn.py) · [Alternative interpolation](closed_extension.md) · [One receiver](one_receiver.md)

## A whole-count measurement

Use the same [two lines](../row_13/steady_pair.md) A and B on the ten holders 1557806147 through 1557806862. The Level 202 wiring comes from radius 7,904 of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated releases with zero exterior, parked faces, the recorded priorities and four matched local counts, including waits.

For each line prepare four copies independently. Stop them at continuing counts 0, 1, 2 and 3. Interfere idle with a cyclic permutation of the complete copies, including the electric writes. Match the charts and erase the arm label. The supplied apparatus requires coherent access across copies. By the tensor product rule the permutation comparison is

    C = ⟨x₀|x₁⟩ ⟨x₁|x₂⟩ ⟨x₂|x₃⟩ ⟨x₃|x₀⟩.

The two binary rates are (1+Re C)/2 and (1+Im C)/2, using phases 1 and −i. Multiply each stopped copy by an arbitrary phase and C stays fixed. Reverse the cycle and it conjugates. A surviving arm mark makes both probabilities half. Stop each copy once. There is no record of any earlier location during travel.

This supplies a second exact reading of the whole-count beat. Let bⱼ = ⟨xⱼ|Uⱼ xⱼ⟩ for each whole visit Uⱼ. The four visits in order give x₄ = exp(−iq)x₀. Thus C = exp(iq) ∏ bⱼ. Use differences A minus B throughout. The four [balanced one-visit comparisons](relative_clock.md) give −arg ∏(bⱼₐ conjugate(bⱼᵦ)) = .211331. The independent copy cycle adds .021954 to this and gives .233284 modulo a turn. These angles use forward overlaps. Reversing the overlap convention reverses their signs.

## What the generator contributes

To ask how this relates to the integral of the price, use the [specified generator](../../SPEC.md#the-local-comparison) Hⱼ and interpolate the jth visit by exp(−itHⱼ) with t from 0 to 1. This is a source calculation. Sampling intermediate points would require an extra experimental capability. No fractional home tick occurs in the registered data.

For m equal subdivisions, prepare 4m stopped copies and run the same cyclic comparison. The numerical calculation contracts the product directly with the final factor returning to the initial preparation. For a line beginning each visit at xⱼ the identity is

    Cₘ = exp(iq) ∏ⱼ ⟨xⱼ|exp(−iHⱼ/m)|xⱼ⟩ᵐ,
    arg Cₘ → q − D  (mod 2π),     D = Σⱼ ⟨xⱼ|Hⱼ|xⱼ⟩.

D is the measured cost for a common stretch of the visits. The residual angle uses the opposite sign to a convention with reverse overlaps. A common scalar at a visit changes both q and D equally. Only their difference enters the loop. The [additional-turn control](closed_extension.md) changes the intermediate histories with every whole visit fixed. Thus the four-point loop is an observer test on the original counts, and the fine loop depends on the interpolation.

| Subdivisions per visit | Relative cycle angle | Smaller visibility |
|---:|---:|---:|
| 1 | .021954 | .2287 |
| 4 | .269357 | .6095 |
| 16 | .293751 | .8819 |
| 256 | .295383 | .9921 |

The visibilities are rounded down. The fine calculation plus the duration comparison predicts the equal-sum [upper frequency at count 36](one_receiver.md) within .00001 on the numerical bank, using only the release calibration of the endpoint. No late frequency enters that forecast.

For a bound independent of the limiting formula's numerical evaluation, centre each Hⱼ by its own initial mean. The centred spectrum has absolute value at most Bⱼ = 172/108 + π times the number of active contacts divided by two. This uses positivity, the maximum electric sum and the exchange norm. The real part of the centred overlap is at least 1−Bⱼ²/(2m²). Its imaginary part has magnitude at most Bⱼ³/(6m³) since the linear term vanishes. Sum the ratio bound on the angles over m copies for each of four visits. At m = 256 the two lines together differ from the limiting relative angle by at most .003252 radians, with the stated operators exact. The smaller observed discrepancy is a numerical check. An actual implementation would also need timing, copy and phase errors, especially over 1,024 copies.

The comparison resolves the discrepancy between two collective readings on this preparation. It supplies no conversion from a count to seconds, no comparison to a vacuum with different material content and no independent masses for the two charge classes.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.closed_turn"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_closed_turn" "$p.test_closed_extension"
~~~

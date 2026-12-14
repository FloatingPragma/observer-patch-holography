# Can the first signal supply the missing boundary measurement?

**One calibration makes the entropy bound hold for both neighbouring pairs and the whole supported register.** The receiver uses the reciprocal of a measured first-arrival contrast. This is an information measurement with a concrete test for a geometric interpretation. No measurement of a physical radius enters the calibration.

**Follow-up.** [Reverse signals](../row_27/reciprocity.md) test the common beam interpretation directly. [Two continuing tags](../row_27/tag_intervals.md) and [a volume bound](lapse_volume.md) test the long contrast alone under additional clock and stress assumptions.

[Calculation](prompt_balance.py) · [Predictions](prompt_balance.json) · [Checks](test_prompt_balance.py) · [Conditional curvature proof](finite_surplus.md)

## Fix the instrument before the trial

Use the [three-holder preparation](patch_charge.md#what-is-measured) and the [outer colour returns](patch_exterior.md) at counts four and six to determine s ≈ .550073 and p₀ ≈ .223876 at the reference. The support, preparation and choice of instrument are supplied. Neither launch outcomes on the test copy nor a gravitational force enter. Use separate copies to measure the entropy, the returns and each of the following contrasts.

* At local ages 0, 2, 4 and 6 with respective weights (4,3,3,4)/14, use twelve rays across four bases to send the [tag or blank](../consensus/volume_response.md#compare-the-two-ends). Compare the endpoint match rates at **first arrival**, keeping all trials. To probe A, 0 sends to 12 over three visits. To probe B, 12 sends to 0 over two. Both travel through 16. The sender replaces its colour, leaving the tested pair intact. The bulk reading refers to the preparation before this intervention.
* Normalize each tag-minus-blank contrast by 2/3. Average the contrasts first, obtaining C_A and C_B, then take reciprocals. The [operator check](test_prompt_balance.py) gives C_A = C_B = (1+3p)/8 where p = ⟨Q⟩ on the original preparation. Each sign projector averaged at these stopping ages equals Q. An [alternative protocol](../row_27/prompt.md) measures p alone.
* Use a single gain K = s(1+3p₀)²/24 ≈ .06404542 nats. Assign Pᵢ = K/Cᵢ to the two comparisons and P = P_A + P_B to the whole. This is an additive detector prescription. A constant offset is invisible to entropy differences. A single link with an independently replaced sender would read a constant half transmission on the stationary mixtures.

## Why the upper bound holds on all 26 channels

Measure nine outcomes resolving the pair sign. Use the weighted conditional entropy given the stopping age. Each pair's entropy change is at most sΔp − d(p∥p₀), where d is binary relative entropy. This follows by keeping the mean odd frequency and maximizing the conditional entropies within each sign. Averaging over the recorded ages can only increase this upper bound by concavity. At the reference both inequalities are equalities. The [whole-register bound](patch_balance.md) gives

    ΔH_all = 2sΔp − D_all ≤ 2sΔp − 2d(p∥p₀).

Here D_all compares the distributions of the complete 26 outcomes. Those outcomes refine Q. The von Neumann entropy of a reconstruction with the coherences retained is bounded above by the entropy of this dephased table. The diagonal reference is unchanged. The gain K is the unique gain for this reciprocal prescription that cancels the linear slope of either pair along a direction with Δp nonzero. Its finite change is

    ΔPᵢ = −sΔp + 3s(Δp)²/(1+3p).

The second derivative of binary relative entropy with respect to p is 1/[p(1−p)] ≥ 4. Its value and first derivative vanish at p₀, so d ≥ 2(Δp)², extending to the endpoints by continuity. Combining gives

    ΔHᵢ + ΔPᵢ ≤ −(2−3s)(Δp)²,
    ΔH_all + ΔP ≤ −(4−6s)(Δp)².

The last coefficient exceeds .699. These are finite ceilings for the named instruments. In particular stationarity holds on every admitted differentiable two-sided path at the reference. No assumption that the two pair entropies add was used.

## Attempts to break the reading

| Trial | P in nats | ΔH_all | ΔH_all + ΔP |
|---|---:|---:|---:|
| Reference | .613011 | 0 | 0 |
| Uniform supported preparation | .532858 | +.044944 | −.035209 |
| Same adjacent tables | .532858 | −.210334 | −.290488 |
| [Coherent variation](patch_balance.md) | .613011 | 0 | 0 |

The last trial uses the whole branch table. If each observer takes the reciprocal at each age **before** averaging, the last entry becomes **+.003643**. This violates the bound for that table. A [recording relay](../row_27/tag_area.md) also removes the first-arrival response. The test selects a definite protocol. It does not prove that nature selects this protocol or even the reciprocal function. For example a linear function of the same measured p with slope −2s gives another whole-register ceiling.

## One held test with a ruler or clock

The geometric hypothesis is that **this** P equals η times proper boundary area with a common positive calibration and zero offset. It also requires matched proper volume, a flat reference and a regular spherical target with increasing area radius. Those assumptions are independently testable. An unknown additive offset would preserve the stationarity result while removing the numerical radius prediction.

From the uniform trial the predicted area ratio is .869247 and the radius ratio k = R/R★ is .932334. By the [volume identity](finite_surplus.md#what-is-sufficient-to-force-curvature), some radial rate y = dr/dℓ must be at most .810429. Here R★ is the reference radius, ℓ proper radial distance and x = r/R. If enclosed geometric mass is nonnegative throughout, then y ≤ 1. The proper centre-to-boundary distance L satisfies

    k⁻³ − 1 = ∫₀¹ 3x²(1/y−1) dx ≤ 3(L/R−1),
    L/R★ ≥ (2k+k⁻²)/3 ≈ 1.005030.

This last comparison also has a single-clock version. In a static reconstruction send a radial signal from the rim for prompt reflection at the centre. With light speed one, half the round trip on the rim clock is ∫ N(R)/N(r) dℓ for lapse N. If the rim lapse is everywhere maximal, this is at least L. Compare to the flat control with constant lapse, an identical reflector and calibrated delays. With errors ≤ .0001 per tag and blank rate the increase must still exceed **.48%** before other uncertainties. Each contrast times eight has error at most .0024. The clock prediction needs the lapse ordering. [A control](test_prompt_balance.py) with the same spatial geometry and reversed lapse gradient falls below the bound.

[One actual return comparison](../row_27/return_time.md) resolves the launch, reply and arrival on the simulated path. The three holders do not supply that rim, reflector or volume. Their identical visit counts cannot stand in for a measured radial round trip. Calling the reciprocal a proper area by definition would put the conclusion into the premise. A geometric calibration or a separate implication from native observations is still required for [G1 and G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L276-L286). Even the predicted radius change would leave the [source normalization and exterior propagation](finite_surplus.md#what-the-two-rows-still-require) to establish.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.prompt_balance"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_prompt_balance"
~~~

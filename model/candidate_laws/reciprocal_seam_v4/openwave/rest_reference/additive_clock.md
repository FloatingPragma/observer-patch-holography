# When do the sweep prices of independent triples add?

**The calibrated source fixes the sum for any finite number of independent triples if the generator must vary continuously from zero as the contacts are turned on.** Integer records alone leave whole turns undetermined. Two ways of guessing the turns from a joint comparison fail on different products.

[Charge readings on 72 stationary preparations](charge_lift.md) · [Source action](../consensus/three_way.md) · [Numerical checks](test_additive_clock.py) · [Four-count comparison on isolated halves](../row_15/count_energy.md)

Use the same twelve Level 202 panels and matched copies as the [deposited charge calculation](charge_lift.json), release `20261203-electric-seams-v1`, radius 13,952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. On panel 00 A, H and B are 1442341204, 1442341236 and 1442341207. Two continuing counts of A including waits give one sweep. Copy comparisons align these local records by agreement. The products below are predictions from the simulated single-copy calibrations.

## One continuous choice from the local action

For one triple put Vⱼ = exp(−i dⱼ hⱼ) and U = V₁V₀. Independently vary each dⱼ from zero to one in the **calculation**. This supplies an interpolation and phase reference. Holders make only the registered whole visits. Each hⱼ lies between zero and b = 1/6 + π/2 < 1.74, by the electric table and exchange spectrum.

On a stationary ray v take the two overlaps a₀ = ⟨v,V₀v⟩ and a₁ = ⟨V₀v,Uv⟩. Each is in the convex hull of the arc with angles −dⱼb to zero, so neither vanishes. Their product is the sweep eigenvalue times |a₀|². Thus θ = −arg a₀ − arg a₁ lies in [0,2b] without wrapping. This gives the [bounded generator](../consensus/three_way.md#a-bounded-action-from-the-source) K throughout the square, analytic by taking the logarithm with its cut outside this closed arc.

At full visits let mⱼ be the [incident mean of hⱼ](switch_action.md), D = m₀ + m₁. The nearest turn to D always gives θ for this calibration. In one visit the spectral variable x of hⱼ has variance ≤ b²/4. Using cos u ≥ 1−u²/2 and |sin u−u| ≤ |u|³/6 on u = x−mⱼ gives

    Re(exp(i mⱼ) aⱼ) ≥ 1−b²/8,    |Im(exp(i mⱼ) aⱼ)| ≤ b³/24.

Both angles lie in the short interval, hence |D−θ| ≤ 2 atan((b³/24)/(1−b²/8)) < .68. D is the response to duration changes and generally differs from θ.

## Why a joint crossing cannot change the sum

Take any finite tensor product of independently calibrated triples. On the radial path t from zero to the desired contact settings let K(t) be the sum of the local generators on their respective factors. It is analytic and exponentiates to the product sweep with the same minus sign convention. Let L(t) be any continuous Hermitian logarithm in that convention with L(0) = 0.

For each relevant nonzero integer k the determinant of the linear map

    X ↦ K(t)X − XK(t) − 2πk X

is analytic and nonzero at zero. Its zeros are isolated. Only finitely many k matter since K is bounded. Away from these crossings K is scalar on each sweep eigenspace, so L commutes with K there. Continuity extends commutation through every crossing. Then L−K has spectrum in 2π times the integers and starts at zero. It vanishes everywhere. This applies even with persistent degeneracies and to entangled inputs. It assumes independent dynamics and the entire calibrated family of unitaries. A shared power of the sweep at one setting gives no such uniqueness.

## Two discrete controls

Use the lowest odd stationary line. Write aⱼ = p exp(−irⱼ), with common modulus p by stationarity, and δ = (r₀−r₁)/2. For n identical copies compare a single next visit with bypass, using the trial phase nθ/2. The difference between plus and minus rates tests which of two possible count phases wins. Adding one sweep turn reverses the sign. Two turns leave it unchanged.

* On panel 00 choose one of the two origins uniformly for **all** copies. The contrast pⁿ cos(nδ) is −.0011623 at n = 15. Choosing each origin independently gives (p cos δ)ⁿ = +.0149432. Both signs use the same additive trial phase. The first protocol favours the opposite turn parity.
* On panel 06 the two angles agree. Yet 23(D−θ) = 3.233396 > π. Rounding the joint phase to the turn nearest the total duration picks an extra turn.

The [checks](test_additive_clock.py) verify the sign changes using .000123 radians per angle and .000092 per mean and modulus from the repeat calibration. At those tolerances all 72 choices of a repeated single line retain the additive winner through 14 copies for the locked comparison and 22 for nearest duration. The small joint contrasts would also require a stable matched bypass and sufficient detector precision.

The charge records infer prices after the phase and parity calibration. A common additive price per conserved stock, or an uncalibrated phase between neutral parities invisible to charge, can change the family being continued. Additivity alone supplies neither an absolute mass reference nor a duration in seconds.

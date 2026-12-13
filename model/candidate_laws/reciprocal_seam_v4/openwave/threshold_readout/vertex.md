# Can the two charges change the price a probe reads?

**The local response stays at 1/108 in both waves even when the broad wave's apparent gain rises from .57643 to 1.45929.** The holders can also test a different question. After picking out the two charges, does the response to one depend on where the other sits? Six comparisons suffice to test that entire dependence on this guide. A control changes one comparison by .037037 radians while leaving both average prices unchanged.

[Joint probabilities](vertex.json) · [Reader](vertex.py) · [Independent checks](test_vertex.py) · [Earlier moving charges](dressing.md) · [OW-23](../row_23/README.md)

## Keep the motion, change the receiver

Use the [same release](dressing.md#a-source-and-a-receiver-on-the-same-guide) on 14–32–35–34–73–53, Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Positions run from 0 through 5. Two lowers move among four colours. Keep both exterior compensators, all reciprocal writes and the parked faces. The archive supplies the wiring and order for these simulated trials. Each holder counts continuing records from release, including waits.

The independent [neutral ruler](extent.md#results-with-a-separate-ruler) gives 1−cos k = .5 and 1.5. Use the broad and fine waves at k = π/3 and 2π/3 per link,

    b = (1, 1, 0, −1, −1),    f = (1, −1, 0, 1, −1).

For either h repeat the earlier equal coherent launch and drive ±h for two or four sweeps of three counts. The incident sign is common to both arms of the next comparison. At the stop undo the supplied drive. Now compare **−h against +h** on coherent copies during one additional count. Pay all return paths. Undo the receiver circulations and read the joint lower positions alongside the interference port. The pulse is supplied. No intermediate position is marked. The receiver does not condition the release on a successful move.

In each position bin record its total probability W and its two joint plus probabilities P and Q with relative phase factors 1 and −i. Keep all trials. Write

    Z = (2P−W) + i(2Q−W).

Only the central cut exchanges on this count. Both waves vanish there. Its exchange preserves the other four fields. Therefore the outgoing arms in each bin differ only by a phase. For an internal price Eᵀ K E on the illuminated cuts, with K symmetric and any fixed linear term,

    Zₐᵦ = Wₐᵦ exp(−i[φ + 4 Eₐᵦᵀ K h]).

The same identity holds for arbitrary incoming coherences or mixtures on this sector. A common incoming field shift, the return prices and any position-independent arm phase enter φ. The electric field on cut j is 4 before the first lower, zero between the two, and −4 after the second. Differences of fields are fixed by the writes. An unknown field offset varying between bins or trials and correlated with position could bias this reading. A retained arm mark destroys the interference. Missing bins prevent the complete test.

## Two prices and a separate prediction

Moving a lower from j−1 to j with its companion s fixed changes just cut j by +4. Sort the positions in each subscript. On the branch with magnitude below π,

    Lⱼ(s) = −arg(Zⱼ,ₛ conjugate(Zⱼ₋₁,ₛ))/16 = (K h)ⱼ.

Use all four legal companions per cut. Average the four readings, then take the dot product with h and divide by h·h = 4. This measures the price in that wave in radians per count per squared electric third. The registered square gives K = χI, χ = 1/108. This test uses no transfer rate or launch-weight inversion.

On a separate sharp launch the [first central flip and odd sign](dressing.md#predict-the-response-without-either-wave) give χ on the stated short branch. They predict −arg(Z₁,₄ conjugate(Z₀,₅)) = 32χ = **.29629630 radians** on both waves. The two ratios of positions add eight units to h·E. Every driven trial agrees.

| Prior sweeps | Earlier broad gain | Earlier fine gain | Broad price | Fine price |
|---:|---:|---:|---:|---:|
| 2 | .576433 | .955357 | .00925926 | .00925926 |
| 4 | 1.459293 | .977701 | .00925926 | .00925926 |

The earlier gain includes the charges moving in response to the drive. Here the interference experiment compares the cost on the same arriving material. This isolates a one-count electric response. It does not remove the physical delayed response from the earlier experiment.

## Six comparisons for a joint contribution

Let θₐᵦ = −arg Zₐᵦ, modulo a whole turn, for a < b. Take

    θₐ₊₁,ᵦ − θₐ,ᵦ − θₐ₊₁,ᵦ₊₁ + θₐ,ᵦ₊₁

for 0 ≤ a, a+2 ≤ b ≤ 4. Each comparison keeps the two charges in the same ordering. All six vanish exactly when θₐᵦ = A(a)+B(b) modulo a turn. Indeed, vanishing makes each left step independent of the companion to its right. Sum those steps starting at position zero and use θ₀,ᵦ as B(b). The converse follows by cancellation. [Rational ranks](test_vertex.py) give nine independent additive parameters and six independent contrasts on the fifteen phases. Thus six linear contrasts are minimal for an unrestricted phase table. Additivity here permits distinct functions for the first and second lower. Even a physical interaction can have this form, as in the [rank identity](rank_price.md#an-exact-limit-on-what-the-measurement-distinguishes).

All six are zero within numerical precision on the registered comparison. On the uniform mixture of 15 pairs try two separate detector controls during the receiver count only.

* Add (f·E)²/1728 to the price. The broad reading stays fixed, the fine reading becomes .01157407, and all six joint contrasts still vanish.
* Let X and Y flag absolute field above four on cuts 1 and 5. Add [XY−3(X+Y)/4]/27. On a balanced single-lower guide with fields ±2 and a unit probe both flags are always zero. Here only the +h arm can trigger either flag. The left step 0→1 sees an extra 1/108 radian with companion 2, 3 or 4, and −3/108 with companion 5. This cancels in the average. The comparison for a = 0, b = 4 reads **1/27** on both waves. The subtraction in this deliberately hidden control was chosen for equal weighting of companions.

## Resolution and limits

All stored |Z| exceed .000261. At absolute error 10⁻⁸ on each W, P and Q, the complex error is at most 3√2 × 10⁻⁸. With |Z| ≥ .00026 the angle error is below .000165 radians by the tangent disk bound. This allows .000021 on either price and .00066 radians on any joint contrast, conditional on the stated calibrations. These are required accuracies. The simulation computes probabilities directly.

This does not exclude other electric kernels away from the two measured waves, coupling to the active cut or changes in delayed propagation. The fixed coefficient explains both local results. A change intrinsic to the interaction and an onset predicted from the lightest charged excitation remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_vertex" "$p.test_dressing"
~~~

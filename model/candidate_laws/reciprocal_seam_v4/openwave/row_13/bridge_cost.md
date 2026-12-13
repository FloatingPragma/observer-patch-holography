# What does the first exchange between the fragments cost?

**Two electric readings predict both the extra cost of the first contact and the chance of transferring charge.** On successful splits from the six launches the added cost lies between .515 and .581 radians in the following four counts. A change of colour preparation leaves the two readings and the transferred charge statistics unchanged while raising the exchange cost. The colour test at separation matters.

[Joint probabilities](bridge_cost.json) · [Calculation](bridge_cost.py) · [Checks](test_bridge_cost.py) · [Conserved price test](fragment_meter.md) · [What the phases exclude](../row_15/fragment_branch.md)

## The readings

Use the [same preparation and release](escape.md#one-launch-and-one-release) from holder 1557806156 to 1557806862 with all electric writes, zero exterior and parked faces. The simulated follow-ups use the Level 202 path of radius 7,904 from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the path and order. Supply the launches and comparison instruments. Align the holders' continuing records from release, counting waits.

At count 20 ask for the minimum-price split with both alternating colour triples, preserving all successful alternatives. Keep the total attempts. The two vacancies occupy seats 5 and 6. Each half has three colours C, one lower L and one upper U. In thirds their charges are +1, −3 and 0. Record the outward field Fⱼ after seat j. Use fresh copies for each of the following comparisons.

* **Prediction.** At count 20 read a = −F₃ at 1557806144. At 22 on that copy read b = F₇ at 1557806464. These are the charges facing the two vacancies just before their respective visits. Use the nine **joint** frequencies. The left reading acts on a different half from the right visits.
* **Extra cost.** Make neither early reading. At 23 ask the odd sign of the exchange S on 1557804864 and 1557804352, including its electric write. Its probability times π/2 gives the mean of (π/4)(I−S). Compare the intact fourth visit with waiting electrically for the same count. All preceding terms and the incident electric mean at 23 agree. This difference is exactly the extra contribution to the sum over the four visits in the [duration response](../consensus/lapse.md) of this sweep, in the declared convention for the generator.
* **Transfer.** Make none of those readings. After the contact at 24 ask whether F₅ differs from zero. The wait control always gives zero.

For arbitrary coherent inputs or mixtures of the six launches the conditional ranges are

| Reading given success | Lower bound | Upper bound |
|---|---:|---:|
| Odd exchange | .3279 | .3697 |
| Charge transferred | .1717 | .2830 |

For example the first neutral launch succeeds about 261 times per million. Among those successes the predicted odd and transfer rates are .345979 and .227142. The receipt gives every rate per original attempt.

## Why two cuts suffice

The calculation extends to **all 400** orders with the central vacancies and the same two alternating triples, one U and one L per half, even without the minimum price. Within each half a colour pair acquires its alternating sign. The first vacancy faces a stock of charge a at visit one. The other faces charge b at visit three. The incident cut is zero at each visit. From the [registered two-alternative comparison](../../SPEC.md#the-local-comparison) write

    g = π/4,   w(q)² = g² + (q²/216)²,   h(q) = [g sin w(q) / w(q)]².

At the two middle seats let i,j indicate arrival from the left and right respectively. For a given a,b use independent binary weights with probabilities h(a), h(b). Apply the following scores to each possibility and average first over these weights, then over the observed joint frequencies of a,b.

* If exactly one arrives, or both arrive and a ≠ b, score odd with probability 1/2. The exchanged order lies outside the original half inventories. It has zero overlap with the incoming order.
* If both arrive with charge +1, score odd with probability 1/3. The two alternating triples each present one uniformly mixed colour. The expected swap is 1/3, so (1−1/3)/2 = 1/3. For identical vacancies, two lowers or two uppers score zero.
* Set Δ = jb−ia. If Δ differs from zero, score transfer with probability h(Δ). Otherwise score zero.

No intermediate trajectory is assumed. Until the last contact each half keeps its inventory. At 23 both the odd question compressed to those inventories and the pulled-back transfer probability are diagonal in the incident stock types. For unequal charges the swapped order has a different middle field. A sharp nonzero transfer also fixes its incident order by undoing the exchange. For the two inner visits the vacancy starts on a specified seat and each output records whether the vacancy moved. Later exchanges within a half leave its central stock alone. Pulling the two scores back therefore gives precisely the above diagonal averages, even when the incident orders are entangled. This also explains why a zero answer on transfer can conceal real cost. For a = b = 0 exactly one upper arrives with probability 1/2, giving odd probability 1/4 despite zero charge transfer.

A [separate entangled preparation](test_bridge_entangled.py) on all 400 layouts gives odd and transfer rates .338445 and .255501. The joint prediction matches both within 2 × 10⁻¹⁴ numerically. Multiplying the two marginal distributions loses the shared record and overestimates the rates by more than .010 and .014.

## A control with the same electric readings

On the 16 minimum-price orders replace the common product D of the two alternating triples by normalized (I−S₃₄)D with S₃₄ exchanging the third and fourth colour ranks from the left. This is a supplied comparison preparation on a copy of the successful output. It preserves the word amplitudes and success normalization. The early tables and transfer rates agree to the stored precision on all 36 probes. The odd rate rises by **more than .0038** on every combination of the six launches. On the first neutral input it rises to .384647. The unchanged electric data alone cannot certify the required colour premise.

The [binary inversion](escape.md#how-36-binary-frequencies-suffice) and integer leading minors test each inequality before division by the success probability. Allowing 10⁻¹¹ error per joint rate costs at most 16 times that per reconstructed matrix in operator norm. This is assumed total accuracy including propagation and rounding. It is distinct from counting uncertainty in sampled trials. The two-cut prediction follows from the registered gates. The numerical replay checks it against independent terminal settings. The added cost is a comparison of the first sweep after a measured separation. It supplies neither an all-time conserved binding deficit nor a rest energy.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.bridge_cost" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bridge_cost" "$p.test_bridge_entangled"
~~~

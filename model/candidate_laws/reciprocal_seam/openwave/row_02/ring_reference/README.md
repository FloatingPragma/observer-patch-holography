# Can a pair of rings carry equal local costs for opposite charges?

**Yes, while each entrance stays neutral.** On a Level 202 replica two ordinary openings and three booked exchanges produce opposite unit charges on the two rings with probability ½. Each charged ring costs **1/24** above its neutral minimum in stationary electric work, after excluding the connecting link. One further exchange can remove the negative ring’s excess without changing its charge.

[Readings](readings.json) · [Calculation](measure.py) · [Independent checks](test_measure.py) · [Earlier five-link comparison](../mirror_anchor/README.md)

## What does 688 record?

Use footprint 79044661257994 of `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. Keep these two complete [enrolled hexagons](../light_balance/support/receipts.json) and the bridge 688–644. Close the other connections on the replica. The archive supplies geometry and original loads. It records the [664–688 opening](../light_balance/support/medium/README.md). The second double, surrounding stocks, restricted field chart, absolute gradient and later operations are supplied.

| Slot | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Left | 688 | 664 | 667 | 666 | 689 | 691 |
| Right | 644 | 968 | 971 | 969 | 646 | 647 |
| Prepare each | vacant | double | colour 1 | colour 2 | colour 3 | upper |

Start with zero circulation, the measured outward sums of the prepared labels and the [c5 radiation vacuum](../../../SPEC.md#declared-construction). With propagation parked, apply ordinary repair from 1 to 0 on each ring. Only these two pairs can open. For each collar coin the lower moves with amplitude +½ and stays with amplitude −½. Exchange the two entrances, then exchange 0 with 5 on each ring regardless of the outcomes. Both entrances are now upper. Removing the bridge exchange keeps both rings neutral on every trial.

Take the two bits in left, right order, with 1 for movement during repair. Each row has probability ¼. Observer 688 reads the left charge in thirds of e directly toward 644. The three other readings are signed means toward 664 on matched copies at zero, one and two continuing c3 records after release. Keep the bridge reading for sorting. At a fixed bridge value of zero the two rows can be distinguished by the terminal upper or lower at 664. Ordinary material comparisons stay quiet. The free field step preserves the bridge reading.

| Bits | Left and right charges | 688 toward 664 | Stationary work on each ring | Bridge work | Radiation work, mean |
|---|---|---|---:|---:|---:|
| 00 | 0, 0 | 1, 1, 1 | 2/9 | 0 | 0 |
| 01 | −3, +3 | 1, 4/3, 16/9 | 19/72 | 1/4 | 1/12 |
| 10 | +3, −3 | −2, −5/3, −11/9 | 19/72 | 1/4 | 1/12 |
| 11 | 0, 0 | −2, −4/3, −4/9 | 2/9 | 0 | 1/3 |

## Infer the interior term

The two disjoint face columns have squared length six. With step 1/3 each circulation obeys the [single-frequency recurrence](../light_balance/support/ringdown/README.md) with coefficient 4/3. For the three means p, q, t, the steady reading is $s=(3p-4q+3t)/2$. The table gives 1, 3/2, −3/2 and −1. An absolute error below 1/20 on each mean keeps the two magnitudes distinguishable. These are predicted rates and means, with no sampling claim.

Obtain the five remaining stationary readings in slot order by adding the outward sum at each successive site. They close with zero circulation. On the four weak arrangements with the neutral entrance and the three colours fixed, the six squared readings divided by 36 sum to

$$W_{\rm ring}=2/9+(s^2-1)/30.$$

Replacing each lower by an upper and each upper by a lower in slots 1 and 5 on both rings preserves the total inventory, reverses each charge and preserves both interior costs. The six possible placements of the two lowers give four neutral minima at 4/9 and two charged arrangements at 7/9. Thus the pair gap is $1/3=1/24+1/4+1/24$. In the earlier [mirror comparison](../mirror_anchor/README.md) all the excess lay on the stem.

## An independent check at the donor

On separate copies keep the receiving ring’s unmoved opening, probability ½. Leave the donor opening coherent. After the same three bookings wait n records on the participating clocks. Reverse the bookings in reverse order, then [undo the donor opening](../light_balance/support/fringe/README.md) with its two coin records. Compare blank counts at masks 1 and −i on the moved alternative. Copying which alternative occurred gives ½ at either mask.

The two turns have $\cos\theta=2/3$ and quadratic spacing $\sqrt5$. Each moved arm of this comparison has circulation −3 on both rings. Its squared circulating field is $2(3^2/6)=3$. Thus $\mu=1/(12\sqrt5)$ is the combined occupation and $\exp(-\mu)=0.96341810$ is the zero-radiation probability conditional on opposite charges. No light selection enters the reversal. The declared c4 phase gives

$$C_n=\exp[-in(1/3)/3+\mu(\exp(-in\theta)-1)].$$

The two probabilities are $(1+\Re C_n)/2$ and $(1+\Im C_n)/2$. The [decoder](../light_balance/support/fringe/Decoder.lean) takes the first two pairs on its small-angle branch. It recovers stationary work 1/3 and radiation work 1/12 and predicts the third pair.

| Records | First mask | Second mask |
|---|---:|---:|
| 1 | 0.98907178 | 0.43163320 |
| 2 | 0.96368636 | 0.37701715 |
| 3 | 0.93817332 | 0.33759766 |

## Let the lower enter the root

On a charged copy selected for zero radiation, exchange slots 5 and 0 in the negative ring. The opening field on 5→0 flips from −3/2 to +3/2. The bridge and both charges stay fixed. The stationary interior cost drops from 19/72 to 2/9 and the radiation gains 1/24 on average. The total mean field change is zero. This gives no trial-by-trial guarantee of isolated operation.

Allowing the lowers at the entrances gives fifteen placements. The neutral minimum stays at 4/9. The least charged pair now costs 53/72, with interior excesses zero on the negative ring and 1/24 on the positive ring. The symmetry depends on the allowed placements. The exchanges are booked and the field account leaves source and switch costs open. This result identifies neither free charged motion nor a single rest energy.

From RER with the [mounted archive](../../../RUNS.md#local-data-and-collider) and adjacent Collider, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -q -W error -p no:cacheprovider --pyargs "$m.test_measure"
~~~

The second command uses the deposited receipts alone.

# Can the same radiation energy mean that the field gained or lost work?

**Yes. Each transfer puts 1/14 into radiation. The field as a whole loses 1/84 when the charge goes to H and gains 3/28 when it goes to B.** A signed reading on the face shared by both contacts tells the two transfers apart.

[Exact readings](openings.json) · [Ordinary repair comparison](openings.py) · [Independent check](test_openings.py) · [Three-hexagon apparatus](../README.md)

## Change the vacant neighbour

Use the [enrolled aperture](../receipts.json) at Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address below. The archive supplies the contacts and charge readings. Both openings here are calculated on fresh preparations.

On the 13 holders keep the same charge at every site, total load ten and the stationary field of work 355/1008. Use zero magnetic mean and common [c5 fluctuations](../../../../../SPEC.md#declared-construction). Put a double at A (664) and empty 968. Between H (688) and B (667) put one neutral upper and one vacancy. The preparations differ by a complete exchange of those two labels. With propagation parked, the three exchanges H–A, A–B, H–A restore A and every seam reading. The comparison leaves the cost of preparing the double and operating the switches unspecified.

Give every contact its ordinary primary comparison. Only A and the vacancy can open. Every other comparison returns its inputs in either service order, including after the split. The [Collider columns](../../../coherent_reference/columns.mjs) and [Python law](../../../../../electric.py) agree on every signed term. Each coin gives amplitude +½ for the lower arriving at the neighbour and −½ for it staying at A. In the latter case all field differences vanish. The original settled singles give a quiet control.

## Which readings determine the bill?

On a transfer, A's outward reading increases by three thirds and the receiver's decreases by three thirds. The magnetic changes are means after one field step in the three recorded face orientations. The third face starts A–H and closes B–A. Changes in work are final minus initial.

| Vacant site | Initial outward reading at A | First magnetic changes | Stationary change | Radiation | Total field change |
|---|---:|---|---:|---:|---:|
| H | −11/7 | (1, 0, −1) | −1/12 | 1/14 | −1/84 |
| B | −6/7 | (0, −1, 1) | +1/28 | 1/14 | +3/28 |

For a measured prior $e$ on that seam the full field change is $((e+3)^2-e^2)/36$. With both outcomes included, the mean radiation is 1/28 in either preparation. The respective mean field changes are −1/168 and +3/56.

Let $M$ be the oriented face boundary matrix and $w$ the signed write. The first magnetic difference is $-M^T w/3$. Both vectors $M^Tw$ sum to zero and have squared length 18. Since $M^TM=7I-\mathbf{1}\mathbf{1}^T$, the [circulating part](../PHASE.md) of the write has squared length $18/7$. Dividing by 36 gives the common radiation work. The stationary remainder has the measured final charges and zero circulation. The tests also reconstruct it directly from those charges.

Radiation energy alone misses the sign of the bill. The signed transfer and initial electric reading determine the complete field change. Both preparations have the same material inventory and every opening conserves load. No measured balance here prices a single above vacancy or establishes where the field's net gain came from.

## Reproduce

From RER with the adjacent Collider and [mounted archive](../../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.branches
python3 -B -W error -m "$m.openings" ../large-defect-collider --verify
python3 -B -m pytest -q -W error --pyargs "$m.test_openings"
~~~

The tests use the deposited aperture alone.

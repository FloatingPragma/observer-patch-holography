# What can neighbours weigh while both negative singles stay put?

**Four spectator comparisons recover 145/1008 of field work. Two local charge readings supply the missing 5/24.** Together they give 355/1008, agreeing with the [reversed transfers](../reciprocal/README.md) on the same preparation. A fifth spectator comparison gives the predicted phase of −41/378 radians. The phase belongs to the probe. A price carried continuously by either lower cancels.

[Readings](readings.json) · [Decoder](measure.py) · [Independent checks](test_measure.py)

## Keep both lowers in place

Use Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to the addresses below. The [sharp catalogue opening](../../../../catalogue_balance/README.md) leaves a lower at 664, an upper at 688 and another lower at 999. Use the same three hexagons and stock readings as the [lead receipt](../reciprocal/lead.json). Restrict the field to this aperture. The closed cut, balanced stationary gradient, incident wave, c5 fluctuations, bookings, detector and continuing record clocks are supplied for these simulated trials. The archive establishes contact order, stocks and electric changes.

No probe books an exchange at 664, 999 or any of their incident links. The eleven other owners form the path

    996—1016—968—644—688—691—689—666—667—665—998.

On fresh copies exchange each indicated pair by walking along that path and retracing every exchange except the last. This restores the intervening labels. Park propagation during each programme. Every arrow moves a positive colour into a vacancy or a neutral upper's seat. The first programme uses four disjoint contacts.

| Programme | Exchanges of endpoint labels | Squared write | Mean bill | Product with stationary field |
| --- | --- | ---: | ---: | ---: |
| I | 666→667, 691→689, 644→688, 1016→968 | 4 | 1/126 | −13/7 |
| II | 996→689 | 6 | 65/252 | 23/14 |
| III | 998→689 | 4 | 2/9 | 2 |
| IV | 996→968 | 2 | 5/36 | 3/2 |

## Remove a passing wave

Compare the signed writes $w$ and the change of electric squares on all changed seams, once each, divided by 36. At one time this reads $(2E\cdot w+\|w\|^2)/36$. The complete [field work](../../../../../../SPEC.md#electric-seams) also includes $-w^T C B/108$ for face boundary $C$ and magnetic means $B$. Read separate copies at counts 1, 3, 5, 7 and 9 from preparation. Average with weights

    (6561, 567, 11728, 567, 6561) / 25984.

This adapts the [delayed work calibration](../../../../../row_04/material_signal/CALIBRATION.md). On this aperture $C^T C=7I-\mathbf1\mathbf1^T$. The free step has cosines 7/9 and 11/18. The polynomial of weights on the five even delays is proportional to the product over these angles of $1-2\cos(2\theta)t^2+t^4$. It vanishes on every oscillating mode. The extra first count preserves the cancellation. Both transverse electric and magnetic means disappear, leaving the gradient $g$. Hence the averaged electric reading equals the averaged full bill $b$ and $g\cdot w=(36b-\|w\|^2)/2$. On the test wave with initial electric displacement $C(2,-1,3)^T$ and zero magnetic mean, programme I first reads −3/14. Its five readings give the same positive mean as the quiet control.

## Two missing directions

Let $D$ take outward sums. A stationary gradient invisible to every exterior voltage comparison has constant potential on the connected path. Only the two omitted potentials remain free. Their gradients $D^T e_i$ are orthogonal because the two lowers are not neighbours. The squared lengths are their degrees, 3 and 2 **on this aperture**. Each calibrated outward sum is −3. The projection $h$ of $g$ on these directions therefore contributes $(9/3+9/2)/36=5/24$. The test with a deliberately wrong outward sum at 664 changes this cost by 1/12 while preserving all spectator products.

Form $u=-w_I+(w_{II}+w_{III})/2+w_{IV}$. The recorded cuts give $Du=D(g-h)$. Since gradients are orthogonal to closed currents, $g\cdot u=\|g-h\|^2$. The table gives $g\cdot u/36=145/1008$. Only this scalar needs reconstruction from four bills. Reconstructing all ten exterior potential differences would take more information.

## A separate phase check

Withhold 998→968. Its signed write is $w_{III}-w_{II}+w_{IV}$ with squared length 8. This predicts a mean bill of 41/126. Compare booking just before one free record with just after it, keeping the alternatives coherent. On the [calibrated single-count comparison](../reciprocal/README.md), average the five angles of $(2X-1)+i(1-2Y)$ using the same weights. Centred c5 fluctuations about the incident means give positive contrast. The angle is minus the electric reading divided by three when no extra endpoint phase enters. The five angles stay within one radian and recover −41/378 on both launches. This checks the probe response to the same electric readings. It supplies no phase comparison against removal of a lower.

If each mean bill is accurate to 0.001 with exact writes, the stationary error is at most 0.0015 and the predicted angle error at most 0.001. At contrast above 0.97, probability errors at most 0.001 give combined prediction and phase error below 0.004 radians. These are sensitivity requirements. The Collider checks all 50 sharp transfers and cuts. The optical probabilities are calculated separately without sampling.

From RER with the adjacent Collider and mounted archive for the first command run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.spectators
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_measure"
~~~

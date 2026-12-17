# The field predicts 51 of 55 material ranges before a polarization check

**2a · Measurement.** Illuminate each local slot on a fresh copy and ask the eleven homes for the first signed electric responses. Independently shuffle the home labels and every local slot menu. Retain only which slots belong to the same home and which home launched the original positive charge. The responses identify the contacts, including the two contacts that produce identical oriented field changes through C.

**2b · Shared geometry.** With the registered angular calibration and contact rules, the receivers recover every material range from G, the volume of GBAJ and the two radial distributions at each of eleven stops. One further comparison at BK resolves the four ambiguous distances. These are contact units. [Direct field onset](rail_light.md) fails as a common-speed time of flight.

[Masked responses and predictions](rail_metric.json) · [Reconstruction](rail_metric.py) · [Independent checks](test_rail_metric.py) · [Identities](RailMetric.lean) · [Motion experiment](rail_motion.md)

## Preparation and assumptions

The guide is GABCDEHJKLF in [the eleven-holder experiment](rail_signals.json), Reciprocal Seam v4 release 20261203-electric-seams-v1, level202-r3000, seed 2026120202. Manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. G is home 1597177767. The [survey extract](strand_chart.json) supplies local registrations. The fields and counts are calculated follow-ups on those registrations. The shuffles test a reconstruction on this recorded example.

Use the single positive release with fixed exterior, the marked root G and connected internal exchange. Connectivity excludes hidden relay homes in the selected guide. The apparatus can compare the signed outward responses of paired launch and receiving slots. On held copies supply the magnetic difference \(C^\top f\) for a local outward unit seam \(f\), with signed face incidence \(C\), exactly as in [the active light comparison](seven_light.md). One response after the first matched face write is enough for the geometry. Supply the usual three contact types \(3:0,1:2,10:8\), with the same cyclic order up to rotation. The six allowed lists are checked on all 722 local reports. The contact grammar allows one missing arm at the bivalent station, with a merged face on that side. The equal contact unit and the generic calibrated angular products are supplied. No per-contact port names, chart positions, priority order, trajectory or distances enter the tree reconstruction.

## Which encounters determine the turns?

Let \(S\) be the prompt signed matrix. With \(A\) the diagonal face areas the response is \(CA^{-1}C^\top/3\) on outward slots. It is a Gram matrix of weighted incidences. On active slots form

\[
 R_{ij}=\frac{S_{ij}S_{ji}}{S_{ii}S_{jj}}.
\]

Positive fixed launch and detector gains cancel separately. In the calibrated trial the samples are exact multiples of a sixth. Error below a twelfth permits rounding at unit gain. The tests separately vary all gains between .5 and 2. Gain cancellation alone gives no noise floor for a dark receiver.

Opposite ends of a contact have negative cross response and \(R=1\). Eleven pairs at distinct homes pass. Each slot has at most one partner and connecting the homes needs ten links. The only connected assignment uses the two matches through C. Picking the additional candidate BD would consume the slots needed to reach C. Erasing one branch destroys the identification.

On the recovered tree each trivalent station uses all three contact types. Up to a common permutation there are sixteen assignments. Each of the four internal contacts gives one binary turn comparison.

* Between trivalent homes the two transverse slots have one dark partner each. A face on a side of the shared contact pairs the successor at one end with the predecessor at the other, hence different types. A common face would give a nonzero product. A second common face would give the same sign because both slots reverse incidence. Thus the dark partner has equal type.
* At C the two incident faces have weights \(1,1/2\). On the adjacent trivalent station let \(x,y\) be the two weights and \(z\) the remaining weight. The normalized cross scores of the central slot against the other two are \(x^2/((x+y)(x+z))\) and \(y^2/((x+y)(y+z))\). Their order recovers the stronger side. The measured scores are \(1/3,1/9\). The weaker side includes the missing arm. The transverse type there continues through C. This uses the same cyclic rule with the third slot retained in the order.

All sixteen signatures differ. Omitting a bit leaves two choices within this four-comparison family. This count concerns the assignment of contact types up to permutation.

## Which distances agree?

Orient contacts away from G. Put \(c=1/\sqrt5\). At launch ends in the same bank the product is 1 for equal types and \(-c\) otherwise. Across banks the product is \(c\) for distinct types. For an equal type the product is \(-1\) except for the exceptional pair \(8,10\), where it is \(-c\). These are the trivalent direction calibration and bank alternation of the [two-ended survey](ENDS.md).

Try every designation of the exceptional type. The squared path sums are computed as integer pairs for \(1,c\). Two different distance tables remain. The uncertain squared ranges are

| Pair | Exceptional branch | Ordinary branch |
| --- | ---: | ---: |
| JK, LF | \(3+6c\) | \(5+4c\) |
| JL, KF | \(7+10c\) | \(9+8c\) |

All choices have rank three. In particular the Gram determinant of the displacements generating GBAJ is \((1+c)^2(1-2c)>0\), so the tetrahedral volume is 0.07837137 in cubic contact units. This is a prediction for the reconstructed material ruler in its calibrated direction class. An unrestricted detector or independent internal coordinate is outside this claim.

## What the moving records add

Use the reverse pulses from P and Q, reading every slot in its shuffled menu. Select the outward slots along the recovered paths. By the symmetric field recurrence the negative sum of the first three reverse increments along each path predicts the respective third-write placement bin. For \(k\) edges the rounding allowance is \((3k+1)/2\) millionth units. The minimum gaps at P and Q exceed 1,354 and 2,040 units. These pulses reproduce the ten recorded reverse calibrations at each receiver. Each receiver separately identifies its anonymous release counts without opening the sharp placement table. These are independent unmonitored terminal samples.

The squared range from G is the same in both surviving tables at every site. At material return five, P and Q give means 8.38334469 and 8.38299357. Each of the 22 estimates has allowance 0.005365 except on a joint sampling failure of at most .0005 by the bounded-mean inequality with \(2^{27}\) trials per setting. No shared proper time is inferred.

## One held angular check

Choose the branch on the nearer of the two neighbours of the bivalent home. Its registration is BK. Use only analyser 4 at each end. Conditional on arrival, take positive minus opposite frequency with the remaining outcome contributing zero. The signed means are −0.447389 and −0.447551, before the convention change at Q. The two errors are at most .00117 together except on sampling failure below .0005. Opposite directions would give opposite signs. BK therefore carries the exceptional type. This selects the remaining four ranges.

The verification drops analyser 4 from all ten contact comparisons. The other eleven analysers at P and independently at Q identify unique directions and reproduce all 55 predictions. Conditional on the calibrated direction alphabet the simultaneous angular failure allowance for these 220 means is .0005. The full [motion record](rail_motion.json) also agrees in all terminal counts and distances.

## Replay from reverse-engineering-reality

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -W error -m "$m.rail_metric" | cmp - "$k/rail_metric.json"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib "$k/test_rail_metric.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailMetric.lean")
~~~
